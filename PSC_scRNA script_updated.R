# ============================================================
# PSC cholangiocyte transcriptomic analysis
# Dataset: GSE247128, Andrews et al., J Hepatol (2024)
# ============================================================


# ============================================================
# 1. Packages and configuration
# ============================================================

library(Seurat)
library(Matrix)
library(rhdf5)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(harmony)
library(msigdbr)
library(AUCell)
library(edgeR)
library(fgsea)
library(clubSandwich)

set.seed(123)

# Input and output paths

mtx_dir <- "C:/Users/anton/Downloads/psc_scRNA_export"
h5ad_path <- "C:/Users/anton/Downloads/scRNA_PSC.h5ad"

output_dir <- file.path(mtx_dir, "PSC_publication")
supp_dir <- file.path(output_dir, "Supplementary")
table_dir <- file.path(output_dir, "Tables")

for (d in c(output_dir, supp_dir, table_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

stopifnot(file.exists(h5ad_path))

# Quality control parameters

min_UMI <- 500
min_genes <- 250
max_genes <- 7500
mt_cutoff <- Inf

min_pb_cells <- 5

# Figure aesthetics

disease_colors <- c(
  "Normal" = "#E69F00",
  "PSC" = "#0072B2"
)

cd44_colors <- c(
  "CD44-" = "grey80",
  "CD44+" = "tomato"
)

theme_pub <- theme_classic(base_size = 15) +
  theme(
    plot.title = element_text(face = "bold", size = 16),
    axis.text = element_text(color = "black"),
    axis.title = element_text(face = "bold"),
    legend.title = element_blank()
  )

# Figure and table export functions

save_plot <- function(p, name, width = 7, height = 5,
                      folder = output_dir) {
  
  print(p)
  
  ggsave(
    file.path(folder, paste0(name, ".png")),
    plot = p,
    width = width,
    height = height,
    dpi = 600,
    bg = "white"
  )
  
  ggsave(
    file.path(folder, paste0(name, ".pdf")),
    plot = p,
    width = width,
    height = height,
    bg = "white"
  )
}

save_table <- function(x, name) {
  
  write.csv(
    x,
    file.path(table_dir, paste0(name, ".csv")),
    row.names = FALSE
  )
}

# Seurat 4/5 compatibility

rna_matrix <- function(object, layer = "counts") {
  
  if (packageVersion("SeuratObject") >= "5.0.0") {
    
    GetAssayData(
      object,
      assay = "RNA",
      layer = layer
    )
    
  } else {
    
    GetAssayData(
      object,
      assay = "RNA",
      slot = layer
    )
  }
}


# ============================================================
# 2. Raw count extraction and quality control
# ============================================================

# Validate cell and gene identities

barcodes <- as.character(
  h5read(h5ad_path, "/obs/_index")
)

raw_ids <- as.character(
  h5read(h5ad_path, "/raw/var/_index")
)

processed_ids <- as.character(
  h5read(h5ad_path, "/var/_index")
)

categories <- as.character(
  h5read(h5ad_path, "/raw/var/feature_name/categories")
)

codes <- as.integer(
  h5read(h5ad_path, "/raw/var/feature_name/codes")
)

stopifnot(
  all(!is.na(codes)),
  all(codes >= 0),
  all(codes < length(categories))
)

symbols <- categories[codes + 1L]
gene_names <- make.unique(symbols, sep = "-")

features <- read.delim(
  file.path(mtx_dir, "features.tsv"),
  header = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = ""
)

export_barcodes <- readLines(
  file.path(mtx_dir, "barcodes.tsv")
)

stopifnot(
  identical(barcodes, export_barcodes),
  identical(raw_ids, processed_ids),
  identical(gene_names, as.character(features$V2)),
  !anyDuplicated(barcodes),
  !anyDuplicated(raw_ids),
  !anyDuplicated(gene_names),
  sum(symbols == "CD44") == 1L,
  sum(symbols == "KRT19") == 1L
)

save_table(
  data.frame(
    Ensembl_ID = raw_ids,
    Gene_symbol = symbols,
    Seurat_name = gene_names
  ),
  "Gene_annotation"
)

# Align original metadata to raw matrix

meta <- read.csv(
  file.path(mtx_dir, "cell_metadata.csv"),
  row.names = 1,
  check.names = FALSE
)

stopifnot(
  !anyDuplicated(rownames(meta)),
  setequal(rownames(meta), barcodes)
)

meta <- meta[barcodes, , drop = FALSE]

stopifnot(
  identical(rownames(meta), barcodes),
  all(
    c("donor_id", "disease", "cell_type") %in%
      colnames(meta)
  )
)

for (nm in intersect(
  names(meta),
  c("nCount_RNA", "nFeature_RNA", "percent.mt")
)) {
  
  names(meta)[names(meta) == nm] <- paste0("author_", nm)
}

# Select author-annotated intrahepatic cholangiocytes

selected <- which(
  meta$cell_type == "intrahepatic cholangiocyte" &
    meta$disease %in% c(
      "normal",
      "primary sclerosing cholangitis"
    )
)

stopifnot(length(selected) > 0)

cat("\n--- CHOLANGIOCYTES BEFORE QC ---\n")

print(table(meta$disease[selected]))

# Validate H5AD sparse matrix structure

a <- h5readAttributes(h5ad_path, "/raw/X")

stopifnot(
  a[["encoding-type"]] == "csr_matrix",
  all(
    as.numeric(a$shape) ==
      c(length(barcodes), length(raw_ids))
  )
)

ptr <- as.integer(
  h5read(h5ad_path, "/raw/X/indptr")
)

stopifnot(
  length(ptr) == length(barcodes) + 1L,
  ptr[1] == 0L,
  all(diff(ptr) >= 0)
)

layout <- h5ls(h5ad_path, recursive = TRUE)

for (nm in c("indices", "data")) {
  
  stopifnot(
    as.numeric(
      layout$dim[
        layout$group == "/raw/X" &
          layout$name == nm
      ]
    ) == tail(ptr, 1)
  )
}

# Extract selected cells in bounded-memory batches

read_selected_batch <- function(ids) {
  
  lengths <- ptr[ids + 1L] - ptr[ids]
  
  positions <- unlist(
    lapply(ids, function(j) {
      
      if (ptr[j + 1L] == ptr[j]) {
        return(integer(0))
      }
      
      seq.int(
        ptr[j] + 1L,
        ptr[j + 1L]
      )
    }),
    use.names = FALSE
  )
  
  if (length(positions) > 0L) {
    
    g <- as.integer(
      h5read(
        h5ad_path,
        "/raw/X/indices",
        index = list(positions)
      )
    )
    
    v <- as.numeric(
      h5read(
        h5ad_path,
        "/raw/X/data",
        index = list(positions)
      )
    )
    
  } else {
    
    g <- integer(0)
    v <- numeric(0)
  }
  
  stopifnot(
    length(g) == sum(lengths),
    length(v) == sum(lengths),
    all(is.finite(v)),
    all(v >= 0),
    all(v == floor(v)),
    all(!is.na(g)),
    all(g >= 0L),
    all(g < length(raw_ids))
  )
  
  m <- Matrix::sparseMatrix(
    i = g,
    p = as.integer(c(0, cumsum(lengths))),
    x = v,
    index1 = FALSE,
    dims = c(length(raw_ids), length(ids)),
    dimnames = list(gene_names, barcodes[ids]),
    repr = "C"
  )
  
  m <- Matrix::drop0(m)
  
  stopifnot(
    isTRUE(validObject(m)),
    sum(m@x) == sum(v)
  )
  
  m
}

batches <- split(
  selected,
  ceiling(seq_along(selected) / 100)
)

cat("\n--- EXTRACTING RAW CHOLANGIOCYTE COUNTS ---\n")

counts <- do.call(
  cbind,
  lapply(batches, read_selected_batch)
)

stopifnot(
  identical(colnames(counts), barcodes[selected]),
  all(counts@x == floor(counts@x))
)

# Recalculate QC metrics from raw UMI counts

mt_genes <- grepl("^MT-", rownames(counts))

stopifnot(any(mt_genes))

qc <- data.frame(
  barcode = colnames(counts),
  nCount_RNA = Matrix::colSums(counts),
  nFeature_RNA = Matrix::colSums(counts > 0)
)

qc$percent.mt <- ifelse(
  qc$nCount_RNA > 0,
  100 * Matrix::colSums(
    counts[mt_genes, , drop = FALSE]
  ) / qc$nCount_RNA,
  NA_real_
)

qc$disease <- meta[qc$barcode, "disease"]
qc$donor_id <- meta[qc$barcode, "donor_id"]
qc$author_percent.mt <- meta[qc$barcode, "author_percent.mt"]

stopifnot(
  all(qc$nFeature_RNA <= qc$nCount_RNA)
)

# Apply QC thresholds to the curated dataset

qc$Pass_QC <-
  qc$nCount_RNA > min_UMI &
  qc$nFeature_RNA > min_genes &
  qc$nFeature_RNA < max_genes &
  (is.infinite(mt_cutoff) | qc$percent.mt < mt_cutoff)

save_table(qc, "Cholangiocyte_QC")

cat("\n--- QC RETENTION ---\n")

print(table(qc$disease, qc$Pass_QC))

# Construct the cholangiocyte Seurat object

keep_cells <- qc$barcode[which(qc$Pass_QC)]

chol <- CreateSeuratObject(
  counts = counts[, keep_cells, drop = FALSE],
  meta.data = meta[keep_cells, , drop = FALSE],
  project = "PSC_cholangiocytes",
  min.cells = 0,
  min.features = 0
)

chol$percent.mt <- setNames(
  qc$percent.mt,
  qc$barcode
)[colnames(chol)]

chol$disease_pretty <- factor(
  ifelse(
    chol$disease == "normal",
    "Normal",
    "PSC"
  ),
  levels = c("Normal", "PSC")
)

chol$log_UMI <- log10(chol$nCount_RNA)

# Validate imported counts and metadata

stopifnot(
  identical(colnames(chol), keep_cells),
  all(
    chol$nCount_RNA ==
      qc$nCount_RNA[
        match(colnames(chol), qc$barcode)
      ]
  ),
  all(
    chol$nFeature_RNA ==
      qc$nFeature_RNA[
        match(colnames(chol), qc$barcode)
      ]
  ),
  !anyNA(chol$percent.mt),
  !anyNA(chol$log_UMI),
  !anyNA(chol$donor_id)
)

cat("\n--- FINAL QC-PASSING CHOLANGIOCYTES ---\n")

print(dim(chol))
print(table(chol$disease_pretty))
print(table(chol$donor_id, chol$disease_pretty))

# Dataset-specific reproducibility checkpoint

stopifnot(
  nrow(chol) == 32596,
  ncol(chol) == 812,
  sum(chol$disease_pretty == "Normal") == 326,
  sum(chol$disease_pretty == "PSC") == 486
)

rm(counts)
invisible(gc())

# Save QC-passing raw count object

saveRDS(
  chol,
  file.path(output_dir, "Cholangiocytes_raw_QC.rds")
)


# ============================================================
# 3. Normalization, dimensionality reduction and markers
# ============================================================

# Reusable embedding workflow

embed_cells <- function(object, nfeatures = 2000,
                        npcs = 20, ndim = 15) {
  
  DefaultAssay(object) <- "RNA"
  
  object <- NormalizeData(
    object,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
  )
  
  object <- FindVariableFeatures(
    object,
    selection.method = "vst",
    nfeatures = nfeatures,
    verbose = FALSE
  )
  
  # Exclude mitochondrial genes from PCA features
  
  hvgs <- VariableFeatures(object)
  hvgs <- hvgs[!grepl("^MT-", hvgs)]
  
  VariableFeatures(object) <- hvgs
  
  # Regress sequencing depth and mitochondrial percentage
  
  object <- ScaleData(
    object,
    features = hvgs,
    vars.to.regress = c("log_UMI", "percent.mt"),
    verbose = FALSE
  )
  
  npcs <- min(
    npcs,
    ncol(object) - 1L,
    length(hvgs) - 1L
  )
  
  object <- RunPCA(
    object,
    features = hvgs,
    npcs = npcs,
    seed.use = 123,
    verbose = FALSE
  )
  
  dims <- seq_len(
    min(ndim, ncol(Embeddings(object, "pca")))
  )
  
  object <- FindNeighbors(
    object,
    reduction = "pca",
    dims = dims,
    k.param = min(20, ncol(object) - 1L),
    verbose = FALSE
  )
  
  object <- FindClusters(
    object,
    resolution = 0.4,
    random.seed = 123,
    verbose = FALSE
  )
  
  object <- RunUMAP(
    object,
    reduction = "pca",
    dims = dims,
    n.neighbors = min(30, ncol(object) - 1L),
    seed.use = 123,
    verbose = FALSE
  )
  
  object
}

# Normalize, cluster and embed all cholangiocytes

chol <- embed_cells(chol)

# Validate processed object

stopifnot(
  ncol(chol) == 812,
  all(c("pca", "umap") %in% Reductions(chol)),
  length(VariableFeatures(chol)) > 0,
  identical(
    rownames(Embeddings(chol, "umap")),
    colnames(chol)
  )
)

cat("\n--- EMBEDDING VALIDATION ---\n")

print(Reductions(chol))
print(length(VariableFeatures(chol)))
print(table(chol$seurat_clusters))
print(table(chol$disease_pretty))

# Save processed object

saveRDS(
  chol,
  file.path(output_dir, "Cholangiocytes_processed.rds")
)


# ------------------------------------------------------------
# Figure 1A. Intrahepatic cholangiocyte UMAP
# ------------------------------------------------------------

p_umap <- DimPlot(
  chol,
  reduction = "umap",
  group.by = "disease_pretty",
  cols = disease_colors,
  pt.size = 1.5,
  raster = FALSE
) +
  labs(
    title = "Intrahepatic cholangiocytes",
    subtitle = "Normal versus PSC",
    x = "UMAP 1",
    y = "UMAP 2"
  ) +
  theme_pub

save_plot(
  p_umap,
  "Fig1A_Cholangiocyte_UMAP",
  8, 6
)


# ------------------------------------------------------------
# Figure 1B. Cholangiocyte markers and CD44 expression
# ------------------------------------------------------------

markers <- c("CD44", "KRT19", "KRT7", "EPCAM")

stopifnot(all(markers %in% rownames(chol)))

p_markers <- FeaturePlot(
  chol,
  features = markers,
  reduction = "umap",
  cols = c("grey85", "red"),
  order = TRUE,
  pt.size = 1.5,
  raster = FALSE,
  ncol = 2
) & theme_pub

save_plot(
  p_markers,
  "Fig1B_Cholangiocyte_markers",
  10, 8
)


# ============================================================
# 3B. Supplementary UMAP diagnostics
# ============================================================

# Donor identity

p_donor_umap <- DimPlot(
  chol,
  reduction = "umap",
  group.by = "donor_id",
  pt.size = 1.5,
  raster = FALSE
) +
  labs(title = "Cholangiocytes by donor") +
  theme_pub

save_plot(
  p_donor_umap,
  "UMAP_by_donor",
  9, 6,
  supp_dir
)

# Technical covariates

p_qc_umap <- FeaturePlot(
  chol,
  features = c(
    "log_UMI",
    "nFeature_RNA",
    "percent.mt"
  ),
  reduction = "umap",
  order = TRUE,
  raster = FALSE,
  ncol = 3
) & theme_pub

save_plot(
  p_qc_umap,
  "UMAP_QC_covariates",
  13, 4.5,
  supp_dir
)

# Unsupervised cluster identities

p_clusters <- DimPlot(
  chol,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  raster = FALSE,
  pt.size = 1.5
) +
  labs(title = "Cholangiocyte clusters") +
  theme_pub

save_plot(
  p_clusters,
  "UMAP_cholangiocyte_clusters",
  8, 6,
  supp_dir
)

# PCA dimensionality diagnostic

p_elbow <- ElbowPlot(
  chol,
  ndims = ncol(Embeddings(chol, "pca"))
) +
  theme_pub

save_plot(
  p_elbow,
  "PCA_elbow_plot",
  6, 4,
  supp_dir
)


# ------------------------------------------------------------
# Harmony donor-integration sensitivity analysis
# ------------------------------------------------------------

# Preserve the primary PCA-based UMAP

set.seed(123)

chol <- harmony::RunHarmony(
  object = chol,
  group.by.vars = "donor_id",
  reduction.use = "pca",
  dims.use = 1:15,
  reduction.save = "harmony"
)

chol <- RunUMAP(
  chol,
  reduction = "harmony",
  dims = 1:15,
  reduction.name = "umap.harmony",
  reduction.key = "hUMAP_",
  seed.use = 123,
  verbose = FALSE
)

stopifnot(
  all(
    c("pca", "umap", "harmony", "umap.harmony") %in%
      Reductions(chol)
  )
)

p_harmony <- DimPlot(
  chol,
  reduction = "umap.harmony",
  group.by = "disease_pretty",
  cols = disease_colors,
  raster = FALSE,
  pt.size = 1.5
) +
  labs(title = "Harmony: disease") +
  theme_pub

p_harmony_donor <- DimPlot(
  chol,
  reduction = "umap.harmony",
  group.by = "donor_id",
  raster = FALSE,
  pt.size = 1.5
) +
  labs(title = "Harmony: donor") +
  theme_pub

save_plot(
  p_harmony + p_harmony_donor,
  "Harmony_sensitivity",
  14, 6,
  supp_dir
)


# ------------------------------------------------------------
# Non-regressed embedding sensitivity analysis
# ------------------------------------------------------------

# Use a separate object to preserve the primary analysis

chol_unreg <- ScaleData(
  chol,
  features = VariableFeatures(chol),
  vars.to.regress = NULL,
  verbose = FALSE
)

chol_unreg <- RunPCA(
  chol_unreg,
  features = VariableFeatures(chol_unreg),
  npcs = 20,
  seed.use = 123,
  verbose = FALSE
)

chol_unreg <- RunUMAP(
  chol_unreg,
  reduction = "pca",
  dims = 1:15,
  seed.use = 123,
  verbose = FALSE
)

p_unreg <- DimPlot(
  chol_unreg,
  reduction = "umap",
  group.by = "disease_pretty",
  cols = disease_colors,
  raster = FALSE,
  pt.size = 1.5
) +
  labs(title = "UMAP without covariate regression") +
  theme_pub

save_plot(
  p_unreg,
  "UMAP_without_covariate_regression",
  8, 6,
  supp_dir
)

rm(chol_unreg)
invisible(gc())


# ============================================================
# Final validation of Sections 1-3
# ============================================================

stopifnot(
  nrow(chol) == 32596,
  ncol(chol) == 812,
  sum(chol$disease_pretty == "Normal") == 326,
  sum(chol$disease_pretty == "PSC") == 486,
  all(
    c("pca", "umap", "harmony", "umap.harmony") %in%
      Reductions(chol)
  )
)

cat("\n--- FINAL OBJECT DIMENSIONS ---\n")
print(dim(chol))

cat("\n--- CELL POPULATIONS ---\n")
print(table(chol$disease_pretty))

cat("\n--- AVAILABLE REDUCTIONS ---\n")
print(Reductions(chol))

cat("\n--- VARIABLE FEATURES ---\n")
print(length(VariableFeatures(chol)))

cat("\n--- CLUSTER SIZES ---\n")
print(table(chol$seurat_clusters))

cat("\n--- RNA LAYERS ---\n")

if (packageVersion("SeuratObject") >= "5.0.0") {
  print(Layers(chol[["RNA"]]))
}

# Save processed object including sensitivity embeddings

saveRDS(
  chol,
  file.path(output_dir, "Cholangiocytes_processed.rds")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo.txt")
)

cat("\nSections 1-3 completed successfully.\n")
cat("Output directory:", output_dir, "\n")


# ============================================================
# 4. CD44 detection and KRT19+ subset analysis
# ============================================================
# Define transcript detection using raw UMI counts

raw <- rna_matrix(chol, "counts")

chol$CD44_status <- factor(
  ifelse(raw["CD44", ] > 0, "CD44+", "CD44-"),
  levels = c("CD44-", "CD44+")
)

chol$KRT19_positive <- as.numeric(raw["KRT19", ]) > 0

chol$CD44_binary <- as.integer(
  chol$CD44_status == "CD44+"
)

print(table(chol$disease_pretty, chol$CD44_status))
print(table(chol$disease_pretty, chol$KRT19_positive))

# Reusable disease-level stacked bar plot

plot_cd44_fraction <- function(object, title) {
  
  df <- object@meta.data %>%
    dplyr::group_by(disease_pretty) %>%
    dplyr::summarise(
      total = n(),
      positive = sum(CD44_status == "CD44+"),
      negative = sum(CD44_status == "CD44-"),
      .groups = "drop"
    )
  
  df$percentage <- 100 * df$positive / df$total
  
  long <- df %>%
    tidyr::pivot_longer(
      cols = c(negative, positive),
      names_to = "status",
      values_to = "n_cells"
    ) %>%
    dplyr::mutate(
      CD44_status = factor(
        ifelse(status == "positive", "CD44+", "CD44-"),
        levels = c("CD44-", "CD44+")
      ),
      fraction = 100 * n_cells / total
    )
  
  p <- ggplot(
    long,
    aes(disease_pretty, fraction, fill = CD44_status)
  ) +
    geom_col(color = "black", width = 0.65) +
    geom_text(
      data = df,
      aes(
        x = disease_pretty,
        y = pmin(percentage + 4, 96),
        label = sprintf("%.1f%%", percentage)
      ),
      inherit.aes = FALSE,
      size = 4.5
    ) +
    geom_text(
      data = df,
      aes(
        x = disease_pretty,
        y = 104,
        label = paste0(positive, "/", total, " cells")
      ),
      inherit.aes = FALSE,
      size = 4
    ) +
    scale_fill_manual(values = cd44_colors) +
    scale_y_continuous(
      breaks = seq(0, 100, 25),
      limits = c(0, 110),
      expand = c(0, 0)
    ) +
    labs(
      x = NULL,
      y = "Cholangiocytes (%)",
      title = title
    ) +
    theme_pub +
    theme(legend.position = "top")
  
  list(plot = p, data = df)
}

# Figure 1C: all annotated cholangiocytes

all_fraction <- plot_cd44_fraction(
  chol,
  "CD44 detection in intrahepatic cholangiocytes"
)

save_plot(
  all_fraction$plot,
  "Fig1C_CD44_fraction_by_disease",
  6, 5
)

save_table(
  all_fraction$data,
  "CD44_fraction_by_disease"
)

# Restrict to KRT19-detectable cholangiocytes

chol_krt19 <- subset(
  chol,
  cells = colnames(chol)[chol$KRT19_positive]
)

# Figure 1D: CD44 detection within KRT19+ cells

krt19_fraction <- plot_cd44_fraction(
  chol_krt19,
  "CD44 detection within KRT19+ cholangiocytes"
)

save_plot(
  krt19_fraction$plot,
  "Fig1D_CD44_fraction_KRT19_positive",
  6, 5
)

save_table(
  krt19_fraction$data,
  "CD44_fraction_KRT19_positive"
)

# Report KRT19 detection rates by disease and donor

krt19_detection <- chol@meta.data %>%
  dplyr::group_by(disease_pretty, donor_id) %>%
  dplyr::summarise(
    total = n(),
    KRT19_positive = sum(KRT19_positive),
    KRT19_percent = 100 * mean(KRT19_positive),
    .groups = "drop"
  )

save_table(krt19_detection, "KRT19_detection_by_donor")

# Independently re-cluster and re-embed KRT19+ cells

chol_krt19 <- embed_cells(chol_krt19)

p_krt19_disease <- DimPlot(
  chol_krt19,
  reduction = "umap",
  group.by = "disease_pretty",
  cols = disease_colors,
  raster = FALSE,
  pt.size = 1.5
) +
  ggtitle("KRT19+ cholangiocytes: Normal versus PSC") +
  theme_pub

p_krt19_clusters <- DimPlot(
  chol_krt19,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  raster = FALSE,
  pt.size = 1.5
) +
  ggtitle("KRT19+ cholangiocyte clusters") +
  theme_pub

save_plot(
  p_krt19_disease + p_krt19_clusters,
  "Fig1E_KRT19_positive_UMAP",
  13, 5.5
)

# Figure 1F: CD44 expression in the new embedding

p_krt19_cd44 <- FeaturePlot(
  chol_krt19,
  features = "CD44",
  reduction = "umap",
  cols = c("grey85", "red"),
  order = TRUE,
  pt.size = 1.5,
  raster = FALSE
) +
  ggtitle("CD44 expression in KRT19+ cholangiocytes") +
  theme_pub

save_plot(
  p_krt19_cd44,
  "Fig1F_KRT19_positive_CD44_expression",
  7, 6
)

# ============================================================
# 5. Paired pseudobulk differential expression in PSC
#    CD44+ versus CD44- cholangiocytes
# ============================================================
# Restrict downstream analyses to PSC cholangiocytes

chol_psc <- subset(
  chol,
  subset = disease_pretty == "PSC"
)

md_psc <- chol_psc@meta.data
raw_psc <- rna_matrix(chol_psc, "counts")

stopifnot(
  identical(colnames(raw_psc), rownames(md_psc))
)

# Paired donor eligibility

donor_counts <- table(
  md_psc$donor_id,
  md_psc$CD44_status
)

print(donor_counts)

eligible_donors <- function(min_cells) {
  
  rownames(donor_counts)[
    donor_counts[, "CD44-"] >= min_cells &
      donor_counts[, "CD44+"] >= min_cells
  ]
}

# Pseudobulk aggregation and paired differential expression

run_pseudobulk <- function(min_cells) {
  
  donors <- eligible_donors(min_cells)
  
  stopifnot(length(donors) >= 3)
  
  md <- md_psc[
    md_psc$donor_id %in% donors,
    ,
    drop = FALSE
  ]
  
  md$donor_id <- factor(md$donor_id)
  
  md$CD44_group <- factor(
    ifelse(md$CD44_status == "CD44+", "pos", "neg"),
    levels = c("neg", "pos")
  )
  
  md$sample_id <- paste(
    md$donor_id,
    md$CD44_group,
    sep = "__"
  )
  
  sample_ids <- unique(md$sample_id)
  
  pb_counts <- vapply(
    sample_ids,
    function(id) {
      
      cells <- rownames(md)[md$sample_id == id]
      
      Matrix::rowSums(
        raw_psc[, cells, drop = FALSE]
      )
    },
    numeric(nrow(raw_psc))
  )
  
  rownames(pb_counts) <- rownames(raw_psc)
  colnames(pb_counts) <- sample_ids
  
  pb_meta <- md[
    match(sample_ids, md$sample_id),
    c("sample_id", "donor_id", "CD44_group"),
    drop = FALSE
  ]
  
  rownames(pb_meta) <- pb_meta$sample_id
  
  pb_meta$n_cells <- as.integer(
    table(md$sample_id)[sample_ids]
  )
  
  stopifnot(
    identical(colnames(pb_counts), rownames(pb_meta)),
    all(pb_counts == floor(pb_counts)),
    all(pb_meta$n_cells >= min_cells)
  )
  
  # Paired design
  design <- model.matrix(
    ~ donor_id + CD44_group,
    data = pb_meta
  )
  
  stopifnot(qr(design)$rank == ncol(design))
  
  y <- edgeR::DGEList(
    counts = pb_counts,
    samples = pb_meta
  )
  
  # Filter low-expression genes
  expressed <- edgeR::filterByExpr(
    y,
    group = pb_meta$CD44_group
  )
  
  y <- y[expressed, , keep.lib.sizes = FALSE]
  
  # Library-size and composition normalization
  y <- edgeR::calcNormFactors(y, method = "TMM")
  
  y <- edgeR::estimateDisp(
    y, design,
    robust = TRUE
  )
  
  fit <- edgeR::glmQLFit(
    y, design,
    robust = TRUE
  )
  
  test <- edgeR::glmQLFTest(
    fit,
    coef = "CD44_grouppos"
  )
  
  de <- edgeR::topTags(
    test,
    n = Inf,
    sort.by = "none"
  )$table
  
  de$gene <- rownames(de)
  
  # Signed quasi-likelihood statistic for GSEA
  de$rank_metric <- sign(de$logFC) * sqrt(de$F)
  
  list(
    de = de,
    samples = pb_meta,
    counts = pb_counts,
    dge = y,
    design = design,
    donors = donors
  )
}

# Primary and sensitivity analyses

pb_primary <- run_pseudobulk(min_pb_cells)
pb_sensitivity <- run_pseudobulk(1)

save_table(
  pb_primary$de,
  "Pseudobulk_DE_min5"
)

save_table(
  pb_primary$samples,
  "Pseudobulk_samples_min5"
)

save_table(
  pb_sensitivity$de,
  "Pseudobulk_DE_min1"
)

save_table(
  pb_sensitivity$samples,
  "Pseudobulk_samples_min1"
)

print(pb_primary$samples)

# ============================================================
# 6. Gene set enrichment analysis (GSEA)
#    Hallmark pathways and targeted GO biological processes
# ============================================================

# Retrieve curated gene sets

hallmark_df <- msigdbr(
  species = "Homo sapiens",
  collection = "H"
)

go_bp_df <- msigdbr(
  species = "Homo sapiens",
  collection = "C5",
  subcollection = "GO:BP"
)

hallmark_sets <- split(
  hallmark_df$gene_symbol,
  hallmark_df$gs_name
)

get_go_genes <- function(name) {
  
  genes <- unique(
    go_bp_df$gene_symbol[
      go_bp_df$gs_name == name
    ]
  )
  
  stopifnot(length(genes) > 0)
  
  genes
}

go_sets <- list(
  Mechanical_response = get_go_genes(
    "GOBP_RESPONSE_TO_MECHANICAL_STIMULUS"
  ),
  HA_biosynthesis = get_go_genes(
    "GOBP_HYALURONAN_BIOSYNTHETIC_PROCESS"
  )
)

# Exclude the gene used to define the comparison

hallmark_sets <- lapply(
  hallmark_sets,
  function(g) setdiff(unique(g), "CD44")
)

go_sets <- lapply(
  go_sets,
  function(g) setdiff(unique(g), "CD44")
)

save_table(
  data.frame(
    MSigDB_version = unique(go_bp_df$db_version)
  ),
  "MSigDB_version"
)

# Generate a directional gene ranking

make_ranks <- function(de) {
  
  valid <- is.finite(de$rank_metric) &
    de$gene != "CD44"
  
  ranks <- setNames(
    de$rank_metric[valid],
    de$gene[valid]
  )
  
  stopifnot(!anyDuplicated(names(ranks)))
  
  sort(ranks, decreasing = TRUE)
}

run_gsea <- function(ranks, pathways, min_size = 10) {
  
  set.seed(123)
  
  fgsea::fgseaMultilevel(
    pathways = pathways,
    stats = ranks,
    minSize = min_size,
    maxSize = 500,
    eps = 0,
    nproc = 1
  )
}

export_gsea <- function(result, name) {
  
  df <- as.data.frame(result)
  
  df$leadingEdge <- vapply(
    df$leadingEdge,
    paste,
    collapse = ";",
    FUN.VALUE = character(1)
  )
  
  save_table(df, name)
}

ranks_primary <- make_ranks(pb_primary$de)
ranks_sensitivity <- make_ranks(pb_sensitivity$de)

fgsea_h <- run_gsea(
  ranks_primary,
  hallmark_sets
)

fgsea_h_sensitivity <- run_gsea(
  ranks_sensitivity,
  hallmark_sets
)

# Targeted GO analysis
# Smaller minimum size accommodates the 12-gene HA set

fgsea_go <- run_gsea(
  ranks_primary,
  go_sets,
  min_size = 5
)

fgsea_go_sensitivity <- run_gsea(
  ranks_sensitivity,
  go_sets,
  min_size = 5
)

export_gsea(fgsea_h, "Hallmark_GSEA_min5")
export_gsea(fgsea_h_sensitivity, "Hallmark_GSEA_min1")
export_gsea(fgsea_go, "Targeted_GO_GSEA_min5")
export_gsea(fgsea_go_sensitivity, "Targeted_GO_GSEA_min1")

print(fgsea_go)


hallmark_plot_df <- as.data.frame(fgsea_h) %>%
  dplyr::filter(!is.na(padj), padj < 0.05) %>%
  dplyr::mutate(
    Direction = ifelse(
      NES > 0,
      "Enriched in CD44+",
      "Enriched in CD44-"
    ),
    Pathway = gsub(
      "_", " ",
      sub("^HALLMARK_", "", pathway)
    )
  ) %>%
  dplyr::group_by(Direction) %>%
  dplyr::slice_min(
    order_by = padj,
    n = 12,
    with_ties = FALSE
  ) %>%
  dplyr::ungroup()

if (nrow(hallmark_plot_df) > 0) {
  
  p_hallmark <- ggplot(
    hallmark_plot_df,
    aes(
      x = Direction,
      y = reorder(Pathway, NES)
    )
  ) +
    geom_point(
      aes(
        color = NES,
        size = -log10(pmax(padj, 1e-300))
      )
    ) +
    scale_color_gradient2(
      low = "navy",
      mid = "white",
      high = "firebrick",
      midpoint = 0
    ) +
    scale_size_continuous(range = c(2, 8)) +
    labs(
      x = NULL,
      y = NULL,
      color = "NES",
      size = "-log10(FDR)",
      title = "Hallmark pathway enrichment",
      subtitle = "Paired donor-level pseudobulk GSEA"
    ) +
    theme_pub +
    theme(
      legend.title = element_text(
        face = "bold",
        size = 12
      ),
      legend.text = element_text(size = 11),
      legend.position = "right"
    )
  
} else {
  
  p_hallmark <- ggplot() +
    annotate(
      "text",
      x = 0,
      y = 0,
      label = "No Hallmark pathways at FDR < 0.05"
    ) +
    theme_void()
}

save_plot(
  p_hallmark,
  "Fig2A_Hallmark_GSEA",
  10, 7
)

# ============================================================
# 6B. Targeted GO GSEA: response to mechanical stimulus
# ============================================================

# Prepare combined HA biosynthesis and regulation signature
# Retained for subsequent AUCell analysis in Section 7

ha_combined_terms <- c(
  "GOBP_HYALURONAN_BIOSYNTHETIC_PROCESS",
  "GOBP_REGULATION_OF_HYALURONAN_BIOSYNTHETIC_PROCESS"
)

ha_combined_genes <- unique(
  go_bp_df$gene_symbol[
    go_bp_df$gs_name %in% ha_combined_terms
  ]
)

ha_combined_genes <- setdiff(
  ha_combined_genes,
  "CD44"
)

go_sets$HA_biosynthesis <- ha_combined_genes

save_table(
  data.frame(Gene = ha_combined_genes),
  "HA_biosynthesis_and_regulation_gene_set"
)


# ------------------------------------------------------------
# Gene-set coverage diagnostics
# ------------------------------------------------------------

go_coverage <- data.frame(
  Pathway = names(go_sets),
  Original_size = lengths(go_sets),
  Primary_overlap = sapply(
    go_sets,
    function(g) sum(g %in% names(ranks_primary))
  ),
  Sensitivity_overlap = sapply(
    go_sets,
    function(g) sum(g %in% names(ranks_sensitivity))
  )
)

print(go_coverage, row.names = FALSE)

save_table(
  go_coverage,
  "Targeted_GO_gene_set_coverage"
)

# HA biosynthesis and regulation is not tested by GSEA
# because only four genes are represented in the rankings.


# ------------------------------------------------------------
# Targeted mechanical response GSEA
# ------------------------------------------------------------

mechanical_sets <- go_sets["Mechanical_response"]

fgsea_go <- run_gsea(
  ranks_primary,
  mechanical_sets,
  min_size = 5
)

fgsea_go_sensitivity <- run_gsea(
  ranks_sensitivity,
  mechanical_sets,
  min_size = 5
)

export_gsea(
  fgsea_go,
  "Mechanical_response_GSEA_min5"
)

export_gsea(
  fgsea_go_sensitivity,
  "Mechanical_response_GSEA_min1"
)

print(fgsea_go)
print(fgsea_go_sensitivity)


# ------------------------------------------------------------
# Reusable GSEA enrichment plotting function
# ------------------------------------------------------------

plot_targeted_gsea <- function(
    pathway_name,
    pathway_title,
    ranks,
    gene_sets,
    gsea_results
) {
  
  result <- as.data.frame(gsea_results)
  
  result <- result[
    result$pathway == pathway_name,
    ,
    drop = FALSE
  ]
  
  stopifnot(nrow(result) == 1)
  
  # Genes represented in the ranked transcriptome
  
  pathway_genes <- intersect(
    gene_sets[[pathway_name]],
    names(ranks)
  )
  
  # Statistical annotation
  
  annotation <- paste0(
    "NES = ", sprintf("%.2f", result$NES),
    " | Nominal P = ",
    format.pval(result$pval, digits = 3),
    "\n",
    "Gene set size = ", result$size
  )
  
  p <- fgsea::plotEnrichment(
    pathway_genes,
    ranks
  ) +
    labs(
      title = pathway_title,
      subtitle = annotation,
      x = "Ranked genes (CD44+ versus CD44-)",
      y = "Running enrichment score"
    ) +
    theme_pub +
    theme(
      plot.subtitle = element_text(size = 11),
      plot.title = element_text(
        face = "bold",
        size = 15
      )
    )
  
  p
}


# ------------------------------------------------------------
# Figure 2B. Response to mechanical stimulus
# Primary analysis: five paired PSC donors
# ------------------------------------------------------------

p_mechanical_gsea <- plot_targeted_gsea(
  pathway_name = "Mechanical_response",
  pathway_title = "Response to mechanical stimulus",
  ranks = ranks_primary,
  gene_sets = mechanical_sets,
  gsea_results = fgsea_go
)

save_plot(
  p_mechanical_gsea,
  "Fig2B_Mechanical_response_GSEA",
  7, 5
)


# ------------------------------------------------------------
# Supplementary: seven-donor sensitivity analysis
# ------------------------------------------------------------

p_mechanical_sensitivity <- plot_targeted_gsea(
  pathway_name = "Mechanical_response",
  pathway_title = "Response to mechanical stimulus",
  ranks = ranks_sensitivity,
  gene_sets = mechanical_sets,
  gsea_results = fgsea_go_sensitivity
)

save_plot(
  p_mechanical_sensitivity,
  "Mechanical_response_GSEA_sensitivity_min1",
  7, 5,
  supp_dir
)


# ------------------------------------------------------------
# Compare primary and sensitivity GSEA results
# ------------------------------------------------------------

go_comparison <- dplyr::bind_rows(
  as.data.frame(fgsea_go) %>%
    dplyr::mutate(
      Analysis = "Primary (5 donors)"
    ),
  as.data.frame(fgsea_go_sensitivity) %>%
    dplyr::mutate(
      Analysis = "Sensitivity (7 donors)"
    )
) %>%
  dplyr::select(
    Analysis,
    pathway,
    size,
    ES,
    NES,
    pval,
    padj
  )

# Conservative adjustment for the two originally intended
# targeted GO pathways

go_comparison$P_Bonferroni_planned2 <- pmin(
  1,
  2 * go_comparison$pval
)

print(go_comparison, row.names = FALSE)

save_table(
  go_comparison,
  "Mechanical_response_GSEA_comparison"
)

cat("\nSection 6B completed successfully.\n")



# ============================================================
# 7B. AUCell statistical comparisons and visualization
# ============================================================

scores <- c("Mechanical_AUC", "HA_AUC")

# Significance annotation function

p_to_stars <- function(p) {
  as.character(cut(
    p,
    breaks = c(-Inf, 0.0001, 0.001, 0.01, 0.05, Inf),
    labels = c("****", "***", "**", "*", "ns"),
    right = FALSE
  ))
}


# ------------------------------------------------------------
# 7B.1. Pooled single-cell Wilcoxon tests
# ------------------------------------------------------------

# Descriptive inference: does not account for donor dependence

auc_pooled_tests <- data.frame(
  Signature = scores,
  P_value = sapply(scores, function(score) {
    wilcox.test(
      reformulate("CD44_status", response = score),
      data = md_psc,
      exact = FALSE
    )$p.value
  }),
  row.names = NULL
)

auc_pooled_tests$P_Holm <- p.adjust(
  auc_pooled_tests$P_value, method = "holm"
)

auc_pooled_tests$Significance <- p_to_stars(
  auc_pooled_tests$P_Holm
)

print(auc_pooled_tests, row.names = FALSE)

save_table(
  auc_pooled_tests,
  "AUCell_pooled_Wilcoxon_tests"
)


# ------------------------------------------------------------
# 7B.2. Aggregate AUCell scores by donor and CD44 status
# ------------------------------------------------------------

auc_donor <- md_psc %>%
  dplyr::group_by(donor_id, CD44_status) %>%
  dplyr::summarise(
    N_cells = n(),
    Mechanical_AUC = mean(Mechanical_AUC),
    HA_AUC = mean(HA_AUC),
    .groups = "drop"
  )

auc_donor_paired <- auc_donor %>%
  dplyr::mutate(
    Group = ifelse(CD44_status == "CD44+", "pos", "neg")
  ) %>%
  dplyr::select(-CD44_status) %>%
  tidyr::pivot_wider(
    names_from = Group,
    values_from = c(N_cells, Mechanical_AUC, HA_AUC)
  ) %>%
  dplyr::filter(
    !is.na(N_cells_neg),
    !is.na(N_cells_pos)
  ) %>%
  dplyr::mutate(
    Mechanical_delta = Mechanical_AUC_pos - Mechanical_AUC_neg,
    HA_delta = HA_AUC_pos - HA_AUC_neg
  )

save_table(auc_donor, "AUCell_mean_scores_by_donor")
save_table(auc_donor_paired, "AUCell_paired_donor_scores")

print(auc_donor_paired, n = Inf, width = Inf)


# ------------------------------------------------------------
# 7B.3. Paired donor-level Wilcoxon tests
# ------------------------------------------------------------

run_auc_paired_test <- function(score, min_cells = 1) {
  
  d <- auc_donor_paired %>%
    dplyr::filter(
      N_cells_neg >= min_cells,
      N_cells_pos >= min_cells
    )
  
  negative <- d[[paste0(score, "_neg")]]
  positive <- d[[paste0(score, "_pos")]]
  delta <- positive - negative
  
  stopifnot(
    length(delta) >= 3,
    all(is.finite(delta))
  )
  
  use_exact <- all(delta != 0) &&
    !anyDuplicated(abs(delta))
  
  p_value <- if (all(delta == 0)) {
    1
  } else {
    wilcox.test(
      positive, negative,
      paired = TRUE,
      alternative = "two.sided",
      exact = use_exact
    )$p.value
  }
  
  data.frame(
    Signature = score,
    Min_cells = min_cells,
    N_donors = nrow(d),
    Donors_increased = sum(delta > 0),
    Donors_decreased = sum(delta < 0),
    Mean_difference = mean(delta),
    Median_difference = median(delta),
    P_value = p_value
  )
}

# Primary and sensitivity analyses: minimum 1, 5 or 10 cells

auc_all_paired_tests <- dplyr::bind_rows(
  lapply(c(1, 5, 10), function(threshold) {
    dplyr::bind_rows(
      lapply(scores, run_auc_paired_test,
             min_cells = threshold)
    )
  })
) %>%
  dplyr::group_by(Min_cells) %>%
  dplyr::mutate(
    P_Holm = p.adjust(P_value, method = "holm"),
    Significance = p_to_stars(P_Holm)
  ) %>%
  dplyr::ungroup()

auc_paired_tests <- auc_all_paired_tests %>%
  dplyr::filter(Min_cells == 1)

auc_paired_sensitivity <- auc_all_paired_tests %>%
  dplyr::filter(Min_cells > 1)

print(auc_all_paired_tests, n = Inf, width = Inf)

save_table(
  auc_paired_tests,
  "AUCell_paired_donor_Wilcoxon_tests"
)

save_table(
  auc_paired_sensitivity,
  "AUCell_paired_donor_sensitivity"
)


# ------------------------------------------------------------
# 7B.4. Unified violin plotting function
# ------------------------------------------------------------

plot_auc_violin <- function(
    score,
    pathway_title,
    analysis = c("paired", "pooled")
) {
  
  analysis <- match.arg(analysis)
  
  results <- if (analysis == "paired") {
    auc_paired_tests
  } else {
    auc_pooled_tests
  }
  
  result <- results[results$Signature == score, , drop = FALSE]
  
  stopifnot(nrow(result) == 1)
  
  values <- md_psc[[score]]
  yrange <- diff(range(values))
  
  if (yrange == 0) yrange <- 0.01
  
  bracket_y <- max(values) + 0.08 * yrange
  bracket_tip <- 0.025 * yrange
  
  test_label <- if (analysis == "paired") {
    paste0("Paired donor Wilcoxon test: n = ", result$N_donors)
  } else {
    "Pooled-cell Wilcoxon test"
  }
  
  caption_label <- if (analysis == "paired") {
    "Violins show all cells; tests use paired donor means"
  } else {
    paste0(
      sum(md_psc$CD44_status == "CD44-"), " CD44- and ",
      sum(md_psc$CD44_status == "CD44+"), " CD44+ cells\n",
      "Not adjusted for donor dependence"
    )
  }
  
  ggplot(
    md_psc,
    aes(
      x = CD44_status,
      y = .data[[score]],
      fill = CD44_status
    )
  ) +
    geom_violin(
      trim = TRUE, scale = "width",
      color = "black", linewidth = 0.5
    ) +
    geom_boxplot(
      width = 0.15, outlier.shape = NA,
      fill = "white", linewidth = 0.5
    ) +
    geom_jitter(
      position = position_jitter(
        width = 0.10, height = 0, seed = 123
      ),
      size = 0.8, alpha = 0.25
    ) +
    
    # Significance bracket
    
    annotate(
      "segment",
      x = c(1, 1, 2),
      xend = c(2, 1, 2),
      y = bracket_y,
      yend = c(
        bracket_y,
        bracket_y - bracket_tip,
        bracket_y - bracket_tip
      ),
      linewidth = 0.6
    ) +
    annotate(
      "text",
      x = 1.5,
      y = bracket_y + 0.04 * yrange,
      label = as.character(result$Significance),
      size = 6,
      fontface = "bold"
    ) +
    
    scale_fill_manual(values = cd44_colors) +
    scale_y_continuous(
      expand = expansion(mult = c(0.03, 0.18))
    ) +
    labs(
      x = NULL,
      y = "AUCell score",
      title = pathway_title,
      subtitle = paste0(
        "PSC intrahepatic cholangiocytes\n",
        test_label, "\n",
        "Holm-adjusted P = ",
        format.pval(result$P_Holm, digits = 3, eps = 1e-16)
      ),
      caption = caption_label
    ) +
    theme_pub +
    theme(
      legend.position = "none",
      plot.title = element_text(size = 14),
      plot.subtitle = element_text(size = 11),
      plot.caption = element_text(size = 9)
    )
}


# ------------------------------------------------------------
# 7B.5. Generate pooled-cell and donor-paired violin plots
# ------------------------------------------------------------

mechanical_title <- "Response to mechanical stimulus"
ha_title <- "Hyaluronan biosynthesis\nand regulation"

# Pooled single-cell comparisons

p_mechanical_pooled <- plot_auc_violin(
  "Mechanical_AUC", mechanical_title, "pooled"
)

p_ha_pooled <- plot_auc_violin(
  "HA_AUC", ha_title, "pooled"
)

p_auc_pooled_combined <- p_mechanical_pooled + p_ha_pooled

save_plot(
  p_mechanical_pooled,
  "Mechanical_response_AUCell_pooled", 6, 5.5
)

save_plot(
  p_ha_pooled,
  "HA_biosynthesis_and_regulation_AUCell_pooled", 6, 5.5
)

save_plot(
  p_auc_pooled_combined,
  "AUCell_pooled_pathway_scores", 13, 5.5
)

# Paired donor-level comparisons

p_mechanical_auc <- plot_auc_violin(
  "Mechanical_AUC", mechanical_title, "paired"
)

p_ha_auc <- plot_auc_violin(
  "HA_AUC", ha_title, "paired"
)

p_auc_combined <- p_mechanical_auc + p_ha_auc

save_plot(
  p_mechanical_auc,
  "Fig2C_Mechanical_response_AUCell", 6, 5.5
)

save_plot(
  p_ha_auc,
  "Fig2D_HA_biosynthesis_and_regulation_AUCell", 6, 5.5
)

save_plot(
  p_auc_combined,
  "Fig2CD_AUCell_pathway_scores", 13, 5.5
)


# ------------------------------------------------------------
# 7B.6. Descriptive statistics
# ------------------------------------------------------------

auc_summary <- md_psc %>%
  dplyr::group_by(CD44_status) %>%
  dplyr::summarise(
    N_cells = n(),
    Mechanical_mean = mean(Mechanical_AUC),
    Mechanical_median = median(Mechanical_AUC),
    Mechanical_SD = sd(Mechanical_AUC),
    HA_mean = mean(HA_AUC),
    HA_median = median(HA_AUC),
    HA_SD = sd(HA_AUC),
    .groups = "drop"
  )

print(auc_summary, width = Inf)

save_table(auc_summary, "AUCell_descriptive_statistics")

cat("\nSection 7B completed successfully.\n")



# ============================================================
# 7D. Donor-paired AUCell pathway signature analysis
# ============================================================

# Reusable paired donor plotting function

plot_auc_donor_paired <- function(
    score,
    pathway_title,
    min_cells = 1
) {
  
  # Select eligible paired donors
  
  donors <- auc_donor_paired %>%
    dplyr::filter(
      N_cells_neg >= min_cells,
      N_cells_pos >= min_cells
    ) %>%
    dplyr::pull(donor_id)
  
  # Retrieve donor-level mean AUC scores
  
  plot_df <- auc_donor %>%
    dplyr::filter(donor_id %in% donors)
  
  # Retrieve previously calculated statistics
  
  result <- auc_all_paired_tests %>%
    dplyr::filter(
      Signature == score,
      Min_cells == min_cells
    )
  
  stopifnot(
    nrow(result) == 1,
    length(donors) == result$N_donors
  )
  
  # Calculate significance bracket position
  
  values <- plot_df[[score]]
  yrange <- diff(range(values))
  
  if (yrange == 0) yrange <- 0.01
  
  bracket_y <- max(values) + 0.10 * yrange
  bracket_tip <- 0.025 * yrange
  
  ggplot(
    plot_df,
    aes(
      x = CD44_status,
      y = .data[[score]]
    )
  ) +
    
    # Connect paired populations within each donor
    
    geom_line(
      aes(group = donor_id, color = donor_id),
      linewidth = 0.9,
      alpha = 0.8
    ) +
    
    # Individual donor means
    
    geom_point(
      aes(fill = CD44_status),
      shape = 21,
      size = 4,
      color = "black",
      stroke = 0.7
    ) +
    
    # Group median of donor means
    
    stat_summary(
      aes(group = CD44_status),
      fun = median,
      geom = "crossbar",
      width = 0.25,
      color = "black",
      linewidth = 0.6
    ) +
    
    # Significance bracket
    
    annotate(
      "segment",
      x = c(1, 1, 2),
      xend = c(2, 1, 2),
      y = bracket_y,
      yend = c(
        bracket_y,
        bracket_y - bracket_tip,
        bracket_y - bracket_tip
      ),
      linewidth = 0.6
    ) +
    
    annotate(
      "text",
      x = 1.5,
      y = bracket_y + 0.05 * yrange,
      label = result$Significance,
      size = 6,
      fontface = "bold"
    ) +
    
    scale_fill_manual(values = cd44_colors) +
    
    scale_y_continuous(
      expand = expansion(mult = c(0.05, 0.18))
    ) +
    
    labs(
      title = pathway_title,
      subtitle = paste0(
        "PSC intrahepatic cholangiocytes\n",
        "Paired donor Wilcoxon test: n = ",
        result$N_donors,
        "\nHolm-adjusted P = ",
        format.pval(result$P_Holm, digits = 3)
      ),
      x = NULL,
      y = "Mean AUCell score per donor",
      color = "Donor",
      caption = paste0(
        result$Donors_increased, "/",
        result$N_donors,
        " donors exhibit increased scores\n",
        "Minimum ", min_cells,
        " cell(s) per population per donor"
      )
    ) +
    
    theme_pub +
    
    guides(fill = "none") +
    
    theme(
      legend.title = element_text(face = "bold"),
      legend.position = "right",
      plot.title = element_text(size = 14),
      plot.subtitle = element_text(size = 11),
      plot.caption = element_text(size = 9)
    )
}


# ------------------------------------------------------------
# 7D.1. Primary analysis: seven paired PSC donors
# ------------------------------------------------------------

p_mechanical_paired <- plot_auc_donor_paired(
  "Mechanical_AUC",
  "Response to mechanical stimulus",
  min_cells = 1
)

p_ha_paired <- plot_auc_donor_paired(
  "HA_AUC",
  "Hyaluronan biosynthesis\nand regulation",
  min_cells = 1
)

save_plot(
  p_mechanical_paired,
  "Fig2E_Mechanical_response_AUCell_donor_paired",
  7, 5.5
)

save_plot(
  p_ha_paired,
  "Fig2F_HA_AUCell_donor_paired",
  7, 5.5
)

save_plot(
  (p_mechanical_paired + p_ha_paired) +
    patchwork::plot_layout(guides = "collect"),
  "Fig2EF_AUCell_donor_paired",
  13, 5.5
)


# ------------------------------------------------------------
# 7D.2. Sensitivity analysis: five paired PSC donors
# Same donor eligibility criterion as primary pseudobulk GSEA
# ------------------------------------------------------------

p_mechanical_paired_min5 <- plot_auc_donor_paired(
  "Mechanical_AUC",
  "Response to mechanical stimulus",
  min_cells = 5
)

p_ha_paired_min5 <- plot_auc_donor_paired(
  "HA_AUC",
  "Hyaluronan biosynthesis\nand regulation",
  min_cells = 5
)

save_plot(
  (p_mechanical_paired_min5 + p_ha_paired_min5) +
    patchwork::plot_layout(guides = "collect"),
  "AUCell_donor_paired_min5",
  13, 5.5, supp_dir
)


# ------------------------------------------------------------
# 7D.3. Strict sensitivity analysis: three paired PSC donors
# ------------------------------------------------------------

p_mechanical_paired_min10 <- plot_auc_donor_paired(
  "Mechanical_AUC",
  "Response to mechanical stimulus",
  min_cells = 10
)

p_ha_paired_min10 <- plot_auc_donor_paired(
  "HA_AUC",
  "Hyaluronan biosynthesis\nand regulation",
  min_cells = 10
)

save_plot(
  (p_mechanical_paired_min10 + p_ha_paired_min10) +
    patchwork::plot_layout(guides = "collect"),
  "AUCell_donor_paired_min10",
  13, 5.5, supp_dir
)


# ------------------------------------------------------------
# 7D.4. Summarize donor-level results
# ------------------------------------------------------------

print(auc_all_paired_tests, n = Inf, width = Inf)

save_table(
  auc_all_paired_tests,
  "AUCell_donor_paired_all_thresholds"
)

cat("\nSection 7D completed successfully.\n")



# ============================================================
# 8. Correlation between CD44 expression and AUCell scores
#    Mechanical response and HA biosynthesis and regulation
# ============================================================

# Define signatures and analysis populations

cor_scores <- c("Mechanical_AUC", "HA_AUC")

cor_populations <- list(
  All_PSC = md_psc,
  CD44_positive = md_psc %>%
    dplyr::filter(CD44_status == "CD44+")
)


# ------------------------------------------------------------
# 8.1. Spearman and Pearson correlation analysis
# ------------------------------------------------------------

run_auc_correlation <- function(d, score, method) {
  
  x <- d$CD44_expression
  y <- d[[score]]
  
  valid <- is.finite(x) & is.finite(y)
  
  x <- x[valid]
  y <- y[valid]
  
  if (
    length(x) < 3 ||
    length(unique(x)) < 2 ||
    length(unique(y)) < 2
  ) {
    return(data.frame(
      N_cells = length(x),
      Correlation = NA_real_,
      P_value = NA_real_
    ))
  }
  
  test <- if (method == "spearman") {
    cor.test(x, y, method = method, exact = FALSE)
  } else {
    cor.test(x, y, method = method)
  }
  
  data.frame(
    N_cells = length(x),
    Correlation = unname(test$estimate),
    P_value = test$p.value
  )
}

cor_results <- dplyr::bind_rows(
  lapply(names(cor_populations), function(pop) {
    
    dplyr::bind_rows(
      lapply(cor_scores, function(score) {
        
        dplyr::bind_rows(
          lapply(c("spearman", "pearson"), function(method) {
            
            result <- run_auc_correlation(
              cor_populations[[pop]],
              score,
              method
            )
            
            data.frame(
              Population = pop,
              Signature = score,
              Method = method,
              result
            )
          })
        )
      })
    )
  })
) %>%
  dplyr::group_by(Method) %>%
  dplyr::mutate(
    P_Holm = p.adjust(P_value, method = "holm")
  ) %>%
  dplyr::ungroup()

print(cor_results, n = Inf, width = Inf)

save_table(
  cor_results,
  "CD44_AUCell_correlation_results"
)


# ------------------------------------------------------------
# 8.2. Spearman correlation scatter plots
# ------------------------------------------------------------

plot_auc_correlation <- function(
    score,
    pathway_title,
    population = "All_PSC"
) {
  
  d <- cor_populations[[population]]
  
  result <- cor_results %>%
    dplyr::filter(
      Population == population,
      Signature == score,
      Method == "spearman"
    )
  
  stopifnot(nrow(result) == 1)
  
  population_label <- if (population == "All_PSC") {
    "All PSC intrahepatic cholangiocytes"
  } else {
    "CD44+ PSC intrahepatic cholangiocytes"
  }
  
  ggplot(
    d,
    aes(
      x = CD44_expression,
      y = .data[[score]]
    )
  ) +
    geom_point(
      aes(color = CD44_status),
      size = 1.8,
      alpha = 0.55
    ) +
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      se = FALSE,
      color = "black",
      linewidth = 0.8
    ) +
    scale_color_manual(values = cd44_colors) +
    labs(
      title = pathway_title,
      subtitle = paste0(
        population_label, "\n",
        "Spearman \u03C1 = ",
        sprintf("%.3f", result$Correlation),
        " | n = ", result$N_cells, "\n",
        "Holm-adjusted P = ",
        format.pval(
          result$P_Holm,
          digits = 3,
          eps = 1e-16
        )
      ),
      x = "CD44 expression (log-normalized)",
      y = "AUCell score",
      caption = paste0(
        "Pooled-cell correlation; descriptive inference\n",
        "Not adjusted for donor dependence or transcript recovery"
      )
    ) +
    theme_pub +
    theme(
      legend.position = "none",
      plot.title = element_text(size = 14),
      plot.subtitle = element_text(size = 11),
      plot.caption = element_text(size = 9)
    )
}


# ------------------------------------------------------------
# 8.3. Correlations across all PSC cholangiocytes
# ------------------------------------------------------------

p_cor_mechanical_all <- plot_auc_correlation(
  "Mechanical_AUC",
  "Response to mechanical stimulus",
  "All_PSC"
)

p_cor_ha_all <- plot_auc_correlation(
  "HA_AUC",
  "Hyaluronan biosynthesis\nand regulation",
  "All_PSC"
)

save_plot(
  p_cor_mechanical_all,
  "CD44_Mechanical_AUC_correlation_all",
  7, 5.5
)

save_plot(
  p_cor_ha_all,
  "CD44_HA_AUC_correlation_all",
  7, 5.5
)

save_plot(
  p_cor_mechanical_all + p_cor_ha_all,
  "CD44_AUCell_correlations_all_PSC",
  14, 5.5
)


# ------------------------------------------------------------
# 8.4. Correlations within CD44+ PSC cholangiocytes
# ------------------------------------------------------------

p_cor_mechanical_pos <- plot_auc_correlation(
  "Mechanical_AUC",
  "Response to mechanical stimulus",
  "CD44_positive"
)

p_cor_ha_pos <- plot_auc_correlation(
  "HA_AUC",
  "Hyaluronan biosynthesis\nand regulation",
  "CD44_positive"
)

save_plot(
  p_cor_mechanical_pos,
  "CD44_Mechanical_AUC_correlation_positive",
  7, 5.5
)

save_plot(
  p_cor_ha_pos,
  "CD44_HA_AUC_correlation_positive",
  7, 5.5
)

save_plot(
  p_cor_mechanical_pos + p_cor_ha_pos,
  "CD44_AUCell_correlations_positive_only",
  14, 5.5
)


# ------------------------------------------------------------
# 8.5. Combined correlation figure
# ------------------------------------------------------------

p_cor_combined <-
  (p_cor_mechanical_all + p_cor_ha_all) /
  (p_cor_mechanical_pos + p_cor_ha_pos)

save_plot(
  p_cor_combined,
  "CD44_AUCell_correlations_combined",
  14, 11
)


# ------------------------------------------------------------
# 8.6. Within-donor Spearman correlations
# ------------------------------------------------------------

# Require at least 10 cells in the analyzed population
# and sufficient variation in expression and AUC scores

min_cor_cells <- 10

cor_donor <- dplyr::bind_rows(
  lapply(names(cor_populations), function(pop) {
    
    donor_data <- split(
      cor_populations[[pop]],
      cor_populations[[pop]]$donor_id,
      drop = TRUE
    )
    
    dplyr::bind_rows(
      lapply(names(donor_data), function(donor) {
        
        d <- donor_data[[donor]]
        
        if (nrow(d) < min_cor_cells) return(NULL)
        
        dplyr::bind_rows(
          lapply(cor_scores, function(score) {
            
            result <- run_auc_correlation(
              d, score, "spearman"
            )
            
            data.frame(
              Population = pop,
              Donor = donor,
              Signature = score,
              result
            )
          })
        )
      })
    )
  })
)

cor_donor$Estimable <- is.finite(cor_donor$Correlation)

print(cor_donor, n = Inf, width = Inf)

save_table(
  cor_donor,
  "CD44_AUCell_within_donor_correlations"
)


# ------------------------------------------------------------
# 8.7. Summarize within-donor correlation consistency
# ------------------------------------------------------------

cor_donor_summary <- cor_donor %>%
  dplyr::filter(Estimable) %>%
  dplyr::group_by(Population, Signature) %>%
  dplyr::summarise(
    N_donors = n(),
    Mean_rho = mean(Correlation),
    Median_rho = median(Correlation),
    Min_rho = min(Correlation),
    Max_rho = max(Correlation),
    Positive_donors = sum(Correlation > 0),
    Negative_donors = sum(Correlation < 0),
    .groups = "drop"
  )

print(cor_donor_summary, width = Inf)

save_table(
  cor_donor_summary,
  "CD44_AUCell_within_donor_summary"
)


# ------------------------------------------------------------
# 8.8. Visualize within-donor correlation coefficients
# ------------------------------------------------------------

cor_donor_plot <- cor_donor %>%
  dplyr::filter(Estimable) %>%
  dplyr::mutate(
    Pathway = ifelse(
      Signature == "Mechanical_AUC",
      "Response to mechanical stimulus",
      "HA biosynthesis and regulation"
    ),
    Population = factor(
      Population,
      levels = c("All_PSC", "CD44_positive"),
      labels = c("All PSC cells", "CD44+ cells only")
    )
  )

p_cor_donor <- ggplot(
  cor_donor_plot,
  aes(
    x = Donor,
    y = Correlation,
    color = Donor
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_point(size = 4) +
  facet_grid(Pathway ~ Population) +
  scale_y_continuous(
    limits = c(-1, 1),
    breaks = seq(-1, 1, 0.5)
  ) +
  labs(
    title = "Within-donor CD44–AUCell correlations",
    subtitle = "PSC intrahepatic cholangiocytes",
    x = NULL,
    y = "Spearman correlation coefficient",
    caption = "Minimum 10 cells per analyzed donor population"
  ) +
  theme_pub +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(size = 11)
  )

save_plot(
  p_cor_donor,
  "CD44_AUCell_within_donor_correlations",
  12, 8, supp_dir
)

cat("\nSection 8 completed successfully.\n")


# ============================================================
# 9. Per-donor CD44+ cholangiocyte fraction
# ============================================================

donor_fraction <- chol@meta.data %>%
  dplyr::group_by(disease_pretty, donor_id) %>%
  dplyr::summarise(
    Total = n(),
    Positive = sum(CD44_status == "CD44+"),
    Negative = sum(CD44_status == "CD44-"),
    Percent = 100 * Positive / Total,
    .groups = "drop"
  ) %>%
  dplyr::arrange(disease_pretty, Percent, donor_id)

# Order donors by CD44+ fraction within disease

donor_fraction$donor_id <- factor(
  donor_fraction$donor_id,
  levels = unique(donor_fraction$donor_id)
)

donor_long <- donor_fraction %>%
  tidyr::pivot_longer(
    cols = c(Negative, Positive),
    names_to = "Status",
    values_to = "N_cells"
  ) %>%
  dplyr::mutate(
    CD44_status = factor(
      ifelse(Status == "Positive", "CD44+", "CD44-"),
      levels = c("CD44-", "CD44+")
    ),
    Fraction = 100 * N_cells / Total
  )

# Stacked bar plot

p_donor_fraction <- ggplot(
  donor_long,
  aes(donor_id, Fraction, fill = CD44_status)
) +
  geom_col(color = "black", width = 0.75) +
  geom_text(
    data = donor_fraction,
    aes(
      x = donor_id,
      y = pmin(Percent + 3, 97),
      label = sprintf("%.1f%%", Percent)
    ),
    inherit.aes = FALSE,
    size = 3.5
  ) +
  facet_grid(
    ~ disease_pretty,
    scales = "free_x",
    space = "free_x",
    labeller = as_labeller(c(
      "Normal" = "Normal",
      "PSC" = "Primary sclerosing cholangitis"
    ))
  ) +
  scale_fill_manual(values = cd44_colors) +
  scale_y_continuous(
    breaks = seq(0, 100, 25),
    limits = c(0, 105),
    expand = c(0, 0)
  ) +
  labs(
    title = "Per-donor CD44+ cholangiocyte fraction",
    subtitle = "Intrahepatic cholangiocytes",
    x = "Donor",
    y = "Cholangiocytes (%)"
  ) +
  theme_pub +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(
      fill = "white", color = "black"
    ),
    strip.text = element_text(face = "bold")
  )

save_plot(
  p_donor_fraction,
  "CD44_fraction_per_donor",
  12, 6
)

save_table(donor_fraction, "CD44_fraction_per_donor")

print(donor_fraction, n = Inf, width = Inf)

cat("\nSection 9 completed successfully.\n")