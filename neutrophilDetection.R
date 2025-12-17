# =========================
# UCell-only NEUTROPHILS pipeline
# - Preprocessing borrowed from Part 1 (QC + signed UCell + booster)
# - Output structure borrowed from Part 2 (lists + integrate_from_list)
# =========================

set.seed(123)

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(SingleCellExperiment)
  library(harmony)
  library(UCell)
  # Optional refs (not used for filtering, just to annotate if available)
  suppressWarnings({
    library(SingleR)
    library(celldex)
  })
})
ref_hpca <- HumanPrimaryCellAtlasData()
ref_mono <- MonacoImmuneData()
ref_blue <- BlueprintEncodeData()
ref_nov  <- NovershternHematopoieticData()

# -------- Paths & sample detection (same style as before) --------
path_data    <- "/data/BreastCTC (copy)/counts"
all_dirs     <- list.dirs(path_data, full.names = TRUE, recursive = TRUE)
feature_dirs <- all_dirs[grep("filtered_feature_bc_matrix", all_dirs)]

ctrl_dirs <- feature_dirs[grep("CTRL", feature_dirs)]
tnbc_dirs <- feature_dirs[grep("TNBC", feature_dirs)]

auto_name <- function(p) basename(dirname(p))
if (is.null(names(ctrl_dirs)) || length(names(ctrl_dirs)) != length(ctrl_dirs)) {
  names(ctrl_dirs) <- vapply(ctrl_dirs, auto_name, "")
}
if (is.null(names(tnbc_dirs)) || length(names(tnbc_dirs)) != length(tnbc_dirs)) {
  names(tnbc_dirs) <- vapply(tnbc_dirs, auto_name, "")
}

# -------------------------
# Signed UCell signatures (includes Neutrophils + Neutrophils_booster)
# -------------------------
signatures <- list(
  "B cells" = c(
    "MS4A1+", "CD19+", "CD79A+", "CD79B+", "IGHD+", "CD27+",
    "CD3D-", "NKG7-", "GNLY-", "GZMB-"
  ),
  "CD8 T cells" = c(
    "CD3D+", "CD3E+", "TRAC+", "CD8A+", "CD8B+",
    "GZMB+", "PRF1+", "GNLY+", "CCL5+", "GZMK+",
    "CD4-", "FOXP3-", "S100A9-", "KLRD1-"
  ),
  "NK cells" = c(
    "NCAM1+", "KLRF1+", "NCR1+", "NKG7+", "GNLY+", "GZMB+", "PRF1+",
    "KLRD1+", "CD3D-", "CD8A-"
  ),
  "Monocytes_macrophages" = c(
    "CD14+", "ITGAM+", "ITGB2+", "FCGR3A+", "LYZ+", "FCN1+", "S100A8+", "S100A9+",
    "MMP9+", "CYBB+", "CD68+", "MS4A7+", "CST3+", "RETN+",
    "FCGR3B-", "CEACAM8-", "CD3D-"
  ),
  "CD4 T cells" = c(
    "CD3D+", "CD3E+", "TRAC+", "CD4+", "IL7R+", "CCR7+", "TCF7+", "LEF1+", "LTB+", "S100A4+", "CD40LG+",
    "CD8A-", "GZMB-", "NKG7-", "FOXP3-", "S100A9-"
  ),
  "Regulatory T cells" = c(
    "FOXP3+", "IL2RA+", "IKZF2+", "CTLA4+", "TIGIT+", "TNFRSF18+", "ENTPD1+",
    "IL7R-", "CCR7-", "GZMB-", "MS4A1-", "KLRD1-"
  ),
  "Dendritic cells" = c(
    "HLA-DRA+", "FCER1A+", "CD1C+", "AXL+", "CD83+", "CLEC10A+", "CST3+",
    "LILRA4+", "TCF4+",  # (pDC allowance)
    "CD14-", "CD68-", "S100A9-", "MS4A1-"
  ),
  # Neutrophils (core)
  "Neutrophils" = c(
    "FUT4+", "CEACAM8+", "ITGAM+", "ITGB2+", "FCGR3B+", "CXCR1+", "CXCR2+", "CSF3R+",
    "MPO+", "ELANE+", "PRTN3+", "CTSG+", "AZU1+", "DEFA4+", "LCN2+", "LTF+", "S100A12+", "ARG1+", "NAMPT+",
    "CD14-", "HLA-DRA-", "CST3-", "MS4A7-", "CD3D-"
  ),
  # Neutrophil booster (merged via pmax)
  "Neutrophils_booster" = c(
    "CD177+", "MME+", "SELL+",
    "MMP8+", "MMP25+", "CAMP+", "BPI+", "OLFM4+", "PADI4+",
    "ADGRG3+", "CD24+",
    "CD14-", "HLA-DRA-", "CST3-", "MS4A7-", "CD3D-"
  ),
  "Platelets" = c(
    "ITGA2B+", "ITGB3+", "GP1BA+", "GP9+", "PF4+", "PPBP+", "SELP+",
    "PTPRC-", "CD14-"
  ),
  "Fibroblasts" = c(
    "COL1A1+", "COL3A1+", "DCN+", "FAP+", "PDGFRB+", "LUM+", "THY1+",
    "PTPRC-"
  )
)

# -------------------------
# Helpers: signed UCell scoring with booster (from Part 1)
# -------------------------
.split_signed <- function(v) {
  pos <- gsub("[+-]$", "", v[grepl("\\+$", v)])
  neg <- gsub("[+-]$", "", v[grepl("-$",  v)])
  list(pos = unique(pos), neg = unique(neg))
}

.score_signed <- function(obj, name, signed_genes, penalty = 0.5) {
  parts <- .split_signed(signed_genes)
  DefaultAssay(obj) <- "RNA"
  if (!"data" %in% slotNames(obj@assays$RNA) || nrow(obj@assays$RNA@data) == 0) {
    obj <- NormalizeData(obj, verbose = FALSE)
  }
  if (length(parts$pos) > 0) {
    obj <- UCell::AddModuleScore_UCell(obj, features = setNames(list(parts$pos), paste0(name, "_pos")))
    pos <- obj@meta.data[[paste0(name, "_pos_UCell")]]
  } else pos <- rep(0, ncol(obj))
  if (length(parts$neg) > 0) {
    obj <- UCell::AddModuleScore_UCell(obj, features = setNames(list(parts$neg), paste0(name, "_neg")))
    neg <- obj@meta.data[[paste0(name, "_neg_UCell")]]
  } else neg <- rep(0, ncol(obj))
  obj@meta.data[[paste0(name, "_UCell")]] <- as.numeric(pos - 0.5 * neg)
  obj
}

ucell_top_labels_with_boost <- function(obj, signatures, penalty = 0.5,
                                        neutro_core = "Neutrophils",
                                        neutro_boost = "Neutrophils_booster") {
  stopifnot(neutro_core %in% names(signatures))
  DefaultAssay(obj) <- "RNA"
  if (!"data" %in% slotNames(obj@assays$RNA) || nrow(obj@assays$RNA@data) == 0) {
    obj <- NormalizeData(obj, verbose = FALSE)
  }
  # score all signatures
  for (nm in names(signatures)) {
    obj <- .score_signed(obj, nm, signatures[[nm]], penalty = penalty)
  }
  # pmax core + booster
  comb_col <- paste0(neutro_core, "_combined_UCell")
  if (neutro_boost %in% names(signatures)) {
    obj@meta.data[[comb_col]] <- pmax(obj@meta.data[[paste0(neutro_core, "_UCell")]],
                                      obj@meta.data[[paste0(neutro_boost, "_UCell")]])
  } else {
    obj@meta.data[[comb_col]] <- obj@meta.data[[paste0(neutro_core, "_UCell")]]
  }
  # choose top label among all (replace core with combined score)
  keep_sigs <- setdiff(names(signatures), neutro_boost)
  score_mat <- sapply(keep_sigs, function(nm) {
    if (nm == neutro_core) obj@meta.data[[comb_col]] else obj@meta.data[[paste0(nm, "_UCell")]]
  })
  rownames(score_mat) <- colnames(obj)
  top_idx <- max.col(score_mat, ties.method = "first")
  top_lab <- keep_sigs[top_idx]
  top_val <- score_mat[cbind(seq_len(nrow(score_mat)), top_idx)]
  second_best <- apply(score_mat, 1, function(x) sort(x, decreasing = TRUE)[2])
  obj$UCell_top    <- top_lab
  obj$UCell_margin <- as.numeric(top_val - second_best)
  # expose combined as canonical Neutrophils_UCell
  obj@meta.data[[paste0(neutro_core, "_UCell")]] <- obj@meta.data[[comb_col]]
  obj
}

# -------------------------
# Neutrophil-friendly QC (from Part 1)
# -------------------------
read_and_qc <- function(path,
                        project = basename(path),
                        min_features = 100,
                        max_features = 6000,
                        max_counts   = 50000,
                        max_mito     = 20) {
  m <- NULL
  if (dir.exists(path)) {
    if (file.exists(file.path(path, "matrix.mtx.gz")) ||
        file.exists(file.path(path, "matrix.mtx"))) {
      m <- Read10X(path)
    } else {
      h5s <- list.files(path, pattern = "\\.h5$", full.names = TRUE)
      if (length(h5s) > 0) m <- Read10X_h5(h5s[1])
    }
  } else if (file.exists(path) && grepl("\\.h5$", path)) {
    m <- Read10X_h5(path)
  }
  if (is.null(m)) {
    warning(sprintf("Could not read 10x at %s", path))
    return(NULL)
  }
  obj <- CreateSeuratObject(m, project = project, min.cells = 3, min.features = min_features)
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj <- subset(obj,
                subset = nFeature_RNA >= min_features &
                  nFeature_RNA <= max_features &
                  nCount_RNA   <= max_counts &
                  percent.mt   <= max_mito)
  if (ncol(obj) == 0) return(NULL)
  obj <- NormalizeData(obj, verbose = FALSE)
  obj
}

# -------------------------
# Optional reference annotations (not used for filtering)
# -------------------------
annotate_refs_if_available <- function(obj) {
  if (!requireNamespace("SingleR", quietly = TRUE) ||
      !requireNamespace("celldex", quietly = TRUE)) return(obj)
  sce <- as.SingleCellExperiment(obj)
  # use Seurat normalized data as logcounts if present
  try({
    assay(sce, "logcounts") <- as.matrix(GetAssayData(obj, slot = "data"))
  }, silent = TRUE)
  ref_list <- list(
    hpca = hpca_ref,
    mono = mono_ref,
    blue = blue_ref,
    nov  = nov_ref
  )
  get_label_vector <- function(ref) {
    cd <- as.data.frame(SummarizedExperiment::colData(ref))
    if ("label.fine" %in% names(cd)) return(cd[["label.fine"]])
    if ("label.main" %in% names(cd)) return(cd[["label.main"]])
    ch <- names(cd)[vapply(cd, is.character, logical(1))]
    if (length(ch)) return(cd[[ch[1]]])
    stop("No label column found.")
  }
  if (!is.null(ref_list$mono)) {
    ann <- SingleR(test = sce, ref = ref_list$mono, labels = ref_list$mono$label.main)
    obj$Monaco_label <- as.character(ann$labels)
  }
  if (!is.null(ref_list$hpca)) {
    ann <- SingleR(test = sce, ref = ref_list$hpca, labels = ref_list$hpca$label.main)
    obj$HPCA_label <- as.character(ann$labels)
  }
  if (!is.null(ref_list$blue)) {
    lab <- get_label_vector(ref_list$blue)
    ann <- SingleR(test = sce, ref = ref_list$blue, labels = lab, prune = TRUE)
    obj$Blueprint_label <- as.character(ann$labels)
  }
  if (!is.null(ref_list$nov)) {
    lab <- get_label_vector(ref_list$nov)
    ann <- SingleR(test = sce, ref = ref_list$nov, labels = lab, prune = TRUE)
    obj$Novershtern_label <- as.character(ann$labels)
  }
  obj
}

# -------------------------
# UCell-based neutrophil subset (format like Part 2)
# -------------------------
subset_neutro_ucell <- function(obj, signatures, margin_min = 0.01, add_meta = TRUE) {
  obj <- ucell_top_labels_with_boost(obj, signatures, penalty = 0.5,
                                     neutro_core = "Neutrophils",
                                     neutro_boost = "Neutrophils_booster")
  keep <- obj$UCell_top == "Neutrophils" & obj$UCell_margin >= margin_min
  if (!any(keep)) return(NULL)
  if (add_meta) {
    obj$NeutroBy <- ifelse(keep, "UCell", "None")
    obj$UCell_Neutrophils <- obj@meta.data[["Neutrophils_UCell"]]
  }
  obj[, keep, drop = FALSE]
}

add_sample_group_meta <- function(obj, sample_name, group_name) {
  obj$sample_id <- sample_name
  obj$group_id  <- group_name
  obj
}

# -------------------------
# Build lists (Ctrl + TNBC) with UCell-only neutrophils
# -------------------------
neutro_ucell_ctrl_list <- list()
neutro_ucell_tnbc_list <- list()

for (sn in names(ctrl_dirs)) {
  obj <- read_and_qc(ctrl_dirs[[sn]])
  if (is.null(obj)) next
  # optional (won't affect selection):
  obj <- tryCatch(annotate_refs_if_available(obj), error = function(e) obj)
  obj <- subset_neutro_ucell(obj, signatures, margin_min = 0.01)
  if (!is.null(obj) && ncol(obj) > 0) {
    neutro_ucell_ctrl_list[[sn]] <- add_sample_group_meta(obj, sn, "Ctrl")
  }
}

for (sn in names(tnbc_dirs)) {
  obj <- read_and_qc(tnbc_dirs[[sn]])
  if (is.null(obj)) next
  obj <- tryCatch(annotate_refs_if_available(obj), error = function(e) obj)
  obj <- subset_neutro_ucell(obj, signatures, margin_min = 0.01)
  if (!is.null(obj) && ncol(obj) > 0) {
    neutro_ucell_tnbc_list[[sn]] <- add_sample_group_meta(obj, sn, "TNBC")
  }
}

neutro_ucell_all <- c(neutro_ucell_ctrl_list, neutro_ucell_tnbc_list)
if (length(neutro_ucell_all) == 0) stop("No neutrophils by UCell (check signatures / margin).")

# =========================
# Integration block — same style as Part 2
# =========================

# robust counts fetch across Seurat v4/v5
get_counts_sparse <- function(o, assay = "RNA") {
  DefaultAssay(o) <- assay
  rn <- rownames(o); cn <- colnames(o)
  cand <- list(
    tryCatch({ sce <- as.SingleCellExperiment(o); counts(sce) }, error = function(e) NULL),
    tryCatch(GetAssayData(o, assay = assay, layer = "counts"), error = function(e) NULL),
    tryCatch(GetAssayData(o, assay = assay, slot  = "counts"),  error = function(e) NULL),
    if (inherits(o[[assay]], "Assay5")) tryCatch(SeuratObject::LayerData(o[[assay]], layer = "counts"), error = function(e) NULL) else NULL
  )
  to_sparse <- function(x) {
    if (is.null(x)) return(NULL)
    if (inherits(x, "SeuratLayer")) x <- tryCatch(slot(x, "data"), error = function(e) NULL)
    if (is.null(x)) return(NULL)
    if (inherits(x, "dgCMatrix")) {
      if (is.null(rownames(x))) rownames(x) <- rn
      if (is.null(colnames(x))) colnames(x) <- cn
      return(x)
    }
    if (is.matrix(x)) {
      m <- Matrix::Matrix(x, sparse = TRUE)
      if (is.null(rownames(m))) rownames(m) <- rn
      if (is.null(colnames(m))) colnames(m) <- cn
      return(m)
    }
    if (is.numeric(x)) {
      if (length(x) == length(rn) * length(cn)) {
        m <- Matrix::Matrix(matrix(x, nrow = length(rn), ncol = length(cn)), sparse = TRUE)
      } else if (length(x) == length(rn)) {
        m <- Matrix::Matrix(matrix(x, nrow = length(rn), ncol = 1), sparse = TRUE)
      } else if (length(x) == length(cn)) {
        m <- Matrix::Matrix(matrix(x, nrow = 1, ncol = length(cn)), sparse = TRUE)
      } else return(NULL)
      rownames(m) <- rn; colnames(m) <- cn
      return(m)
    }
    NULL
  }
  for (c in cand) {
    m <- to_sparse(c)
    if (!is.null(m) && all(dim(m) > 0)) return(m)
  }
  NULL
}

has_nonzero_counts <- function(o) {
  cnt <- get_counts_sparse(o, "RNA")
  if (is.null(cnt)) return(FALSE)
  if (any(dim(cnt) == 0)) return(FALSE)
  sum(cnt) > 0
}

rebuild_rna_norm <- function(o, scale_factor = 10000) {
  oo <- o
  DefaultAssay(oo) <- "RNA"
  cnt <- get_counts_sparse(oo, "RNA")
  if (is.null(cnt) || any(dim(cnt) == 0)) stop("Counts not found for a subset.")
  oo[["RNA"]] <- CreateAssayObject(counts = cnt)
  DefaultAssay(oo) <- "RNA"
  oo <- NormalizeData(oo, assay = "RNA",
                      normalization.method = "LogNormalize",
                      scale.factor = scale_factor, verbose = FALSE)
  oo
}

set_hvgs_safe <- function(o, nfeatures = 3000) {
  ok <- TRUE
  o2 <- tryCatch(
    FindVariableFeatures(o, selection.method = "vst", nfeatures = nfeatures, verbose = FALSE),
    error = function(e) { ok <<- FALSE; o }
  )
  if (!ok) {
    cnt <- GetAssayData(o2, assay = "RNA", slot = "counts")
    rs  <- Matrix::rowSums(cnt)
    nf  <- min(nfeatures, max(1L, sum(rs > 0)))
    VariableFeatures(o2) <- names(sort(rs, decreasing = TRUE))[seq_len(nf)]
  }
  o2
}

prefix_cells_once <- function(o, prefix) {
  new_names <- paste(prefix, colnames(o), sep = "_")
  RenameCells(o, new.names = new_names)
}

merge_prefixed <- function(obj_list) {
  objs <- Filter(function(x) !is.null(x) && ncol(x) > 0, obj_list)
  stopifnot(length(objs) > 0)
  out <- objs[[1]]
  if (length(objs) > 1) for (k in 2:length(objs)) out <- merge(out, objs[[k]])
  out
}

run_harmony_safe <- function(obj, group_var, dims_use = 1:30, npcs_use = max(dims_use)) {
  f <- tryCatch(getS3method("RunHarmony", "Seurat"), error = function(e) NULL)
  argn <- if (!is.null(f)) names(formals(f)) else character(0)
  if ("reduction" %in% argn) {
    RunHarmony(obj, group.by.vars = group_var, reduction = "pca",
               dims.use = dims_use, verbose = FALSE)
  } else {
    RunHarmony(obj, group.by.vars = group_var, reduction.use = "pca",
               dims.use = dims_use, assay.use = DefaultAssay(obj), verbose = FALSE)
  }
}

integrate_from_list <- function(obj_list, nfeatures = 3000, npcs = 30) {
  if (length(obj_list) == 0) return(NULL)
  keep_idx <- vapply(obj_list, has_nonzero_counts, logical(1))
  kept <- obj_list[keep_idx]
  dropped <- names(obj_list)[!keep_idx]
  cat(paste("Included samples:", paste(names(kept), collapse = ", "), "\n"))
  if (length(dropped) > 0) cat(paste("Skipped samples (no usable counts):", paste(dropped, collapse = ", "), "\n"))
  if (length(kept) == 0) return(NULL)
  
  prepped <- mapply(function(o, nm) {
    x <- rebuild_rna_norm(o)
    if (!"sample_id" %in% colnames(x@meta.data)) x$sample_id <- nm
    prefix_cells_once(x, nm)
  }, kept, names(kept), SIMPLIFY = FALSE)
  
  merged <- merge_prefixed(prepped)
  
  DefaultAssay(merged) <- "RNA"
  merged <- set_hvgs_safe(merged, nfeatures = nfeatures)
  
  n_cells <- ncol(merged)
  if (n_cells < 3) {
    merged <- ScaleData(merged, features = VariableFeatures(merged), verbose = FALSE)
    return(merged)
  }
  
  merged <- ScaleData(merged, features = VariableFeatures(merged), verbose = FALSE)
  npcs_use <- min(npcs, max(2L, n_cells - 1L))
  merged <- RunPCA(merged, features = VariableFeatures(merged), npcs = npcs_use, verbose = FALSE)
  
  # Harmony only if >1 sample present
  if (length(unique(merged$sample_id)) > 1) {
    merged <- run_harmony_safe(merged, group_var = "sample_id", dims_use = 1:npcs_use, npcs_use = npcs_use)
    red <- if ("harmony" %in% Reductions(merged)) "harmony" else "pca"
  } else {
    red <- "pca"
  }
  
  if (n_cells >= 10) {
    merged <- RunUMAP(merged, reduction = red, dims = 1:npcs_use, verbose = FALSE)
    merged <- FindNeighbors(merged, reduction = red, dims = 1:npcs_use, verbose = FALSE)
    merged <- FindClusters(merged, resolution = 0.2, verbose = FALSE)
  }
  merged
}

# -------------------------
# Integrate UCell-only neutrophils (final objects in Part-2 style)
# -------------------------
neut_ucell_integrated <- integrate_from_list(neutro_ucell_all)

cat(paste("UCell-only integrated neutrophils:",
          if (is.null(neut_ucell_integrated)) 0 else ncol(neut_ucell_integrated), "\n"))

