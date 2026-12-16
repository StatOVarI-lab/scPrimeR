#' Score cell-cycle phase
#'
#' Wrapper around \code{Seurat::CellCycleScoring()} for a
#' SingleCellExperiment. Counts are log-normalised and the cell-cycle genes
#' scaled in a temporary Seurat object; the scores are then added to the SCE.
#'
#' @param sce SingleCellExperiment with a \code{counts} assay and gene
#'   symbols as row names
#' @param s_genes S-phase genes; default \code{Seurat::cc.genes.updated.2019$s.genes}
#' @param g2m_genes G2/M-phase genes; default \code{Seurat::cc.genes.updated.2019$g2m.genes}
#' @return The input SCE with colData columns \code{S.Score},
#'   \code{G2M.Score} and \code{phase}
#' @importFrom methods as
#' @import Seurat
#' @import SingleCellExperiment
#' @import scater
#' @importFrom SummarizedExperiment colData
#' @import Matrix
#' @importFrom gridExtra marrangeGrob
#' @importFrom grid grid.newpage grid.draw
#' @importFrom ggplot2 scale_color_manual ggtitle ggsave scale_y_log10
#' @importFrom scran modelGeneVar
#' @export
cell_cycle_scoring <- function(sce, s_genes = NULL, g2m_genes = NULL) {
  # Use Seurat's built-in gene lists if not provided
  if (is.null(s_genes)) s_genes <- Seurat::cc.genes.updated.2019$s.genes
  if (is.null(g2m_genes)) g2m_genes <- Seurat::cc.genes.updated.2019$g2m.genes

  # Reformat counts as sparse matrix if needed
  counts_mat <- counts(sce)
  if (!inherits(counts_mat, "dgCMatrix")) {
    counts_mat <- as(counts_mat, "dgCMatrix")
  }

  # Create minimal Seurat object (skip variable features, scale only needed genes)
  SeuratObj <- Seurat::CreateSeuratObject(counts_mat)
  SeuratObj <- Seurat::NormalizeData(SeuratObj, verbose = FALSE)
  # Only scale genes needed for cell cycle
  genes_to_scale <- unique(c(s_genes, g2m_genes))
  genes_to_scale <- genes_to_scale[genes_to_scale %in% rownames(SeuratObj)]
  SeuratObj <- Seurat::ScaleData(SeuratObj, features = genes_to_scale, verbose = FALSE)
  SeuratObj <- Seurat::CellCycleScoring(
    SeuratObj,
    s.features = s_genes,
    g2m.features = g2m_genes,
    set.ident = FALSE
  )
  # Transfer scores and phase back to SCE
  sce$S.Score <- SeuratObj$S.Score
  sce$G2M.Score <- SeuratObj$G2M.Score
  sce$phase <- SeuratObj$Phase

  # Clean up
  rm(SeuratObj, counts_mat)
  gc()
  return(sce)
}

#' Outlier-based QC of mRNA counts
#'
#' Flags cells that are low outliers for total UMI count or number of
#' detected genes, or high outliers for mitochondrial percentage, using
#' \code{scater::quickPerCellQC()}, and removes them.
#'
#' @param mRNA_counts Gene-by-cell count matrix with cell barcodes as column
#'   names
#' @param file_name Prefix for the QC plot file
#'   (\code{<file_name>_QC_plot.pdf}); no plot is saved if \code{NULL}
#' @param species \code{"human"} (mitochondrial genes start with
#'   \code{MT-}) or \code{"mouse"} (\code{mt-})
#' @param id_type \code{"symbol"} or \code{"ensembl"}: type of the row names
#' @param gene_symbols Optional gene symbols aligned with the rows, used to
#'   find mitochondrial genes when row names are not symbols
#' @param mito_genes Optional explicit list of mitochondrial genes
#' @param save_plot Save the QC plot to \code{file_name}
#' @param show_plot Draw the QC plot in interactive sessions
#' @return A list with \code{discard} (logical, one per cell), \code{flags}
#'   (outlier flags per cell), \code{cutoffs} (thresholds used) and
#'   \code{sce} (SingleCellExperiment of the retained cells, with QC metrics
#'   in its colData)
#' @export
QC_mRNA_outlier <- function(
  mRNA_counts,
  file_name = NULL,
  species = c("human", "mouse"),
  id_type = c("symbol", "ensembl"),
  gene_symbols = NULL,    # optional: vector of symbols aligned with rows
  mito_genes = NULL,      # optional: explicit mitochondrial genes (symbols or rownames)
  save_plot = TRUE,
  show_plot = TRUE
) {
  species <- match.arg(species)
  id_type <- match.arg(id_type)

  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = mRNA_counts),
    colData = data.frame(cell_id = colnames(mRNA_counts))
  )
  rn <- rownames(sce)

  cb_cols <- c("keep" = "#0072B2", "discard" = "#D55E00")

  mito_idx <- integer(0)
  if (!is.null(mito_genes)) {
    hits <- which(rn %in% mito_genes)
    if (!length(hits) && !is.null(gene_symbols)) {
      hits <- which(gene_symbols %in% mito_genes)
    }
    mito_idx <- hits
  } else {
    use_symbols <- FALSE
    if (!is.null(gene_symbols)) {
      use_symbols <- TRUE
    } else if (id_type == "symbol") {
      use_symbols <- TRUE
    }
    pat <- if (species == "human") "^MT-" else "^mt-"
    if (use_symbols) {
      src <- if (!is.null(gene_symbols)) gene_symbols else rn
      mito_idx <- which(!is.na(src) & grepl(pat, src, ignore.case = TRUE))
    } else {
      warning("No gene_symbols/mito_genes provided; mitochondrial% will not be computed.")
    }
  }

  # QC metrics
  subsets_list <- if (length(mito_idx)) list(Mito = mito_idx) else list()
  df <- scater::perCellQCMetrics(sce, subsets = subsets_list)

  # Outlier flags via quickPerCellQC
  if ("subsets_Mito_percent" %in% colnames(df)) {
    qc <- scater::quickPerCellQC(df, percent_subsets = "subsets_Mito_percent")
  } else {
    qc <- scater::quickPerCellQC(df)
  }

  discard_vec <- as.logical(qc$discard)
  sce$discard <- discard_vec
  sce$qc_status <- factor(ifelse(discard_vec, "discard", "keep"),
                          levels = c("keep", "discard"))

  # Append QC metrics to colData
  colData(sce) <- cbind(colData(sce), df)

  # Plots 
  p_list <- list(
    scater::plotColData(sce, "sum", colour_by = "qc_status") +
      scale_y_log10() + ggtitle("Total counts") +
      scale_color_manual(values = cb_cols),
    scater::plotColData(sce, "detected", colour_by = "qc_status") +
      scale_y_log10() + ggtitle("Detected genes") +
      scale_color_manual(values = cb_cols)
  )
  if ("subsets_Mito_percent" %in% colnames(df)) {
    p_list[[length(p_list) + 1]] <-
      scater::plotColData(sce, "subsets_Mito_percent", colour_by = "qc_status") +
      ggtitle("Mitochondrial %") +
      scale_color_manual(values = cb_cols)
  }

  nrows <- length(p_list)
  p <- gridExtra::marrangeGrob(p_list, nrow = nrows, ncol = 1)

  if (show_plot && interactive()) {
    grid::grid.newpage(); grid::grid.draw(p)
  }
  if (save_plot && !is.null(file_name)) {
    ggsave(paste0(file_name, "_QC_plot.pdf"),
                    plot = p, width = 6, height = 3.2 * nrows)
  }

  # Cutoffs: keep thresholds from quickPerCellQC
  thresholds <- list()
  if ("low_lib_size" %in% colnames(qc)) {
    thr <- attr(qc$low_lib_size, "thresholds")
    if (!is.null(thr)) thresholds$lib_size <- thr
  }
  if ("low_n_features" %in% colnames(qc)) {
    thr <- attr(qc$low_n_features, "thresholds")
    if (!is.null(thr)) thresholds$n_features <- thr
  }
  mito_col <- "high_subsets_Mito_percent"
  if (mito_col %in% colnames(qc)) {
    thr <- attr(qc[[mito_col]], "thresholds")
    if (!is.null(thr)) thresholds$mito_percent <- thr
  }

  list(
    discard = discard_vec,
    flags = as.data.frame(qc),  # includes low_lib_size, low_n_features, high_subsets_Mito_percent, discard
    cutoffs = thresholds,
    sce = sce[,!discard_vec]
  )
}
                        

                        

getHVGs <- function(sce,min_mean = 0.001,FDR = 0.01)
{
  stats <- modelGeneVar(sce)
  stats <- stats[stats$mean > min_mean,]
  top_genes <- rownames(stats[stats$FDR < FDR,])
  return(top_genes)
}


