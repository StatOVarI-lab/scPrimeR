#' Create and save a volcano plot
#'
#' @param markers_temp Data frame containing the column DE_gene.
#' @param logFC_col Name of the logFC column (string).
#' @param FDR_col Name of the FDR column (string).
#' @param title Plot title (string).
#' @param file_path Path to save the PDF.
#' @import dplyr
#' @import ggplot2
#' @importFrom ggrepel geom_text_repel
#' @importFrom scales pseudo_log_trans
#' @import sn
#' @export
make_volcano <- function(markers_temp, logFC_col, FDR_col, title, file_path) {
  
    logfc <- markers_temp[[logFC_col]]
    fdr   <- markers_temp[[FDR_col]]

    sig <- rep("not significant", nrow(markers_temp))
    sig[fdr < 0.1 & logfc < 0] <- "down"
    sig[fdr < 0.1 & logfc > 0] <- "up"

    df_temp <- data.frame(
      logFC = logfc,
      FDR = fdr,
      gene_name = markers_temp$DE_gene,
      sig = sig
    )

    # Find max abs(logFC) among significant points
    max_sig_abs_logfc <- max(abs(df_temp$logFC[df_temp$sig != "not significant"]), na.rm = TRUE)

    # Remove non-significant points with abs(logFC) > max_sig_abs_logfc
    df_temp <- df_temp %>%
  filter(.data$sig != "not significant" | abs(.data$logFC) <= max_sig_abs_logfc)

  df_up   <- df_temp %>% filter(.data$sig == "up")   %>% arrange(.data$FDR) %>% slice_head(n = 20)
  df_down <- df_temp %>% filter(.data$sig == "down") %>% arrange(.data$FDR) %>% slice_head(n = 20)

  pp <- ggplot(df_temp, aes(.data$logFC, -log10(.data$FDR), colour = .data$sig)) +
    geom_point(size = 0.3) +
    ggrepel::geom_text_repel(
      data = bind_rows(df_up, df_down),
      aes(label = .data$gene_name),
      max.overlaps = 100,
      size = 0.8,
      segment.color = NA
    ) +
    scale_colour_manual(values = c("not significant" = "lightgray",
                                   "down" = "darkred", "up" = "blue")) +
    scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 1.05)) +
    scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 1.5),
                       breaks = c(-10, -5, -1, 0, 1, 5, 10)) +
    geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3) +
    ggtitle(title) +
    labs(y = expression('-Log'[10] * ' FDR'), x = "logFC") +
    theme_classic(base_size = 6) +
    theme(legend.position = "none",
          plot.title = element_text(size = rel(0.7), hjust = 0.5))
  file_path <- gsub("['\"]", "", file_path)
  ggsave(file_path, pp, width = 5, height = 4, units = "cm")
}

#' Heatmap of mean pathway scores per pegRNA
#'
#' Averages per-cell pathway scores (e.g. PROGENy) over the cells of each pegRNA
#' in one sample, then calculates z-scores and draws a heatmap.
#' The heatmap is both printed and saved as a PDF.
#'
#' @param sce SingleCellExperiment with columns \code{peg}, \code{sample}
#'   and the pathway score columns in colData
#' @param sample_id Sample to plot (value of \code{sce$sample})
#' @param all_pegs Character vector of pegs (heatmap columns)
#' @param all_pathways Character vector of pathway score column names
#'   (heatmap rows; a leading "PROGENy_" is removed from the labels)
#' @param anno_df Data frame of column annotations with pegs as row names
#' @param title Plot title
#' @param file_path Path of the PDF file to save
#' @return Called for its side effects (plot and PDF file).
#' @importFrom pheatmap pheatmap
#' @importFrom grDevices colorRampPalette pdf dev.off
#' @export
make_progeny_heatmap <- function(sce, sample_id, all_pegs, all_pathways, anno_df,
                                 title, file_path) {
  avg <- sapply(all_pegs, function(p) {
    cells <- which(colData(sce)$peg == p & colData(sce)$sample == sample_id)
    if (length(cells) > 0) {
      colMeans(as.data.frame(colData(sce)[cells, all_pathways]), na.rm = TRUE)
    } else {
      rep(NA, length(all_pathways))
    }
  })
  rownames(avg) <- gsub("^PROGENy_", "", all_pathways)

  avg_z <- t(apply(avg, 1, function(x) {
    s <- sd(x, na.rm = TRUE)
    if (is.na(s) || s == 0) return(rep(0, length(x)))
    (x - mean(x, na.rm = TRUE)) / s
  }))

  anno <- anno_df[colnames(avg_z), , drop = FALSE]

  hp <- pheatmap(
    avg_z,
    annotation_col = anno,
    show_rownames  = TRUE,
    show_colnames  = TRUE,
    treeheight_row = 10,
    cellheight     = 10,
    color = colorRampPalette(c("Darkblue", "white", "red"))(20),
    main  = title,
    silent = TRUE
  )
  print(hp)
  pdf(file_path, width = 14, height = 8)
  grid::grid.newpage()
  grid::grid.draw(hp$gtable)
  dev.off()
}
