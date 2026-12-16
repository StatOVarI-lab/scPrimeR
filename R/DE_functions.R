#' Run pathway-level mixed model to identify differentially activated pathways
#' @param sce SCE subset with all required columns in colData
#' @param groups_tested Character vector of group IDs to test (e.g., pegs)
#' @param control_groups Character vector of control group IDs (e.g., control pegs)
#' @param pathway_cols Character vector of pathway column names
#' @param group_col Name of the group column in colData, default = "peg"
#' @param random_col Name of the random effect column in colData, default = "puro"
#' @param type_label String label for result type
#' @param intermediate_results_folder Currently unused; kept for compatibility.
#' @return A data frame with one row per pathway/group combination, including:
#'   \describe{
#'     \item{gene}{Pathway name}
#'     \item{logFC_*}{Estimated effect size for each model coefficient (e.g., logFC_editedTRUE)}
#'     \item{se_*}{Standard error for each model coefficient}
#'     \item{p_*}{P-value for each model coefficient (from lmerTest)}
#'     \item{<group_col>}{The group ID tested (e.g., peg)}
#'     \item{type}{The type label provided}
#'     \item{is_singular}{Logical, TRUE if the model fit was singular (unreliable), FALSE otherwise}
#'   }
#' @import lmerTest
#' @importFrom lme4 isSingular
#' @export
run_pathway_lmer <- function(
  sce,
  groups_tested,
  control_groups,
  pathway_cols,
  group_col = "peg",
  random_col = "puro",
  type_label = "",
  intermediate_results_folder = "."
) {
  markers_pathway_list <- lapply(seq_along(groups_tested), function(j) {
    group_j <- groups_tested[j]
   # cat("Processing group:", group_j, "\n")
    
    idx <- sce[[group_col]] %in% control_groups | sce[[group_col]] == group_j
   # cat("Cells selected:", sum(idx), "\n")
    
    sce_temp <- sce[, idx]
    
    edited_vec <- as.factor(sce_temp[[group_col]] == group_j)
    random_vec <- as.factor(sce_temp[[random_col]])
    #cat("edited length:", length(edited_vec), "\n")
    #cat("random_effect length:", length(random_vec), "\n")
    
    cd <- data.frame(
      edited = edited_vec,
      random_effect = random_vec,
      stringsAsFactors = FALSE
    )
    #cat("cd nrow:", nrow(cd), "\n")
    
    pathway_results <- vector("list", length(pathway_cols))
    for (i in seq_along(pathway_cols)) {
      pw <- pathway_cols[i]
     # cat("Pathway:", pw, "\n")
      
      score_vec <- sce_temp[[pw]]
      #cat("Score length:", length(score_vec), "\n")
      
      cd$score <- as.numeric(score_vec)
      
      fit <- lmerTest::lmer(score ~ edited + (1 | random_effect), data = cd)
      
      coefs <- summary(fit)$coefficients
      res <- data.frame(gene = pw, stringsAsFactors = FALSE)
      for (coef_name in rownames(coefs)) {
        clean_name <- gsub("[:\\(\\)]", "", coef_name)
        res[[paste0("logFC_", clean_name)]] <- coefs[coef_name, "Estimate"]
        res[[paste0("se_",    clean_name)]] <- coefs[coef_name, "Std. Error"]
        res[[paste0("p_",     clean_name)]] <- coefs[coef_name, "Pr(>|t|)"]
      }
      res[[group_col]] <- group_j
      res$type <- type_label
      res$is_singular <- lme4::isSingular(fit)
      pathway_results[[i]] <- res
    }
    do.call(rbind, pathway_results)
  })
  markers_pathway <- do.call(rbind, markers_pathway_list)
  markers_pathway
}
#' Run per-gene nebula DE across genes for a single pegRNA
#'
#' @param peg_j The pegRNA to test
#' @param sce SCE object
#' @param control_pegs Character vector of control pegRNAs
#' @param id Sample name (for output file naming)
#' @param intermediate_results_folder Folder in which the DE results are saved as .rds files
#' @param cell_id_col Name of the cell-level ID column in colData (default: "puro")
#' @import nebula
#' @importFrom stats model.matrix
#' @return The DE result for this peg (also saved to disk)
#' @export
run_gene_DE_nebula_for_peg <- function(
  peg_j, sce, control_pegs, id, intermediate_results_folder, cell_id_col = "puro"
) {
  idx <- sce$peg %in% control_pegs | sce$peg == peg_j
  sce_temp <- sce[, idx]
  cd <- as.data.frame(colData(sce_temp))
  cd$edited <- as.factor(cd$peg == peg_j)
  sce_temp$edited <- as.factor(cd$peg == peg_j)

  sce_data <- scToNeb(
    obj = sce_temp,
    assay = "counts",
    id = cell_id_col,
    pred = "edited",
    offset = "sizeFactor"
  )
  df <- model.matrix(~ edited, data = sce_data$pred)
  
  data_g <- group_cell(
    count = sce_data$count,
    id = sce_data$id,
    pred = df,
    offset = sce_data$offset
  )
  # group_cell() returns NULL if the cells are already grouped by id;
  # in that case the ungrouped data can be passed to nebula() directly.
  if (is.null(data_g)) {
    data_g <- list(count = sce_data$count, id = sce_data$id,
                   pred = df, offset = sce_data$offset)
  }
  
  res <- tryCatch(
    nebula(
      data_g$count, data_g$id, pred = data_g$pred,
      offset = data_g$offset, verbose = FALSE
    ),
    error = function(e) { message("nebula error for ", peg_j, ": ", e$message); NULL }
  )
  
  if (!is.null(res)) {
    temp <- res$summary
    temp <- temp[res$convergence == 1,]#removing genes for which the algorithm did not converge
    temp$peg  <- peg_j
    temp$type <- "gene"
    # Save result for this pegRNA
    saveRDS(
      temp,
      file.path(
        intermediate_results_folder,
        paste0("DE_result_", id, "_", peg_j, "_gene_uncorrected_temp.rds")
      )
    )
      saveRDS(
      res,
      file.path(
        intermediate_results_folder,
        paste0("DE_result_nebula_object_", id, "_", peg_j, "_gene_uncorrected_temp.rds")
      )
    )
    return(temp)
  } else {
    return(NULL)
  }
}


