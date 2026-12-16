#' This function aligns the colData columns of a list of SingleCellExperiment objects,
#' filling missing columns with NA and ordering columns in the same way for all the SCEs.                                   
#' @param sce_list List of SingleCellExperiment objects
#' @return List of SingleCellExperiment objects with aligend colData
#' @import SingleCellExperiment
#' @importFrom SummarizedExperiment cbind colData colData<-
#' @export
align_colData_columns <- function(sce_list) {
  all_colnames <- Reduce(union, lapply(sce_list, function(sce) colnames(colData(sce))))
  lapply(sce_list, function(sce) {
    missing <- setdiff(all_colnames, colnames(colData(sce)))
    for (m in missing) colData(sce)[[m]] <- NA
    colData(sce) <- colData(sce)[, all_colnames, drop = FALSE]
    sce
  })
}
                                       

#' This function aligns the colData columns of a list of SingleCellExperiment objects,
#' filling missing columns with NA and ordering columns in the same way for all the SCEs.
#' It then merges the SCEs into a joint SCE, but without batch correction.                                       
#'
#' @param sce_list List of SingleCellExperiment objects
#' @return A merged SingleCellExperiment object with harmonised colData
#' @export
harmonise_and_combine_SCEs <- function(sce_list) {
  sce_list_aligned <- align_colData_columns(sce_list)
  sce_merged <- do.call(SummarizedExperiment::cbind, sce_list_aligned)
  sce_merged
}