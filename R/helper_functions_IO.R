#' @import Matrix
#' @importFrom readr read_tsv
#' @importFrom stringr str_detect
#' @export
read_in_filtered_matrix <- function(name_path, keep_mRNA = TRUE) {
  matrix_dir   <- file.path(name_path, "filtered_feature_bc_matrix")
  barcode_path <- file.path(matrix_dir, "barcodes.tsv.gz")
  features_path<- file.path(matrix_dir, "features.tsv.gz")
  matrix_path  <- file.path(matrix_dir, "matrix.mtx.gz")

  mat_filtered <- Matrix::readMM(file = matrix_path)
  feature_names <- readr::read_tsv(features_path, col_names = FALSE, show_col_types = FALSE)
  barcode_names <- readr::read_tsv(barcode_path, col_names = FALSE, show_col_types = FALSE)
  colnames(mat_filtered) <- barcode_names$X1

  ens <- feature_names$X1
  sym <- feature_names$X2
  ens_mask <- str_detect(ens, "ENS")
  keep <- if (keep_mRNA) ens_mask else !ens_mask
  if (!all(keep)) {
    mat_filtered <- mat_filtered[keep, , drop = FALSE]
    ens <- ens[keep]
    sym <- sym[keep]
  }
  if (keep_mRNA) {
    missing_sym <- is.na(sym) | sym == ""
    dup_sym_any <- duplicated(sym) | duplicated(sym, fromLast = TRUE)
    final_names <- sym
    final_names[missing_sym | dup_sym_any] <- ens[missing_sym | dup_sym_any]
    rownames(mat_filtered) <- final_names
  } else {
    rownames(mat_filtered) <- ens
  }
  mat_filtered
}