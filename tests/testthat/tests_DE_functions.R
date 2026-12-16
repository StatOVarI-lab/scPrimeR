library(SingleCellExperiment)

make_test_sce <- function(sorted) {
  set.seed(1)
  n_cells <- 240
  lineage <- rep(paste0("L", 1:12), each = 20)
  if (!sorted) lineage <- sample(lineage)
  peg <- ifelse(lineage %in% paste0("L", 1:6), "NTC", "pegA")
  counts <- matrix(rnbinom(40 * n_cells, mu = 5, size = 5), 40, n_cells,
                   dimnames = list(paste0("g", 1:40), paste0("c", 1:n_cells)))
  sce <- SingleCellExperiment(list(counts = counts))
  sce$peg <- peg
  sce$puro <- lineage
  sizeFactors(sce) <- colSums(counts) / mean(colSums(counts))
  sce
}

test_that("run_gene_DE_nebula_for_peg works when cells are not grouped by lineage", {
  res <- suppressMessages(run_gene_DE_nebula_for_peg(
    "pegA", make_test_sce(sorted = FALSE), "NTC", "test", tempdir()))
  expect_s3_class(res, "data.frame")
  expect_true(all(c("logFC_editedTRUE", "p_editedTRUE", "gene") %in% colnames(res)))
})

test_that("run_gene_DE_nebula_for_peg works when cells are already grouped by lineage", {
  res <- suppressMessages(run_gene_DE_nebula_for_peg(
    "pegA", make_test_sce(sorted = TRUE), "NTC", "test", tempdir()))
  expect_s3_class(res, "data.frame")
  expect_true(all(c("logFC_editedTRUE", "p_editedTRUE", "gene") %in% colnames(res)))
})
