library(SingleCellExperiment)

test_that("align_colData_columns aligns columns and fills NAs", {
  # Create two SCEs with different colData columns
  sce1 <- SingleCellExperiment(list(counts = matrix(1:4, nrow = 2)))
  colData(sce1)$A <- c("a1", "a2")
  colData(sce1)$B <- c("b1", "b2")
  
  sce2 <- SingleCellExperiment(list(counts = matrix(5:8, nrow = 2)))
  colData(sce2)$B <- c("b3", "b4")
  colData(sce2)$C <- c("c1", "c2")
  
  sce_list <- list(sce1, sce2)
  aligned <- align_colData_columns(sce_list)
  
  # All SCEs should have columns A, B, C in the same order
  expect_equal(colnames(colData(aligned[[1]])), c("A", "B", "C"))
  expect_equal(colnames(colData(aligned[[2]])), c("A", "B", "C"))
  
  # Missing columns should be NA
  expect_true(all(is.na(colData(aligned[[1]])$C)))
  expect_true(all(is.na(colData(aligned[[2]])$A)))
  
  # Existing data should be preserved
  expect_equal(colData(aligned[[1]])$A, c("a1", "a2"))
  expect_equal(colData(aligned[[2]])$C, c("c1", "c2"))
})

