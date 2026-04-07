test_that("consensus_barcode_assignment returns most frequent assignment", {
  # Simulate barcode_calling results for 2 parameter sets
  res1 <- list(barcode_assignment = tibble::tibble(cell = c("A", "B", "C"), barcode = c("g1", "g2", "g3")))
  res2 <- list(barcode_assignment = tibble::tibble(cell = c("A", "B", "C"), barcode = c("g1", "g2", "g2")))
  res3 <- list(barcode_assignment = tibble::tibble(cell = c("A", "B", "C"), barcode = c("g1", NA, "g3")))
  # Most frequent for A: g1, for B: g2, for C: g3
  calling_results <- list(res1, res2, res3)
  consensus <- consensus_barcode_assignment(calling_results)
  expect_equal(consensus$barcode[consensus$cell == "A"], "g1")
  expect_equal(consensus$barcode[consensus$cell == "B"], "g2")
  expect_equal(consensus$barcode[consensus$cell == "C"], "g3")
})

test_that("consensus_barcode_assignment returns NA if NA dominates", {
  res1 <- list(barcode_assignment = tibble::tibble(cell = c("A", "B"), barcode = c(NA, "g1")))
  res2 <- list(barcode_assignment = tibble::tibble(cell = c("A", "B"), barcode = c(NA, "g1")))
  res3 <- list(barcode_assignment = tibble::tibble(cell = c("A", "B"), barcode = c(NA, NA)))
  calling_results <- list(res1, res2, res3)
  consensus <- consensus_barcode_assignment(calling_results)
  expect_true(is.na(consensus$barcode[consensus$cell == "A"]))
  expect_equal(consensus$barcode[consensus$cell == "B"], "g1")
})

test_that("consensus_barcode_assignment returns NA for tie", {
  res1 <- list(barcode_assignment = tibble::tibble(cell = c("A", "B"), barcode = c("g1", "g2")))
  res2 <- list(barcode_assignment = tibble::tibble(cell = c("A", "B"), barcode = c("g2", "g2")))
  res3 <- list(barcode_assignment = tibble::tibble(cell = c("A", "B"), barcode = c(NA, "g2")))
  # For cell A: g1 and g2 both appear twice (tie)
  calling_results <- list(res1, res2, res3)
  consensus <- consensus_barcode_assignment(calling_results)
  expect_true(is.na(consensus$barcode[consensus$cell == "A"]))
  expect_equal(consensus$barcode[consensus$cell == "B"], "g2")
})