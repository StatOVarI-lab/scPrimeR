#' @import sn
test_that(".assign_barcodes assigns barcodes above upper threshold", {
  set.seed(123)
  mat <- matrix(
    c(0, 10, 6, 2, 6, 8, 1, 6, 7),
    nrow = 3,
    dimnames = list(c("g1", "g2", "g3"), c("A", "B", "C"))
  )
  res <- .assign_barcodes(mat, thresh_lower = 2, thresh_upper = 5)
  expect_named(res, c("A", "B", "C"))
  expect_true(all(str_detect(res, "g2|g3") | is.na(res)))
})

test_that(".assign_barcodes returns NA for cells with no barcodes above threshold", {
  mat <- matrix(
    c(1, 1, 1, 1, 1, 1, 1, 1, 1),
    nrow = 3,
    dimnames = list(c("g1", "g2", "g3"), c("A", "B", "C"))
  )
  res <- .assign_barcodes(mat, thresh_lower = 2, thresh_upper = 5)
  expect_true(all(is.na(res)))
})




test_that(".assign_barcodes assigns barcodes above threshold", {
  set.seed(123)
  mat <- matrix(
    c(0, 10, 5, 2, 3, 4, 1, 6, 7),
    nrow = 3,
    dimnames = list(c("g1", "g2", "g3"), c("A", "B", "C"))
  )
  res <- .assign_barcodes(mat, thresh_lower = 2, thresh_upper = 5)
  expect_named(res, c("A", "B", "C"))
  expect_true(all(str_detect(res, "g2|g3") | is.na(res)))
})


test_that(".assign_barcodes returns NA for cells not meeting criteria", {
  mat <- matrix(
    c(1, 1, 1, 1, 1, 1, 1, 1, 1),
    nrow = 3,
    dimnames = list(c("g1", "g2", "g3"), c("A", "B", "C"))
  )
  res <- .assign_barcodes(mat, thresh_lower = 2, thresh_upper = 5)
  expect_named(res, c("A", "B", "C"))
  expect_true(all(is.na(res)))
})

test_that(".assign_barcodes assigns multiple barcodes if counts above threshold", {
  mat <- matrix(
    c(6, 7, 8, 6, 7, 8, 6, 7, 8),
    nrow = 3,
    dimnames = list(c("g1", "g2", "g3"), c("A", "B", "C"))
  )
  res <- .assign_barcodes(mat, thresh_lower = 2, thresh_upper = 5)
  expect_named(res, c("A", "B", "C"))
  expect_true(all(str_count(res, ";") == 2))
})

test_that(".assign_barcodes assigns only barcodes strictly above threshold", {
  mat <- matrix(
    c(2, 5, 6, 2, 5, 6, 2, 5, 6),
    nrow = 3,
    dimnames = list(c("g1", "g2", "g3"), c("A", "B", "C"))
  )
  res <- .assign_barcodes(mat, thresh_lower = 2, thresh_upper = 5)
  expect_named(res, c("A", "B", "C"))
  expect_true(all(res == "g3" | is.na(res)))
})

test_that(".assign_barcodes assigns NA if barcodes above lower and upper thresholds are not the same", {
  mat <- matrix(
    c(3, 6, 1, 1, 1, 1, 1, 1, 1),
    nrow = 3,
    dimnames = list(c("g1", "g2", "g3"), c("A", "B", "C"))
  )
  # For cell A: g1 > lower (3 > 2), g2 > upper (6 > 5), but not the same barcode
  res <- .assign_barcodes(mat, thresh_lower = 2, thresh_upper = 5)
  expect_named(res, c("A", "B", "C"))
  expect_true(is.na(res[["A"]]))
})

test_that(".fit_barcode_thresholds finds thresholds between simulated skew normal clusters", {
  set.seed(123)
  n1 <- 300; n2 <- 300; n3 <- 400
  # Simulate three skew normal clusters
  vals1 <- rsn(n1, xi = 2, omega = 0.5, alpha = 1)   # cluster 1, right-skew
  vals2 <- rsn(n2, xi = 5, omega = 0.7, alpha = 1)    # cluster 2, right-skew
  vals3 <- rsn(n3, xi = 8, omega = 1.0, alpha = 1)    # cluster 3, right-skew
  vals <- c(vals1, vals2, vals3)
  umi_counts <- 2^vals  # simulate UMI counts

  # Fit thresholds
  res <- .fit_barcode_thresholds(umi_counts, thresh = 1, g = 3)
  thresh_lower <- res$thresh_lower
  thresh_upper <- res$thresh_upper

  # Check thresholds are between clusters
  # Calculate means of each cluster in UMI space
  mean1 <- mean(vals1)
  mean2 <- mean(vals2)
  mean3 <- mean(vals3)

  # thresh_lower should be below mode for cluster 2
  expect_true(thresh_lower < 2^5)
  # thresh_upper should be above above mode for cluster 1 
  expect_true(thresh_upper > 2^3 )

  # General checks
  expect_true(thresh_upper <= max(umi_counts))
  expect_true(is.list(res))
})