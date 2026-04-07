
test_that("assign_missing_both assigns peg and puro when max combo exists", {
  merged <- tibble(cell = c("A", "B", "C"), peg = c(NA, "g1", "g2"), puro = c(NA, "p1", "p2"))
  peg_counts <- matrix(
    c(10, 5, 0, 2, 3, 4, 1, 6, 7),
    nrow = 3,
    dimnames = list(c("g1", "g2", "g3"), c("A", "B", "C"))
  )
  puro_counts <- matrix(
    c(10, 5, 0, 2, 3, 4, 1, 6, 7),
    nrow = 3,
    dimnames = list(c("p1", "p2", "p3"), c("A", "B", "C"))
  )
  # B has (g1, p1), which exists, so A should get (g1, p1)
  res <- assign_missing_both(merged, peg_counts, puro_counts)
  expect_equal(res$peg[res$cell == "A"], "g1")
  expect_equal(res$puro[res$cell == "A"], "p1")
})

test_that("assign_missing_both does not assign if max combo does not exist", {
  merged <- tibble(cell = c("A", "B"), peg = c(NA, "g1"), puro = c(NA, "p1"))
  peg_counts <- matrix(
    c(10, 5, 0, 2, 3, 4),
    nrow = 3,
    dimnames = list(c("g1", "g2", "g3"), c("A", "B"))
  )
  puro_counts <- matrix(
    c(1, 5, 0, 2, 3, 4),
    nrow = 3,
    dimnames = list(c("p1", "p2", "p3"), c("A", "B"))
  )
  # No (g1, p1) in merged
  res <- assign_missing_both(merged, peg_counts, puro_counts)
  expect_true(is.na(res$peg[res$cell == "A"]))
  expect_true(is.na(res$puro[res$cell == "A"]))
})

test_that("assign_missing_both leaves cells with assignments unchanged", {
  merged <- tibble(cell = c("A", "B"), peg = c("g1", "g2"), puro = c("p1", "p2"))
  peg_counts <- matrix(
    c(10, 5, 0, 2, 3, 4),
    nrow = 3,
    dimnames = list(c("g1", "g2", "g3"), c("A", "B"))
  )
  puro_counts <- matrix(
    c(10, 5, 0, 2, 3, 4),
    nrow = 3,
    dimnames = list(c("p1", "p2", "p3"), c("A", "B"))
  )
  res <- assign_missing_both(merged, peg_counts, puro_counts)
  expect_equal(res$peg, merged$peg)
  expect_equal(res$puro, merged$puro)
})

test_that("assign_missing_both works with multiple missing", {
  merged <- tibble(cell = c("A", "B", "C"), peg = c(NA, "g1", NA), puro = c(NA, "p1", NA))
  peg_counts <- matrix(
    c(10, 5, 0, 2, 3, 4, 1, 6, 7),
    nrow = 3,
    dimnames = list(c("g1", "g2", "g3"), c("A", "B", "C"))
  )
  puro_counts <- matrix(
    c(10, 5, 0, 2, 3, 4, 1, 6, 7),
    nrow = 3,
    dimnames = list(c("p1", "p2", "p3"), c("A", "B", "C"))
  )
  # Only A has (g1, p1) as highest count, so only A should get assigned and not C
  res <- assign_missing_both(merged, peg_counts, puro_counts)
  expect_equal(res$peg[res$cell == "A"], "g1")
  expect_equal(res$puro[res$cell == "A"], "p1")
  expect_true(is.na(res$peg[res$cell == "C"]))
  expect_true(is.na(res$puro[res$cell == "C"]))
})