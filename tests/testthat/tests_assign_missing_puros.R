
test_that("assign_missing_puros assigns puro when peg matches and puro count is highest", {
  merged <- tibble(cell = c("A", "B", "C"), peg = c("g1", "g1", "g2"), puro = c(NA, "p1", "p2"))
  puro_counts <- matrix(
    c(10, 5, 0, 2, 3, 4, 1, 6, 7),
    nrow = 3,
    dimnames = list(c("p1", "p2", "p3"), c("A", "B", "C"))
  )
  res <- assign_missing_puros(merged, puro_counts)
  expect_equal(res$puro[res$cell == "A"], "p1")
})

test_that("assign_missing_puros does not assign puro if no same peg puros", {
  merged <- tibble(cell = c("A", "B"), peg = c("g1", "g2"), puro = c(NA, "p1"))
  puro_counts <- matrix(
    c(10, 5, 0, 2, 3, 4),
    nrow = 3,
    dimnames = list(c("p1", "p2", "p3"), c("A", "B"))
  )
  res <- assign_missing_puros(merged, puro_counts)
  expect_true(is.na(res$puro[res$cell == "A"]))
})

test_that("assign_missing_puros does not assign puro if puro_max not in same_peg_puros", {
  merged <- tibble(cell = c("A", "B"), peg = c("g1", "g1"), puro = c(NA, "p2"))
  puro_counts <- matrix(
    c(10, 5, 0, 2, 3, 4),
    nrow = 3,
    dimnames = list(c("p1", "p2", "p3"), c("A", "B"))
  )
  res <- assign_missing_puros(merged, puro_counts)
  expect_true(is.na(res$puro[res$cell == "A"]))
})

test_that("assign_missing_puros leaves cells with puro unchanged", {
  merged <- tibble(cell = c("A", "B"), peg = c("g1", "g1"), puro = c("p1", "p2"))
  puro_counts <- matrix(
    c(10, 5, 0, 2, 3, 4),
    nrow = 3,
    dimnames = list(c("p1", "p2", "p3"), c("A", "B"))
  )
  res <- assign_missing_puros(merged, puro_counts)
  expect_equal(res$puro, merged$puro)
})

test_that("assign_missing_puros works with multiple missing puros", {
  merged <- tibble(cell = c("A", "B", "C"), peg = c("g1", "g1", "g1"), puro = c(NA, "p1", NA))
  puro_counts <- matrix(
    c(10, 5, 0, 2, 3, 4, 1, 6, 7),
    nrow = 3,
    dimnames = list(c("p1", "p2", "p3"), c("A", "B", "C"))
  )
  res <- assign_missing_puros(merged, puro_counts)
  expect_equal(res$puro[res$cell == "A"], "p1")
  expect_true(is.na(res$puro[res$cell == "C"])) # p1 is only puro for g1
})