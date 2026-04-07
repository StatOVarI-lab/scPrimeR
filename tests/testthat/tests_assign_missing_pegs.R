
test_that("assign_missing_pegs assigns peg when puro matches and peg count is highest", {
  merged <- tibble(cell = c("A", "B", "C"), puro = c("p1", "p1", "p2"), peg = c(NA, "g1", "g2"))
  peg_counts <- matrix(
    c(10, 5, 0, 2, 3, 4, 1, 6, 7),
    nrow = 3,
    dimnames = list(c("g1", "g2", "g3"), c("A", "B", "C"))
  )
  res <- assign_missing_pegs(merged, peg_counts)
  expect_equal(res$peg[res$cell == "A"], "g1")
})

test_that("assign_missing_pegs does not assign peg if no same puro pegs", {
  merged <- tibble(cell = c("A", "B"), puro = c("p1", "p2"), peg = c(NA, "g1"))
  peg_counts <- matrix(
    c(10, 5, 0, 2, 3, 4),
    nrow = 3,
    dimnames = list(c("g1", "g2", "g3"), c("A", "B"))
  )
  res <- assign_missing_pegs(merged, peg_counts)
  expect_true(is.na(res$peg[res$cell == "A"]))
})

test_that("assign_missing_pegs does not assign peg if peg_max not in same_puro_pegs", {
  merged <- tibble(cell = c("A", "B"), puro = c("p1", "p1"), peg = c(NA, "g2"))
  peg_counts <- matrix(
    c(10, 5, 0, 2, 3, 4),
    nrow = 3,
    dimnames = list(c("g1", "g2", "g3"), c("A", "B"))
  )
  res <- assign_missing_pegs(merged, peg_counts)
  expect_true(is.na(res$peg[res$cell == "A"]))
})

test_that("assign_missing_pegs leaves cells with peg unchanged", {
  merged <- tibble(cell = c("A", "B"), puro = c("p1", "p1"), peg = c("g1", "g2"))
  peg_counts <- matrix(
    c(10, 5, 0, 2, 3, 4),
    nrow = 3,
    dimnames = list(c("g1", "g2", "g3"), c("A", "B"))
  )
  res <- assign_missing_pegs(merged, peg_counts)
  expect_equal(res$peg, merged$peg)
})

test_that("assign_missing_pegs works with multiple missing pegs", {
  merged <- tibble(cell = c("A", "B", "C"), puro = c("p1", "p1", "p1"), peg = c(NA, "g1", NA))
  peg_counts <- matrix(
    c(10, 5, 0, 2, 3, 4, 1, 6, 7),
    nrow = 3,
    dimnames = list(c("g1", "g2", "g3"), c("A", "B", "C"))
  )
  res <- assign_missing_pegs(merged, peg_counts)
  expect_equal(res$peg[res$cell == "A"], "g1")
  expect_true(is.na(res$peg[res$cell == "C"])) # g1 is only peg for p1
})