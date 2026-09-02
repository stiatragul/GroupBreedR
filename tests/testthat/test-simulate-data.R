test_that("simulate_candidates returns a valid, symmetric, ID-matched GRM", {
  sim <- simulate_candidates(n = 15, n_groups = 4, seed = 1)

  expect_true(validate_grm(sim$grm))
  expect_equal(dim(sim$grm), c(15, 15))
  expect_setequal(names(sim$sex), rownames(sim$grm))
  expect_setequal(names(sim$family), rownames(sim$grm))
  expect_true(all(sim$sex %in% c("M", "F")))
})

test_that("simulate_candidates within-family relatedness exceeds between-family on average", {
  sim <- simulate_candidates(
    n = 60, n_groups = 4,
    within_family_mean = 0.3, between_family_mean = 0.02,
    seed = 2
  )

  ids <- rownames(sim$grm)
  pairs <- t(utils::combn(ids, 2))
  same_family <- sim$family[pairs[, 1]] == sim$family[pairs[, 2]]
  values <- sim$grm[pairs]

  expect_gt(mean(values[same_family]), mean(values[!same_family]))
})

test_that("simulate_candidates is reproducible with a seed", {
  a <- simulate_candidates(n = 10, n_groups = 3, seed = 99)
  b <- simulate_candidates(n = 10, n_groups = 3, seed = 99)

  expect_identical(a$grm, b$grm)
  expect_identical(a$sex, b$sex)
})
