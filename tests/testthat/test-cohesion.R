make_case <- function(seed = 1, n = 24, n_groups = 4) {
  sim <- simulate_candidates(n = n, n_groups = n_groups, seed = seed)
  a <- stats::setNames(rep(seq_len(n_groups), length.out = n), names(sim$sex))
  list(sim = sim, assignment = a, n_groups = n_groups)
}

test_that("w_cohesion defaults to 0 and leaves the energy untouched", {
  expect_equal(default_weights()$w_cohesion, 0)

  x <- make_case()
  e <- energy_function(
    x$assignment, x$sim$grm, x$sim$sex,
    target_n = 6, target_male = 3, target_female = 3
  )
  expect_true("cohesion" %in% names(e$components))
  expect_equal(unname(e$components[["cohesion"]]), 0)
  # Components must still sum to the reported energy.
  expect_equal(sum(e$components), e$energy)
})

test_that("the cohesion component is the negated, weighted sum of male-male relatedness", {
  x <- make_case(seed = 2)
  w <- 0.5
  e <- energy_function(
    x$assignment, x$sim$grm, x$sim$sex,
    target_n = 6, target_male = 3, target_female = 3,
    weights = list(w_cohesion = w)
  )

  expected <- sum(vapply(seq_len(x$n_groups), function(g) {
    m <- names(x$assignment)[x$assignment == g]
    m <- m[x$sim$sex[m] == "M"]
    if (length(m) < 2) 0 else mean(x$sim$grm[t(utils::combn(m, 2))])
  }, numeric(1)))

  expect_equal(unname(e$components[["cohesion"]]), -w * expected)
  expect_equal(sum(e$components), e$energy)
})

test_that("cohesion is a reward: more related males lower the energy", {
  # Two males identical in every way except relatedness to each other.
  ids <- c("m1", "m2", "f1", "f2")
  grm <- matrix(0.01, 4, 4, dimnames = list(ids, ids))
  diag(grm) <- 0.5
  sex <- stats::setNames(c("M", "M", "F", "F"), ids)
  a <- stats::setNames(c(1, 1, 1, 1), ids)

  low <- energy_function(a, grm, sex, target_n = 4, target_male = 2,
                         target_female = 2, weights = list(w_cohesion = 1))
  grm["m1", "m2"] <- grm["m2", "m1"] <- 0.25 # now full sibs
  high <- energy_function(a, grm, sex, target_n = 4, target_male = 2,
                          target_female = 2, weights = list(w_cohesion = 1))

  expect_lt(high$energy, low$energy)
  # ...and it is the cohesion term doing it, not relatedness (male-female
  # pairs are untouched, so that term must be identical).
  expect_equal(high$components[["relatedness"]], low$components[["relatedness"]])
})

test_that("cohesion_sex = 'F' scores female-female pairs instead", {
  x <- make_case(seed = 3)
  m_based <- energy_function(
    x$assignment, x$sim$grm, x$sim$sex, target_n = 6, target_male = 3,
    target_female = 3, weights = list(w_cohesion = 1), cohesion_sex = "M"
  )
  f_based <- energy_function(
    x$assignment, x$sim$grm, x$sim$sex, target_n = 6, target_male = 3,
    target_female = 3, weights = list(w_cohesion = 1), cohesion_sex = "F"
  )
  expect_false(isTRUE(all.equal(
    m_based$components[["cohesion"]], f_based$components[["cohesion"]]
  )))

  expected_f <- sum(vapply(seq_len(x$n_groups), function(g) {
    f <- names(x$assignment)[x$assignment == g]
    f <- f[x$sim$sex[f] == "F"]
    if (length(f) < 2) 0 else mean(x$sim$grm[t(utils::combn(f, 2))])
  }, numeric(1)))
  expect_equal(unname(f_based$components[["cohesion"]]), -expected_f)
})

test_that("cohesion_sex = c('M', 'F') sums the male-male and female-female terms", {
  x <- make_case(seed = 3)
  m_based <- energy_function(
    x$assignment, x$sim$grm, x$sim$sex, target_n = 6, target_male = 3,
    target_female = 3, weights = list(w_cohesion = 1), cohesion_sex = "M"
  )
  f_based <- energy_function(
    x$assignment, x$sim$grm, x$sim$sex, target_n = 6, target_male = 3,
    target_female = 3, weights = list(w_cohesion = 1), cohesion_sex = "F"
  )
  both <- energy_function(
    x$assignment, x$sim$grm, x$sim$sex, target_n = 6, target_male = 3,
    target_female = 3, weights = list(w_cohesion = 1), cohesion_sex = c("M", "F")
  )
  expect_equal(
    unname(both$components[["cohesion"]]),
    unname(m_based$components[["cohesion"]] + f_based$components[["cohesion"]])
  )
  expect_equal(sum(both$components), both$energy)
})

test_that("two-sided cohesion helper adds both same-sex means", {
  ids <- c("m1", "m2", "f1", "f2")
  grm <- matrix(0.01, 4, 4, dimnames = list(ids, ids))
  diag(grm) <- 0.5
  grm["m1", "m2"] <- grm["m2", "m1"] <- 0.3
  grm["f1", "f2"] <- grm["f2", "f1"] <- 0.2
  sex <- stats::setNames(c("M", "M", "F", "F"), ids)
  expect_equal(mean_same_sex_relatedness(ids, grm, sex, c("M", "F")), 0.5)
})

test_that("allocate_groups() accepts cohesion_sex = c('M', 'F')", {
  suppress_sex_ratio_target_warning({
    sim <- simulate_candidates(n = 60, n_groups = 5, seed = 21)
    res <- allocate_groups(
      sim$grm, sim$sex, n_groups = 5,
      target_n = 12, target_male = 6, target_female = 6,
      weights = list(w_cohesion = 3), cohesion_sex = c("M", "F"),
      n_iter = 1500, seed = 1
    )
    expect_lte(res$components[["cohesion"]], 0)
  })
})

test_that("a group with fewer than two of cohesion_sex contributes 0", {
  ids <- c("m1", "f1", "f2")
  grm <- matrix(0.1, 3, 3, dimnames = list(ids, ids))
  diag(grm) <- 0.5
  sex <- stats::setNames(c("M", "F", "F"), ids)
  expect_equal(mean_same_sex_relatedness(ids, grm, sex, "M"), 0)
  expect_equal(mean_same_sex_relatedness(character(0), grm, sex, "M"), 0)
  expect_equal(mean_same_sex_relatedness(ids, grm, sex, "F"), 0.1)
})

test_that("allocate_groups() with w_cohesion > 0 retains more male family structure", {
  sim <- simulate_candidates(n = 80, n_groups = 6, seed = 11)
  male_kin <- function(res) {
    mean(vapply(sort(unique(res$assignment)), function(g) {
      m <- names(res$assignment)[res$assignment == g]
      m <- m[sim$sex[m] == "M"]
      if (length(m) < 2) NA_real_ else mean(sim$grm[t(utils::combn(m, 2))])
    }, numeric(1)), na.rm = TRUE)
  }

  args <- list(
    grm = sim$grm, sex = sim$sex, n_groups = 6,
    target_n = 13, target_male = 6, target_female = 7,
    n_iter = 4000, seed = 1
  )
  off <- do.call(allocate_groups, args)
  on <- do.call(allocate_groups, c(args, list(weights = list(w_cohesion = 5))))

  expect_gt(male_kin(on), male_kin(off))
  # The reward must show up with the right sign.
  expect_lte(on$components[["cohesion"]], 0)
  expect_equal(off$components[["cohesion"]], 0)
})

test_that("summarize_groups() can report per-group cohesion", {
  suppress_sex_ratio_target_warning({
    sim <- simulate_candidates(n = 40, n_groups = 4, seed = 12)
    res <- allocate_groups(
      sim$grm, sim$sex, n_groups = 4,
      target_n = 10, target_male = 5, target_female = 5,
      n_iter = 500, seed = 1
    )

    plain <- summarize_groups(res, sim$sex, grm = sim$grm)
    expect_false("mean_cohesion" %in% names(plain))

    with_coh <- summarize_groups(res, sim$sex, grm = sim$grm, cohesion = TRUE)
    expect_true("mean_cohesion" %in% names(with_coh))
    expect_equal(nrow(with_coh), nrow(plain))

    g <- with_coh$group[[1]]
    m <- names(res$assignment)[!is.na(res$assignment) & res$assignment == g]
    m <- m[sim$sex[m] == "M"]
    expect_equal(
      with_coh$mean_cohesion[[1]],
      if (length(m) < 2) 0 else mean(sim$grm[t(utils::combn(m, 2))])
    )

    expect_error(summarize_groups(res, sim$sex, cohesion = TRUE), "requires `grm`")
  })
})
