test_that("allocate_groups assigns every individual when allow_unallocated = FALSE", {
  suppress_sex_ratio_target_warning({
    sim <- simulate_candidates(n = 12, n_groups = 3, seed = 1)
    result <- allocate_groups(
      grm = sim$grm, sex = sim$sex,
      n_groups = 3, target_n = 4, target_male = 2, target_female = 2,
      n_iter = 200, seed = 1
    )

    expect_false(anyNA(result$assignment))
    expect_setequal(names(result$assignment), rownames(sim$grm))
    expect_setequal(unique(result$assignment), 1:3)
  })
})

test_that("allocate_groups leaves individuals unallocated when allowed and n doesn't divide evenly", {
  suppress_sex_ratio_target_warning({
    sim <- simulate_candidates(n = 10, n_groups = 3, seed = 2)
    result <- allocate_groups(
      grm = sim$grm, sex = sim$sex,
      n_groups = 3, target_n = 3, target_male = 2, target_female = 1,
      allow_unallocated = TRUE, n_iter = 200, seed = 2
    )

    # 10 individuals can't split evenly across 3 groups of 3 (and the exact
    # count left out also depends on how well the pool's sex ratio matches
    # 2M/1F per group), so just check the mechanism works structurally.
    n_assigned <- sum(!is.na(result$assignment))
    expect_true(anyNA(result$assignment))
    expect_true(n_assigned > 0 && n_assigned <= 9)
    expect_setequal(stats::na.omit(result$assignment), 1:3)
  })
})

test_that("best-so-far energy trace is non-increasing", {
  suppress_sex_ratio_target_warning({
    sim <- simulate_candidates(n = 12, n_groups = 3, seed = 3)
    result <- allocate_groups(
      grm = sim$grm, sex = sim$sex,
      n_groups = 3, target_n = 4, target_male = 2, target_female = 2,
      n_iter = 300, seed = 3
    )

    expect_true(all(diff(result$trace) <= 0))
  })
})

test_that("same seed gives identical results", {
  suppress_sex_ratio_target_warning({
    sim <- simulate_candidates(n = 12, n_groups = 3, seed = 4)

    a <- allocate_groups(
      grm = sim$grm, sex = sim$sex,
      n_groups = 3, target_n = 4, target_male = 2, target_female = 2,
      n_iter = 150, seed = 42
    )
    b <- allocate_groups(
      grm = sim$grm, sex = sim$sex,
      n_groups = 3, target_n = 4, target_male = 2, target_female = 2,
      n_iter = 150, seed = 42
    )

    expect_identical(a$assignment, b$assignment)
    expect_identical(a$energy, b$energy)
  })
})

test_that("allocate_groups substantially reduces energy versus the starting allocation", {
  suppress_sex_ratio_target_warning({
    sim <- simulate_candidates(n = 20, n_groups = 5, within_family_mean = 0.3, between_family_mean = 0.01, seed = 5)

    start <- energy_function(
      stats::setNames(rep(1:5, length.out = 20), rownames(sim$grm)),
      sim$grm, sim$sex,
      target_n = 4, target_male = 2, target_female = 2
    )

    result <- allocate_groups(
      grm = sim$grm, sex = sim$sex,
      n_groups = 5, target_n = 4, target_male = 2, target_female = 2,
      n_iter = 3000, seed = 5
    )

    expect_lt(result$energy, start$energy)
  })
})

test_that("summarize_groups reports correct per-group counts", {
  suppress_sex_ratio_target_warning({
    sim <- simulate_candidates(n = 12, n_groups = 3, seed = 6)
    result <- allocate_groups(
      grm = sim$grm, sex = sim$sex,
      n_groups = 3, target_n = 4, target_male = 2, target_female = 2,
      n_iter = 200, seed = 6
    )

    summary_df <- summarize_groups(result, sim$sex)

    expect_equal(nrow(summary_df), 3)
    expect_equal(sum(summary_df$n), 12)
    expect_equal(summary_df$n, summary_df$n_male + summary_df$n_female)
  })
})

test_that("allocate_groups rejects sex values outside M/F", {
  sim <- simulate_candidates(n = 6, n_groups = 2, seed = 7)
  bad_sex <- sim$sex
  bad_sex[1] <- "U"

  expect_error(
    allocate_groups(
      grm = sim$grm, sex = bad_sex,
      n_groups = 2, target_n = 3, target_male = 1, target_female = 1,
      n_iter = 10
    ),
    "'M' or 'F'"
  )
})

test_that("allocate_groups_multistart progress bar is optional and never changes the result", {
  sim <- simulate_candidates(n = 12, n_groups = 3, seed = 1)
  sim$sex[] <- rep(c("M", "F"), each = 6)
  run <- function(...) allocate_groups_multistart(
    grm = sim$grm, sex = sim$sex, n_groups = 3,
    target_n = 4, target_male = 2, target_female = 2,
    n_iter = 100, n_restarts = 4, ...
  )
  quiet <- run(progress = FALSE)
  out <- utils::capture.output(shown <- run(progress = TRUE))
  expect_true(any(grepl("100%", out)))
  expect_identical(shown$all_energies, quiet$all_energies)
  expect_identical(utils::capture.output(invisible(run(progress = FALSE))), character(0))
  # batches of n_cores give the same answer as serial
  out2 <- utils::capture.output(batched <- run(progress = TRUE, n_cores = 2))
  expect_identical(batched$all_energies, quiet$all_energies)
})
