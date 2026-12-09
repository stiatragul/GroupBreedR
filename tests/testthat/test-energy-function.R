test_that("validate_grm catches malformed matrices", {
  ok <- matrix(c(0, .1, .1, 0), 2, 2, dimnames = list(c("a", "b"), c("a", "b")))
  expect_true(validate_grm(ok))

  expect_error(validate_grm(matrix(1:4, 2, 2)), "row and column names")
  expect_error(validate_grm(matrix(1:6, 2, 3, dimnames = list(c("a", "b"), c("a", "b", "c")))), "square")

  asym <- matrix(c(0, .9, .1, 0), 2, 2, dimnames = list(c("a", "b"), c("a", "b")))
  expect_error(validate_grm(asym), "symmetric")
})

test_that("energy_function returns zero relatedness/sex/size cost for a perfect allocation", {
  ids <- paste0("i", 1:4)
  grm <- matrix(0, 4, 4, dimnames = list(ids, ids))
  sex <- stats::setNames(c("M", "F", "M", "F"), ids)
  assignment <- stats::setNames(c(1, 1, 2, 2), ids)

  result <- energy_function(
    assignment, grm, sex,
    target_n = 2, target_male = 1, target_female = 1
  )

  expect_equal(result$energy, 0)
  expect_equal(unname(result$components["relatedness"]), 0)
  expect_equal(unname(result$components["sex_ratio"]), 0)
  expect_equal(unname(result$components["size"]), 0)
})

test_that("energy_function penalizes deviation from target sex ratio and size", {
  ids <- paste0("i", 1:4)
  grm <- matrix(0, 4, 4, dimnames = list(ids, ids))
  sex <- stats::setNames(c("M", "M", "M", "F"), ids) # 3 males, 1 female, all one group
  assignment <- stats::setNames(rep(1, 4), ids)

  result <- energy_function(
    assignment, grm, sex,
    target_n = 2, target_male = 1, target_female = 1
  )

  # sex_ratio: (3-1)^2 + (1-1)^2 = 4 ; size: (4-2)^2 = 4
  expect_equal(unname(result$components["sex_ratio"]), 4)
  expect_equal(unname(result$components["size"]), 4)
})

test_that("energy_function ignores unallocated (NA) individuals", {
  ids <- paste0("i", 1:4)
  grm <- matrix(0.3, 4, 4, dimnames = list(ids, ids))
  diag(grm) <- 0.5
  sex <- stats::setNames(c("M", "F", "M", "F"), ids)
  assignment <- stats::setNames(c(1, 1, NA, NA), ids)

  result <- energy_function(
    assignment, grm, sex,
    target_n = 2, target_male = 1, target_female = 1
  )

  expect_equal(unname(result$components["relatedness"]), 0.3)
  expect_equal(unname(result$components["size"]), 0)
})

test_that("skew weighting shifts relatedness toward the dominant male's relationships", {
  ids <- c("m1", "m2", "f1")
  grm <- matrix(0, 3, 3, dimnames = list(ids, ids))
  grm["m1", "f1"] <- grm["f1", "m1"] <- 0.5 # m1 closely related to f1
  grm["m2", "f1"] <- grm["f1", "m2"] <- 0.0 # m2 unrelated to f1
  grm["m1", "m2"] <- grm["m2", "m1"] <- 0.0
  diag(grm) <- 0.5
  sex <- stats::setNames(c("M", "M", "F"), ids)
  assignment <- stats::setNames(c(1, 1, 1), ids)

  equal <- energy_function(assignment, grm, sex, target_n = 3, target_male = 2, target_female = 1)
  skewed <- energy_function(
    assignment, grm, sex,
    target_n = 3, target_male = 2, target_female = 1,
    skew = stats::setNames(c(10, 1), c("m1", "m2")) # m1 dominates reproduction
  )

  # weighting toward the closely-related dominant male should raise the cost
  expect_gt(unname(skewed$components["relatedness"]), unname(equal$components["relatedness"]))
})

test_that("transfer cost is charged only for individuals placed away from home", {
  ids <- paste0("i", 1:4)
  grm <- matrix(0, 4, 4, dimnames = list(ids, ids))
  sex <- stats::setNames(c("M", "F", "M", "F"), ids)
  inst <- stats::setNames(c("A", "A", "B", "B"), ids)
  cost <- stats::setNames(c(1, 2, 4, 8), ids)
  # group 1 sits at A, group 2 at B
  group_inst <- c("1" = "A", "2" = "B")

  args <- list(
    grm = grm, sex = sex, target_n = 2, target_male = 1, target_female = 1,
    group_ids = 1:2, institution = inst, group_institution = group_inst,
    transfer_cost = cost, weights = list(w_transfer = 1)
  )

  # everyone at home -> no transfer cost
  stay <- do.call(energy_function, c(list(assignment = stats::setNames(c(1, 1, 2, 2), ids)), args))
  expect_equal(unname(stay$components["transfer"]), 0)

  # i2 (home A, cost 2) and i3 (home B, cost 4) swap sites -> 2 + 4
  swap <- do.call(energy_function, c(list(assignment = stats::setNames(c(1, 2, 1, 2), ids)), args))
  expect_equal(unname(swap$components["transfer"]), 6)

  # unallocated individuals have not been moved, so they cost nothing
  drop <- do.call(energy_function, c(list(assignment = stats::setNames(c(1, NA, NA, 2), ids)), args))
  expect_equal(unname(drop$components["transfer"]), 0)
})

test_that("transfer cost errors rather than silently doing nothing without group_institution", {
  ids <- paste0("i", 1:2)
  grm <- matrix(0, 2, 2, dimnames = list(ids, ids))
  expect_error(
    energy_function(
      assignment = stats::setNames(c(1, 2), ids), grm = grm,
      sex = stats::setNames(c("M", "F"), ids),
      target_n = 1, target_male = 1, target_female = 0, group_ids = 1:2,
      institution = stats::setNames(c("A", "B"), ids),
      transfer_cost = stats::setNames(c(1, 1), ids)
    ),
    "group_institution"
  )
})

test_that("allocate_groups avoids transfers when the transfer weight dominates", {
  suppress_sex_ratio_target_warning({
    set.seed(42)
    sim <- simulate_candidates(n = 16, n_groups = 4)
    ids <- rownames(sim$grm)
    # two sites, two tanks each; individuals start evenly split between sites
    inst <- stats::setNames(rep(c("A", "B"), each = 8), ids)
    group_inst <- c("1" = "A", "2" = "A", "3" = "B", "4" = "B")

    result <- allocate_groups(
      grm = sim$grm, sex = sim$sex, n_groups = 4,
      target_n = 4, target_male = 2, target_female = 2,
      institution = inst, group_institution = group_inst,
      transfer_cost = stats::setNames(rep(1000, 16), ids),
      weights = list(w_transfer = 1),
      n_iter = 3000, seed = 1
    )

    a <- result$assignment
    placed <- names(a)[!is.na(a)]
    expect_equal(unname(result$components["transfer"]), 0)
    expect_true(all(inst[placed] == group_inst[as.character(a[placed])]))
  })
})

test_that("summarize_groups reports mean_relatedness only when given a GRM", {
  ids <- paste0("i", 1:4)
  grm <- matrix(0.5, 4, 4, dimnames = list(ids, ids))
  diag(grm) <- 1
  sex <- stats::setNames(c("M", "F", "M", "F"), ids)
  result <- list(assignment = stats::setNames(c(1, 1, 2, 2), ids))

  bare <- summarize_groups(result, sex)
  expect_false("mean_relatedness" %in% names(bare))

  full <- summarize_groups(result, sex, grm = grm)
  expect_equal(full$mean_relatedness, c(0.5, 0.5))
  expect_equal(full$n, c(2L, 2L))
})

test_that("w_size scales the size term, and w_size = 0 switches it off", {
  ids <- paste0("i", 1:4)
  grm <- matrix(0, 4, 4, dimnames = list(ids, ids))
  sex <- stats::setNames(c("M", "M", "M", "F"), ids)
  assignment <- stats::setNames(rep(1, 4), ids) # size cost (4-2)^2 = 4

  base <- energy_function(assignment, grm, sex,
                          target_n = 2, target_male = 1, target_female = 1)
  off <- energy_function(assignment, grm, sex,
                         target_n = 2, target_male = 1, target_female = 1,
                         weights = list(w_size = 0))
  triple <- energy_function(assignment, grm, sex,
                            target_n = 2, target_male = 1, target_female = 1,
                            weights = list(w_size = 3))

  expect_equal(unname(base$components["size"]), 4)
  expect_equal(unname(off$components["size"]), 0)
  expect_equal(unname(triple$components["size"]), 12)
  expect_true("w_size" %in% names(default_weights()))
  expect_false("w_density" %in% names(default_weights()))
})

test_that("deprecated w_density is accepted as an alias of w_size, with a warning", {
  ids <- paste0("i", 1:4)
  grm <- matrix(0, 4, 4, dimnames = list(ids, ids))
  sex <- stats::setNames(c("M", "M", "M", "F"), ids)
  assignment <- stats::setNames(rep(1, 4), ids)

  new <- energy_function(assignment, grm, sex,
                         target_n = 2, target_male = 1, target_female = 1,
                         weights = list(w_size = 0))
  expect_warning(
    old <- energy_function(assignment, grm, sex,
                           target_n = 2, target_male = 1, target_female = 1,
                           weights = list(w_density = 0)),
    "deprecated"
  )
  # the alias must actually take effect, not be silently ignored
  expect_equal(old$energy, new$energy)
  expect_equal(unname(old$components["size"]), 0)
})

test_that("supplying both w_size and w_density is an error", {
  ids <- paste0("i", 1:4)
  grm <- matrix(0, 4, 4, dimnames = list(ids, ids))
  sex <- stats::setNames(c("M", "F", "M", "F"), ids)
  assignment <- stats::setNames(c(1, 1, 2, 2), ids)
  expect_error(
    energy_function(assignment, grm, sex,
                    target_n = 2, target_male = 1, target_female = 1,
                    weights = list(w_size = 1, w_density = 1)),
    "not both"
  )
})

test_that("allocate_groups warns once about w_density, not once per iteration", {
  sim <- simulate_candidates(n = 12, n_groups = 3, seed = 1)
  sim$sex[] <- rep(c("M", "F"), each = 6) # reachable targets: no sex warning
  w <- testthat::capture_warnings(
    allocate_groups(grm = sim$grm, sex = sim$sex, n_groups = 3,
                    target_n = 4, target_male = 2, target_female = 2,
                    n_iter = 200, weights = list(w_density = 0), seed = 1)
  )
  expect_length(w, 1)
  expect_match(w, "deprecated")
})

test_that("allocate_groups warns when the pool cannot meet the sex targets", {
  sim <- simulate_candidates(n = 12, n_groups = 3, seed = 1)
  sim$sex[] <- rep(c("M", "F"), times = c(8, 4))
  expect_warning(
    allocate_groups(grm = sim$grm, sex = sim$sex, n_groups = 3,
                    target_n = 4, target_male = 2, target_female = 2,
                    n_iter = 10, seed = 1),
    "need 6 'F'"
  )
})
