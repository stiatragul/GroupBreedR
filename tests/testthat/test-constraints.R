test_that("resolve_per_group recycles scalars, validates named/unnamed vectors", {
  expect_equal(resolve_per_group(5, c("1", "2", "3")), c(`1` = 5, `2` = 5, `3` = 5))

  expect_equal(resolve_per_group(c(1, 2, 3), c("1", "2", "3")), c(`1` = 1, `2` = 2, `3` = 3))
  expect_error(resolve_per_group(c(1, 2), c("1", "2", "3")), "length 1 or length")

  named <- c(`2` = 20, `1` = 10, `3` = 30)
  expect_equal(resolve_per_group(named, c("1", "2", "3")), c(`1` = 10, `2` = 20, `3` = 30))
  expect_error(resolve_per_group(c(`1` = 10, `2` = 20), c("1", "2", "3")), "missing group")
})

test_that("energy_function supports per-group target vectors and costs empty groups in group_ids", {
  ids <- paste0("i", 1:4)
  grm <- matrix(0, 4, 4, dimnames = list(ids, ids))
  sex <- stats::setNames(c("M", "F", "M", "F"), ids)
  assignment <- stats::setNames(c(1, 1, 2, 2), ids) # group 1: 2 members, group 2: 2 members

  # per-group target_n: group 1 wants 2 (matches, 0 cost), group 2 wants 5 (off by 3, cost 9)
  result <- energy_function(
    assignment, grm, sex,
    target_n = c(2, 5), target_male = 1, target_female = 1,
    group_ids = c(1, 2)
  )
  expect_equal(unname(result$components["size"]), 9)

  # group_ids includes a third, currently-empty group -- it still costs
  # against its own target_n (an unused tank is a real utilization cost)
  result_with_empty <- energy_function(
    assignment, grm, sex,
    target_n = c(2, 5, 3), target_male = 1, target_female = 1,
    group_ids = c(1, 2, 3)
  )
  expect_equal(unname(result_with_empty$components["size"]), 9 + 3^2)
})

test_that("relatedness_pairs = 'cross_sex' (default) excludes same-sex pairs; 'all' includes them", {
  ids <- c("m1", "m2", "f1")
  grm <- matrix(0, 3, 3, dimnames = list(ids, ids))
  grm["m1", "m2"] <- grm["m2", "m1"] <- 0.9 # highly related males, irrelevant to breeding risk
  grm["m1", "f1"] <- grm["f1", "m1"] <- 0.1
  grm["m2", "f1"] <- grm["f1", "m2"] <- 0.3
  diag(grm) <- 0.5
  sex <- stats::setNames(c("M", "M", "F"), ids)
  assignment <- stats::setNames(c(1, 1, 1), ids)

  cross_sex <- energy_function(assignment, grm, sex, target_n = 3, target_male = 2, target_female = 1)
  all_pairs <- energy_function(
    assignment, grm, sex,
    target_n = 3, target_male = 2, target_female = 1, relatedness_pairs = "all"
  )

  expect_equal(unname(cross_sex$components["relatedness"]), mean(c(0.1, 0.3))) # only m1-f1, m2-f1
  expect_equal(unname(all_pairs$components["relatedness"]), mean(c(0.9, 0.1, 0.3))) # all three pairs
  expect_lt(unname(cross_sex$components["relatedness"]), unname(all_pairs$components["relatedness"]))
})

test_that("allocate_groups respects hard per-group capacity", {
  suppress_sex_ratio_target_warning({
    sim <- simulate_candidates(n = 16, n_groups = 2, seed = 10)
    result <- allocate_groups(
      grm = sim$grm, sex = sim$sex,
      n_groups = 2, target_n = 8, target_male = 4, target_female = 4,
      capacity = c(6, 10),
      n_iter = 3000, seed = 10
    )

    counts <- table(result$assignment)
    expect_lte(unname(counts["1"]), 6)
    expect_lte(unname(counts["2"]), 10)
    expect_equal(sum(counts), 16) # allow_unallocated = FALSE: everyone placed
  })
})

test_that("allocate_groups respects hard min_diff_mf/max_diff_mf bounds", {
  suppress_sex_ratio_target_warning({
    sim <- simulate_candidates(n = 20, n_groups = 2, seed = 11)
    result <- allocate_groups(
      grm = sim$grm, sex = sim$sex,
      n_groups = 2, target_n = 10, target_male = 5, target_female = 5,
      min_diff_mf = -2, max_diff_mf = 2,
      n_iter = 5000, seed = 11
    )

    for (g in c(1, 2)) {
      members <- names(result$assignment)[result$assignment == g]
      diff_mf <- sum(sim$sex[members] == "M") - sum(sim$sex[members] == "F")
      expect_gte(diff_mf, -2)
      expect_lte(diff_mf, 2)
    }
  })
})

test_that("allocate_groups respects eligible_groups (hard categorical restriction)", {
  suppress_sex_ratio_target_warning({
    sim <- simulate_candidates(n = 12, n_groups = 3, seed = 12)
    ids <- rownames(sim$grm)
    # first 4 individuals restricted to group 1 only; rest unrestricted
    restricted <- ids[1:4]
    eligible <- stats::setNames(rep(list(1L), length(restricted)), restricted)

    result <- allocate_groups(
      grm = sim$grm, sex = sim$sex,
      n_groups = 3, target_n = 4, target_male = 2, target_female = 2,
      eligible_groups = eligible,
      n_iter = 3000, seed = 12
    )

    expect_true(all(result$assignment[restricted] == 1))
  })
})

test_that("allocate_groups errors when hard capacity can't fit the population (allow_unallocated = FALSE)", {
  sim <- simulate_candidates(n = 10, n_groups = 2, seed = 13)
  expect_error(
    allocate_groups(
      grm = sim$grm, sex = sim$sex,
      n_groups = 2, target_n = 3, target_male = 1, target_female = 2,
      capacity = c(3, 3), # total 6 < 10 individuals
      n_iter = 10
    ),
    "could not place"
  )
})

test_that("allocate_groups warns when min/max_diff_mf repair can't fully resolve at init", {
  ids <- paste0("i", 1:6)
  grm <- matrix(0.1, 6, 6, dimnames = list(ids, ids))
  diag(grm) <- 0.5
  sex <- stats::setNames(rep("M", 6), ids) # all-male pool
  grm_named <- grm

  expect_warning(
    allocate_groups(
      grm = grm_named, sex = sex,
      n_groups = 2, target_n = 3, target_male = 3, target_female = 0,
      min_diff_mf = 0, max_diff_mf = 0, # requires exact M=F balance -- impossible, all-male pool
      n_iter = 10
    ),
    "still has"
  )
})

test_that("allocate_groups_multistart returns the best of n_restarts runs", {
  sim <- simulate_candidates(n = 16, n_groups = 4, seed = 14)
  result <- allocate_groups_multistart(
    grm = sim$grm, sex = sim$sex,
    n_groups = 4, target_n = 4, target_male = 2, target_female = 2,
    n_iter = 500, n_restarts = 4
  )

  expect_length(result$all_energies, 4)
  expect_equal(result$energy, min(result$all_energies))
})

test_that("allocate_groups_multistart gives identical results serial vs. parallel", {
  sim <- simulate_candidates(n = 16, n_groups = 4, seed = 14)
  args <- list(
    grm = sim$grm, sex = sim$sex,
    n_groups = 4, target_n = 4, target_male = 2, target_female = 2,
    n_iter = 500, n_restarts = 4
  )

  serial <- do.call(allocate_groups_multistart, c(args, list(n_cores = 1)))
  parallel_run <- do.call(allocate_groups_multistart, c(args, list(n_cores = 2)))

  expect_identical(serial$all_energies, parallel_run$all_energies)
  expect_identical(serial$assignment, parallel_run$assignment)
  expect_identical(serial$energy, parallel_run$energy)
})

test_that("initial_assignment warm-starts the search and is validated", {
  suppress_sex_ratio_target_warning({
    set.seed(3)
    sim <- simulate_candidates(n = 16, n_groups = 4)
    ids <- rownames(sim$grm)
    good <- stats::setNames(rep(1:4, each = 4), ids)

    args <- list(
      grm = sim$grm, sex = sim$sex, n_groups = 4,
      target_n = 4, target_male = 2, target_female = 2,
      capacity = 4, n_iter = 200, seed = 1
    )

    # a valid warm start is accepted and never returns a worse energy than it started at
    start_energy <- energy_function(
      good, sim$grm, sim$sex, target_n = 4, target_male = 2, target_female = 2, group_ids = 1:4
    )$energy
    res <- do.call(allocate_groups, c(args, list(initial_assignment = good)))
    expect_lte(res$energy, start_energy)

    # zero iterations must hand the warm start straight back
    held <- do.call(allocate_groups, c(
      utils::modifyList(args, list(n_iter = 0)), list(initial_assignment = good)
    ))
    expect_equal(held$assignment, good)

    # over capacity: 5 individuals in group 1, which caps at 4
    over_cap <- stats::setNames(c(rep(1L, 5), rep(2L, 4), rep(3L, 4), rep(4L, 3)), ids)
    expect_error(
      do.call(allocate_groups, c(args, list(initial_assignment = over_cap))),
      "violates capacity"
    )

    # ineligible placement
    expect_error(
      do.call(allocate_groups, c(args, list(
        initial_assignment = good,
        eligible_groups = stats::setNames(list(2:4), ids[1]) # id1 barred from group 1
      ))),
      "not eligible"
    )

    # missing ids
    expect_error(
      do.call(allocate_groups, c(args, list(initial_assignment = good[1:5]))),
      "must be named"
    )

    # out-of-range group label
    bad_label <- good
    bad_label[1] <- 99L
    expect_error(
      do.call(allocate_groups, c(args, list(initial_assignment = bad_label))),
      "outside 1\\.\\.4"
    )
  })
})

test_that("constrained init repairs a skewed pool with a surplus bench", {
  # Regression: a strongly sex-skewed pool with more candidates than slots.
  # The repair pass used to deadlock here — it would push most groups to sit
  # exactly on their +/- bound, leaving one group badly skewed and no single
  # swap able to help without tipping a boundary group over. Scoring violation
  # magnitude (rather than counting offending groups) makes that trade
  # acceptable, and drawing on the unallocated surplus gives it the material.
  set.seed(11)
  n <- 98
  ids <- sprintf("id%03d", seq_len(n))
  sex <- stats::setNames(c(rep("F", 34), rep("M", 64)), ids)
  cap <- stats::setNames(c(21, 20, 18, 20), as.character(1:4))
  tol <- stats::setNames(rep(5, 4), as.character(1:4))

  for (s in 1:5) {
    set.seed(s)
    a <- expect_no_warning(
      init_assignment_constrained(ids, 4, TRUE, sex, cap, -tol, tol, NULL)
    )
    for (g in 1:4) {
      members <- ids[!is.na(a) & a == g]
      expect_lte(length(members), cap[[as.character(g)]])
      diff_mf <- sum(sex[members] == "M") - sum(sex[members] == "F")
      expect_lte(abs(diff_mf), 5)
    }
  }
})

# Regression: the hard-constrained search must be able to EXCHANGE a placed
# individual for a benched one. Two things broke without that move, both
# silently (nothing errors — the search just returns its random start):
#
#   1. n_groups == 1 had a completely empty neighbourhood, because the
#      placed<->placed swap requires two different groups.
#   2. With every group at capacity, the surplus pool was frozen out entirely:
#      the add-toggle needs a group under capacity, and exact min/max_diff_mf
#      bounds make the remove-then-add detour infeasible.

test_that("a single hard-constrained group still improves on its random start", {
  sim <- simulate_candidates(n = 40, n_groups = 2, seed = 11)
  score <- function(ids) {
    p <- utils::combn(ids, 2)
    mean(sim$grm[cbind(p[1, ], p[2, ])])
  }

  res <- allocate_groups(
    grm = sim$grm, sex = sim$sex, n_groups = 1,
    target_n = 8, target_male = 4, target_female = 4,
    capacity = 8, min_diff_mf = 0, max_diff_mf = 0,
    relatedness_pairs = "all", allow_unallocated = TRUE,
    n_iter = 5000, seed = 11
  )
  picked <- names(res$assignment)[!is.na(res$assignment)]

  expect_length(picked, 8)
  expect_equal(sum(sim$sex[picked] == "M"), 4)
  expect_equal(sum(sim$sex[picked] == "F"), 4)

  # Must beat the overwhelming majority of random draws of the same shape.
  # Pre-fix this sat at chance, because the returned state WAS a random draw.
  set.seed(1)
  fs <- names(sim$sex)[sim$sex == "F"]; ms <- names(sim$sex)[sim$sex == "M"]
  rand <- replicate(200, score(c(sample(fs, 4), sample(ms, 4))))
  expect_gt(mean(rand > score(picked)), 0.9)
})

test_that("benched individuals can enter when every group is already at capacity", {
  sim <- simulate_candidates(n = 30, n_groups = 3, seed = 5)
  # 3 groups x 8 = 24 placed of 30, so 6 sit on the bench and every group
  # starts and stays exactly full.
  res <- allocate_groups(
    grm = sim$grm, sex = sim$sex, n_groups = 3,
    target_n = 8, target_male = 4, target_female = 4,
    capacity = 8, min_diff_mf = 0, max_diff_mf = 0,
    allow_unallocated = TRUE, n_iter = 4000, seed = 5
  )
  expect_equal(sum(!is.na(res$assignment)), 24)
  # Every group exactly full and sex-balanced, i.e. the constraints held.
  tab <- table(res$assignment)
  expect_true(all(tab == 8))
})

test_that("must_allocate individuals are never benched (lean path)", {
  suppress_sex_ratio_target_warning({
    sim <- simulate_candidates(n = 20, n_groups = 3, seed = 7)
    keepers <- rownames(sim$grm)[c(1, 4, 9, 15)]
    res <- allocate_groups(
      grm = sim$grm, sex = sim$sex, n_groups = 3,
      target_n = 6, target_male = 3, target_female = 3,
      allow_unallocated = TRUE, must_allocate = keepers,
      n_iter = 3000, seed = 7
    )
    expect_false(anyNA(res$assignment[keepers]))
    expect_true(anyNA(res$assignment)) # some non-keepers still allowed off
  })
})

test_that("must_allocate individuals are never benched (hard-constrained, pool > capacity)", {
  sim <- simulate_candidates(n = 30, n_groups = 3, seed = 8)
  keepers <- rownames(sim$grm)[c(2, 5, 11, 20, 27)]
  res <- allocate_groups(
    grm = sim$grm, sex = sim$sex, n_groups = 3,
    target_n = 8, target_male = 4, target_female = 4,
    capacity = 8, min_diff_mf = 0, max_diff_mf = 0,
    allow_unallocated = TRUE, must_allocate = keepers,
    n_iter = 5000, seed = 8
  )
  expect_equal(sum(!is.na(res$assignment)), 24) # capacity still binds
  expect_false(anyNA(res$assignment[keepers])) # but keepers are among the 24
})

test_that("must_allocate errors on unknown ids and on over-subscription", {
  sim <- simulate_candidates(n = 12, n_groups = 2, seed = 9)
  expect_error(
    allocate_groups(
      grm = sim$grm, sex = sim$sex, n_groups = 2,
      target_n = 6, target_male = 3, target_female = 3,
      allow_unallocated = TRUE, must_allocate = c(rownames(sim$grm)[1], "ghost_id"),
      n_iter = 10
    ),
    "not in `grm`"
  )
  expect_error(
    allocate_groups(
      grm = sim$grm, sex = sim$sex, n_groups = 2,
      target_n = 3, target_male = 2, target_female = 1,
      capacity = c(3, 3), allow_unallocated = TRUE,
      must_allocate = rownames(sim$grm)[1:7], # 7 required, only 6 slots
      n_iter = 10
    ),
    "at most 6"
  )
})

test_that("warm start that benches a must_allocate individual is rejected", {
  suppress_sex_ratio_target_warning({
    sim <- simulate_candidates(n = 15, n_groups = 3, seed = 10)
    ids <- rownames(sim$grm)
    warm <- stats::setNames(rep(1:3, length.out = 15), ids)
    warm[ids[2]] <- NA # bench one
    expect_error(
      allocate_groups(
        grm = sim$grm, sex = sim$sex, n_groups = 3,
        target_n = 5, target_male = 2, target_female = 3,
        allow_unallocated = TRUE, must_allocate = ids[2],
        initial_assignment = warm, n_iter = 10
      ),
      "must-allocate"
    )
  })
})

test_that("group sizes can reach unequal targets when everyone must be placed", {
  suppress_sex_ratio_target_warning({
    s <- simulate_candidates(n = 24, n_groups = 4, seed = 1)
    n_target <- c(4, 4, 8, 8)
    r <- allocate_groups(
      s$grm, s$sex, n_groups = 4, target_n = n_target,
      target_male = n_target / 2, target_female = n_target / 2,
      weights = list(w_sex_ratio = 0), n_iter = 5000, seed = 1
    )
    expect_equal(tabulate(r$assignment, 4), n_target)
    expect_false(anyNA(r$assignment))
  })
})

test_that("single-individual moves respect capacity, sex bounds and eligibility", {
  suppress_sex_ratio_target_warning({
    s <- simulate_candidates(n = 24, n_groups = 4, seed = 2)
    ids <- rownames(s$grm)
    eligible <- stats::setNames(rep(list(c(1L, 2L)), 3), ids[1:3])
    for (sd in 1:3) {
      r <- allocate_groups(
        s$grm, s$sex, n_groups = 4, target_n = 6, target_male = 3, target_female = 3,
        capacity = 9, min_diff_mf = -6, max_diff_mf = 6, eligible_groups = eligible,
        n_iter = 3000, seed = sd
      )
      expect_false(anyNA(r$assignment))
      expect_true(all(tabulate(r$assignment, 4) <= 9))
      expect_true(all(r$assignment[ids[1:3]] %in% c(1, 2)))
      diff_mf <- vapply(1:4, function(g) {
        m <- ids[r$assignment == g]
        sum(s$sex[m] == "M") - sum(s$sex[m] == "F")
      }, numeric(1))
      expect_true(all(abs(diff_mf) <= 6))
    }
  })
})

test_that("a skew vector with zeros does not break the search", {
  suppress_sex_ratio_target_warning({
    s <- simulate_candidates(n = 24, n_groups = 4, seed = 1)
    males <- names(s$sex)[s$sex == "M"]
    skew <- stats::setNames(c(5, rep(0, length(males) - 1)), males)
    for (pairs in c("cross_sex", "all")) {
      r <- allocate_groups(
        s$grm, s$sex, n_groups = 4, target_n = 6, target_male = 3, target_female = 3,
        skew = skew, relatedness_pairs = pairs, n_iter = 500, seed = 1
      )
      expect_true(is.finite(r$energy))
    }
  })
})

test_that("transfer_cost without institution errors instead of being ignored", {
  s <- simulate_candidates(n = 24, n_groups = 4, seed = 1)
  cost <- stats::setNames(rep(1, 24), rownames(s$grm))
  expect_error(
    allocate_groups(
      s$grm, s$sex, n_groups = 4, target_n = 6, target_male = 3, target_female = 3,
      transfer_cost = cost, n_iter = 10, seed = 1
    ),
    "institution"
  )
})
