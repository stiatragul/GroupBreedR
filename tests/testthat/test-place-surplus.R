test_that("place_surplus_females() places every female when uncapped", {
  sim <- simulate_candidates(n = 40, n_groups = 4, seed = 1)
  males <- names(sim$sex)[sim$sex == "M"]
  females <- names(sim$sex)[sim$sex == "F"]
  male_groups <- stats::setNames(rep(paste0("T", 1:4), length.out = length(males)), males)

  res <- place_surplus_females(sim$grm, males = male_groups, females = females)

  expect_length(res$unplaced, 0)
  expect_true(all(!is.na(res$assignment)))
  expect_setequal(names(res$assignment), females)
  expect_true(all(res$assignment %in% paste0("T", 1:4)))
  expect_equal(sum(res$summary$n_female_added), length(females))
})

test_that("the score matrix covers every female x group and ranks within female", {
  sim <- simulate_candidates(n = 30, n_groups = 4, seed = 2)
  males <- names(sim$sex)[sim$sex == "M"]
  females <- names(sim$sex)[sim$sex == "F"]
  male_groups <- stats::setNames(rep(c("A", "B", "C"), length.out = length(males)), males)

  res <- place_surplus_females(sim$grm, males = male_groups, females = females)

  expect_equal(nrow(res$scores), length(females) * 3)
  expect_setequal(unique(res$scores$group), c("A", "B", "C"))
  # rank 1 must be the lowest marginal for that female
  by_f <- split(res$scores, res$scores$female)
  for (d in by_f) {
    expect_equal(d$group[which.min(d$marginal)], d$group[which.min(d$rank)])
    expect_equal(sort(d$rank), seq_len(3))
  }
})

test_that("mean_relatedness is the plain mean to that group's males", {
  sim <- simulate_candidates(n = 24, n_groups = 4, seed = 3)
  males <- names(sim$sex)[sim$sex == "M"]
  females <- names(sim$sex)[sim$sex == "F"]
  male_groups <- stats::setNames(rep(c("A", "B"), length.out = length(males)), males)

  res <- place_surplus_females(sim$grm, males = male_groups, females = females)

  f <- females[[1]]
  a_males <- names(male_groups)[male_groups == "A"]
  expected <- mean(sim$grm[f, a_males])
  got <- res$scores$mean_relatedness[res$scores$female == f & res$scores$group == "A"]
  expect_equal(got, expected)
})

test_that("marginal matches the change energy_function() would see", {
  sim <- simulate_candidates(n = 24, n_groups = 4, seed = 4)
  males <- names(sim$sex)[sim$sex == "M"]
  females <- names(sim$sex)[sim$sex == "F"]
  male_groups <- stats::setNames(rep(c("A", "B"), length.out = length(males)), males)

  # One female already placed in A, so A has a non-empty starting state.
  placed <- stats::setNames("A", females[[1]])
  surplus <- females[-1]

  res <- place_surplus_females(
    sim$grm, males = male_groups, females = surplus, placed_females = placed
  )

  a_males <- names(male_groups)[male_groups == "A"]
  f <- surplus[[1]]
  before <- mean(sim$grm[a_males, females[[1]], drop = FALSE])
  after <- mean(sim$grm[a_males, c(females[[1]], f), drop = FALSE])
  expected <- after - before
  got <- res$scores$marginal[res$scores$female == f & res$scores$group == "A"]
  expect_equal(got, expected)
})

test_that("capacity_female is respected and the overflow is reported", {
  sim <- simulate_candidates(n = 40, n_groups = 4, seed = 5)
  males <- names(sim$sex)[sim$sex == "M"]
  females <- names(sim$sex)[sim$sex == "F"]
  male_groups <- stats::setNames(rep(c("A", "B"), length.out = length(males)), males)

  # Two groups, room for 2 females each, but more females than that.
  expect_warning(
    res <- place_surplus_females(
      sim$grm, males = male_groups, females = females, capacity_female = 2
    ),
    "could not be placed"
  )
  expect_true(all(res$summary$n_female_after <= 2))
  expect_equal(length(res$unplaced), length(females) - 4)
  expect_true(all(is.na(res$assignment[res$unplaced])))
})

test_that("already-placed females count toward capacity", {
  sim <- simulate_candidates(n = 30, n_groups = 4, seed = 6)
  males <- names(sim$sex)[sim$sex == "M"]
  females <- names(sim$sex)[sim$sex == "F"]
  male_groups <- stats::setNames(rep(c("A", "B"), length.out = length(males)), males)

  placed <- stats::setNames(c("A", "A"), females[1:2])
  surplus <- females[3:4]

  res <- place_surplus_females(
    sim$grm, males = male_groups, females = surplus,
    placed_females = placed,
    capacity_female = c(A = 2, B = 10)
  )
  # A is already full, so both surplus females must land in B.
  expect_true(all(res$assignment == "B"))
  expect_equal(res$summary$n_female_after[res$summary$group == "A"], 2L)
})

test_that("placement never increases total relatedness versus the worst option", {
  sim <- simulate_candidates(n = 50, n_groups = 4, seed = 7)
  males <- names(sim$sex)[sim$sex == "M"]
  females <- names(sim$sex)[sim$sex == "F"]
  male_groups <- stats::setNames(rep(paste0("T", 1:5), length.out = length(males)), males)

  res <- place_surplus_females(sim$grm, males = male_groups, females = females)
  chosen <- sum(res$summary$mean_relatedness_after)

  # Compare against 20 random valid placements of the same females.
  set.seed(11)
  worse <- 0L
  for (i in 1:20) {
    rand <- stats::setNames(sample(paste0("T", 1:5), length(females), replace = TRUE), females)
    tot <- 0
    for (g in paste0("T", 1:5)) {
      m <- names(male_groups)[male_groups == g]
      f <- names(rand)[rand == g]
      if (length(m) > 0 && length(f) > 0) tot <- tot + mean(sim$grm[m, f, drop = FALSE])
    }
    if (tot >= chosen) worse <- worse + 1L
  }
  expect_gte(worse, 18L)
})

test_that("females are spread across groups, not packed into a few", {
  # Regression: kinship alone rewards emptying groups, because a group with no
  # females has a mean relatedness of exactly 0. Left unchecked this packed 7
  # of 13 groups to capacity and left 6 empty -- backwards, since crowding
  # depresses breeding success and an empty tank is a wasted opportunity.
  sim <- simulate_candidates(n = 200, n_groups = 10, seed = 21)
  males <- names(sim$sex)[sim$sex == "M"]
  females <- names(sim$sex)[sim$sex == "F"]
  tanks <- paste0("T", sprintf("%02d", 1:10))
  male_groups <- stats::setNames(rep(tanks, length.out = length(males)), males)

  spread <- place_surplus_females(
    sim$grm, males = male_groups, females = females, capacity_female = 30
  )
  expect_equal(sum(spread$summary$n_female_after == 0), 0)
  # Even spread means no group is more than one female off any other.
  expect_lte(
    max(spread$summary$n_female_after) - min(spread$summary$n_female_after), 1
  )

  # w_spread = 0 is the documented escape hatch, and it should show the
  # pathology -- if it stops doing so, the penalty is being applied when it
  # should not be.
  packed <- place_surplus_females(
    sim$grm, males = male_groups, females = females,
    capacity_female = 30, w_spread = 0
  )
  expect_gt(sum(packed$summary$n_female_after == 0), 0)
})

test_that("target_female steers the spread and w_spread is validated", {
  sim <- simulate_candidates(n = 120, n_groups = 6, seed = 22)
  males <- names(sim$sex)[sim$sex == "M"]
  females <- names(sim$sex)[sim$sex == "F"]
  male_groups <- stats::setNames(rep(c("A", "B", "C"), length.out = length(males)), males)

  # Load B twice as heavily as A or C.
  res <- place_surplus_females(
    sim$grm, males = male_groups, females = females,
    target_female = c(A = 5, B = 20, C = 5), capacity_female = 40
  )
  n_by <- stats::setNames(res$summary$n_female_after, res$summary$group)
  expect_gt(n_by[["B"]], n_by[["A"]])
  expect_gt(n_by[["B"]], n_by[["C"]])

  expect_error(
    place_surplus_females(sim$grm, males = male_groups, females = females, w_spread = -1),
    "non-negative"
  )
})

test_that("it can derive rosters from an allocate_groups() result", {
  suppress_sex_ratio_target_warning({
    sim <- simulate_candidates(n = 40, n_groups = 4, seed = 8)
    alloc <- allocate_groups(
      sim$grm, sim$sex, n_groups = 4,
      target_n = 10, target_male = 5, target_female = 5,
      n_iter = 200, seed = 1
    )

    # Hold out a few females as the surplus.
    fem <- names(sim$sex)[sim$sex == "F"]
    surplus <- fem[1:3]
    alloc$assignment[surplus] <- NA

    res <- place_surplus_females(
      sim$grm, females = surplus, allocation = alloc, sex = sim$sex
    )
    expect_setequal(names(res$assignment), surplus)
    expect_true(all(!is.na(res$assignment)))
  })
})

test_that("it errors informatively on bad input", {
  sim <- simulate_candidates(n = 20, n_groups = 4, seed = 9)
  males <- names(sim$sex)[sim$sex == "M"]
  females <- names(sim$sex)[sim$sex == "F"]
  male_groups <- stats::setNames(rep(c("A", "B"), length.out = length(males)), males)

  expect_error(
    place_surplus_females(sim$grm, females = females),
    "Supply `males`"
  )
  expect_error(
    place_surplus_females(sim$grm, males = unname(male_groups), females = females),
    "must be a named vector"
  )
  expect_error(
    place_surplus_females(sim$grm, males = male_groups, females = c(females, "NOT_AN_ID")),
    "not in `grm`"
  )
  # A female that is also a resident male is a data error, not a no-op.
  expect_error(
    place_surplus_females(sim$grm, males = male_groups, females = c(females, males[[1]])),
    "both as surplus females"
  )
  expect_error(
    place_surplus_females(sim$grm, males = male_groups, females = females,
                          capacity_female = c(A = 5)),
    "missing entries for group"
  )
  # `placed_females` in a group with no males can't be scored -- note the
  # placed female must not also be in `females`, or the overlap check fires
  # first (which is itself the correct behaviour, tested above).
  expect_error(
    place_surplus_females(sim$grm, males = male_groups, females = females[-1],
                          placed_females = stats::setNames("Z", females[[1]])),
    "no resident males"
  )
  expect_error(
    place_surplus_females(sim$grm, females = females, allocation = list(assignment = c(a = 1))),
    "`sex` is required"
  )
})
