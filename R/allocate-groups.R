#' Allocate candidates to breeding groups by simulated annealing
#'
#' Partitions genotyped candidates into `n_groups` discrete breeding groups
#' (tanks, enclosures, or institutions) so as to minimize the composite
#' [energy_function()] cost: low intra-group genomic relatedness, groups
#' close to the target sex ratio, and groups close to the target size.
#' When a combination of soft constraints cannot all be met, the search still
#' returns a solution, and the trade-off is visible in `components`. Hard constraints (`capacity`, `min_diff_mf`/
#' `max_diff_mf`, `eligible_groups`), if used, are enforced structurally
#' instead: every state the search visits satisfies them exactly, by
#' construction (see Details).
#'
#' By default (no hard-constraint arguments set) this is a plain swap-based
#' SA over uniform groups — the lean path, unchanged from a simple
#' allocation with no special facility structure. Setting any of
#' `capacity`, `min_diff_mf`/`max_diff_mf`, or `eligible_groups` switches to
#' a constrained mode.
#'
#' @details
#' **Search moves.** Each iteration proposes one change. The basic move swaps
#' two individuals between groups, which leaves group sizes unchanged. With
#' `allow_unallocated = TRUE` an individual may also join, leave, or be
#' exchanged with the unallocated pool. With `allow_unallocated = FALSE` and
#' spare room (no `capacity`, or total capacity above the number of
#' candidates) one individual may also move to another group, so group sizes
#' can approach `target_n`. Keep `w_size` above zero in that case: relatedness
#' alone rewards emptying a group. Exact sex bounds
#' (`min_diff_mf` equal to `max_diff_mf`) forbid every single-individual move,
#' so under them group sizes cannot change this way.
#'
#' **Hard constraints and reachability.** A proposed swap is only accepted
#' if *both* affected groups satisfy `capacity` and the `min_diff_mf`/
#' `max_diff_mf` bounds *after* the swap — there is no "transiently invalid"
#' intermediate state. This means the initial assignment must already
#' satisfy every hard constraint: [allocate_groups()] builds one via a
#' constrained random placement followed by a best-effort local-search
#' repair pass, and **errors** if placement is infeasible (not enough total
#' capacity, or an individual has no eligible group with room) or **warns**
#' if repair could not fully resolve sex-ratio-bound violations before
#' search starts — in the latter case the offending group(s) may never
#' become fully valid, since (as above) no move can pass through an
#' intermediate invalid state to fix it. Loosen the bounds or check
#' `eligible_groups` against the actual candidate pool if that happens.
#'
#' @inheritParams energy_function
#' @param n_groups Number of groups (`K`) to partition candidates into.
#' @param capacity Optional hard per-group maximum size — a single value
#'   (recycled) or a per-group vector, same rules as `target_n`. `NULL`
#'   (default): no hard cap, group size is governed only by the soft
#'   `target_n` size penalty (`w_size`).
#' @param min_diff_mf,max_diff_mf Optional hard bounds on `n_male - n_female`
#'   per group — single value (recycled) or per-group vector. `NULL`
#'   (default): no hard bound, sex ratio is governed only by the soft
#'   `target_male`/`target_female` penalty. Set both to bound the ratio on
#'   both sides (e.g. `min_diff_mf = -2, max_diff_mf = 2`); set one to bound
#'   only that side.
#' @param eligible_groups Optional named list, individual id -> integer
#'   vector of group numbers that individual may be placed in (e.g. to
#'   restrict a pure-lineage founder to lineage-matched tanks only).
#'   Individuals not present in the list are eligible for every group.
#'   `NULL` (default): everyone eligible everywhere.
#' @param initial_assignment Optional named vector (same IDs as `grm`, values
#'   in `1..n_groups` or `NA`) to start the search from instead of a random
#'   start. Use it to ask which changes to a current arrangement are worth
#'   making, especially with `transfer_cost`: from a random start almost
#'   everyone begins displaced. It must satisfy every hard constraint, or the
#'   function errors. It does not cap the number of changes: at the default
#'   `init_temp = 1` the search can drift far from it, so lower `init_temp`
#'   (e.g. `0.01`, depending on the scale of `grm`) to stay close.
#' @param allow_unallocated If `TRUE`, candidates may be left unassigned
#'   (`NA`) when population size does not divide evenly, when capacity is
#'   insufficient for the full pool, or when excluding individuals lowers
#'   the objective. If `FALSE` (default), every candidate in `grm` must be
#'   placed, and placement failure under hard constraints is an error.
#' @param must_allocate Optional character vector of `grm` IDs that must be
#'   placed in some group — the search may never move them to the
#'   unallocated pool. Only meaningful with `allow_unallocated = TRUE`; with
#'   the default `allow_unallocated = FALSE` every individual is placed
#'   anyway, so this is a silent no-op. Use it for a mixed pool where some
#'   individuals are mandatory (e.g. this season's confirmed breeders) and
#'   the rest are optional. Every listed ID starts placed (in the
#'   constrained path they are placed first), and a warm start that benches
#'   one is rejected. Errors if an ID is not in `grm`, or if more
#'   individuals are required than `capacity` can hold.
#' @param n_iter Number of simulated-annealing iterations. Proposed moves
#'   rejected for violating a hard constraint still count as an iteration
#'   (and the temperature still cools) — they just aren't scored.
#' @param init_temp Initial temperature.
#' @param cooling_rate Multiplicative cooling factor applied each iteration,
#'   in `(0, 1)`.
#' @param seed Optional integer seed for reproducibility.
#'
#' @return A list with:
#'   \item{assignment}{Named vector of final group labels (1..n_groups, or
#'     `NA` if unallocated), aligned to `grm` IDs.}
#'   \item{energy}{Final energy (see [energy_function()]).}
#'   \item{components}{Named vector of the final energy's components.}
#'   \item{trace}{Numeric vector of best-so-far energy at each iteration,
#'     for convergence diagnostics.}
#' @export
#' @examples
#' set.seed(1)
#' sim <- simulate_candidates(n = 24, n_groups = 4)
#' sim$sex[] <- rep(c("M", "F"), each = 12) # 12 of each, so 3 + 3 per group is possible
#' result <- allocate_groups(
#'   grm = sim$grm, sex = sim$sex,
#'   n_groups = 4, target_n = 6, target_male = 3, target_female = 3,
#'   n_iter = 2000, seed = 1
#' )
#' result$energy
allocate_groups <- function(grm,
                             sex,
                             n_groups,
                             target_n,
                             target_male,
                             target_female,
                             capacity = NULL,
                             min_diff_mf = NULL,
                             max_diff_mf = NULL,
                             eligible_groups = NULL,
                             initial_assignment = NULL,
                             institution = NULL,
                             group_institution = NULL,
                             transfer_cost = NULL,
                             skew = NULL,
                             relatedness_pairs = c("cross_sex", "all"),
                             cohesion_sex = "M",
                             weights = list(),
                             allow_unallocated = FALSE,
                             must_allocate = NULL,
                             n_iter = 10000,
                             init_temp = 1,
                             cooling_rate = 0.995,
                             seed = NULL) {
  validate_grm(grm)
  relatedness_pairs <- match.arg(relatedness_pairs)
  cohesion_sex <- match.arg(cohesion_sex, c("M", "F"), several.ok = TRUE)
  # Resolve the deprecated `w_density` alias once here, so energy_function()
  # (called every iteration) neither warns repeatedly nor sees the old name.
  weights <- normalise_weights(weights)
  ids <- rownames(grm)
  sex <- sex[ids]
  if (any(!sex %in% c("M", "F"))) {
    stop("`sex` must be 'M' or 'F' for every individual in `grm`.", call. = FALSE)
  }
  if (!is.null(transfer_cost) && is.null(institution)) {
    stop(
      "`institution` is required when `transfer_cost` is supplied: without each ",
      "individual's home site no assignment can be identified as a transfer.",
      call. = FALSE
    )
  }
  if (!is.null(seed)) set.seed(seed)

  must_allocate <- if (is.null(must_allocate)) character(0) else unique(as.character(must_allocate))
  unknown_must <- setdiff(must_allocate, ids)
  if (length(unknown_must) > 0) {
    stop(sprintf(
      "`must_allocate` contains %d id(s) not in `grm`: %s%s",
      length(unknown_must),
      paste(utils::head(unknown_must, 10), collapse = ", "),
      if (length(unknown_must) > 10) ", ..." else ""
    ), call. = FALSE)
  }

  group_seq <- seq_len(n_groups)
  group_ids_chr <- as.character(group_seq)
  capacity_g <- if (is.null(capacity)) NULL else resolve_per_group(capacity, group_ids_chr)
  min_diff_mf_g <- if (is.null(min_diff_mf)) NULL else resolve_per_group(min_diff_mf, group_ids_chr)

  # Sex targets are soft, so a pool with too few of one sex would otherwise
  # miss them without any message.
  needed <- c(
    M = sum(resolve_per_group(target_male, group_ids_chr)),
    F = sum(resolve_per_group(target_female, group_ids_chr))
  )
  available <- c(M = sum(sex == "M"), F = sum(sex == "F"))
  for (s in names(needed)[needed > available]) {
    warning(sprintf(
      "Sex-ratio targets need %g '%s' across all groups but only %d are available; some groups will fall short.",
      needed[[s]], s, available[[s]]
    ), call. = FALSE)
  }

  max_diff_mf_g <- if (is.null(max_diff_mf)) NULL else resolve_per_group(max_diff_mf, group_ids_chr)
  hard_constrained <- !is.null(capacity_g) || !is.null(min_diff_mf_g) || !is.null(max_diff_mf_g) || !is.null(eligible_groups)

  if (length(must_allocate) > 0 && allow_unallocated) {
    max_placeable <- if (!is.null(capacity_g)) sum(capacity_g) else length(ids)
    if (length(must_allocate) > max_placeable) {
      stop(sprintf(
        "`must_allocate` requires %d placements but `capacity` allows at most %d.",
        length(must_allocate), max_placeable
      ), call. = FALSE)
    }
  }

  assignment <- if (!is.null(initial_assignment)) {
    validate_initial_assignment(
      initial_assignment, ids, n_groups, allow_unallocated, sex,
      capacity_g, min_diff_mf_g, max_diff_mf_g, eligible_groups, must_allocate
    )
  } else if (hard_constrained) {
    init_assignment_constrained(
      ids, n_groups, allow_unallocated, sex,
      capacity_g, min_diff_mf_g, max_diff_mf_g, eligible_groups, must_allocate
    )
  } else {
    init_assignment(ids, n_groups, allow_unallocated, must_allocate)
  }

  cost <- function(a) {
    energy_function(
      assignment = a, grm = grm, sex = sex, group_ids = group_seq,
      target_n = target_n, target_male = target_male, target_female = target_female,
      institution = institution, group_institution = group_institution,
      transfer_cost = transfer_cost, skew = skew,
      relatedness_pairs = relatedness_pairs, cohesion_sex = cohesion_sex,
      weights = weights,
      validate = FALSE # already validated above; see energy_function(validate=)
    )
  }

  # One individual can change group only when everyone must stay placed and
  # there is spare room. Otherwise the move is never proposed and no random
  # number is drawn for it.
  can_relocate <- !allow_unallocated && n_groups > 1 &&
    (is.null(capacity_g) || sum(capacity_g) > length(ids))

  current <- cost(assignment)
  best_assignment <- assignment
  best <- current
  trace <- numeric(n_iter)
  temp <- init_temp

  for (i in seq_len(n_iter)) {
    proposal <- if (can_relocate && stats::runif(1) < 0.2) {
      propose_relocation(
        assignment, n_groups, sex,
        capacity_g, min_diff_mf_g, max_diff_mf_g, eligible_groups
      )
    } else if (hard_constrained) {
      propose_move_constrained(
        assignment, n_groups, allow_unallocated, sex,
        capacity_g, min_diff_mf_g, max_diff_mf_g, eligible_groups
      )
    } else {
      propose_move(assignment, n_groups, allow_unallocated)
    }

    if (!is.null(proposal) && length(must_allocate) > 0 && anyNA(proposal[must_allocate])) {
      proposal <- NULL # rejected: would move a must-allocate individual to the bench
    }

    if (!is.null(proposal)) {
      proposed_cost <- cost(proposal)
      delta <- proposed_cost$energy - current$energy
      if (delta < 0 || stats::runif(1) < exp(-delta / temp)) {
        assignment <- proposal
        current <- proposed_cost
        if (current$energy < best$energy) {
          best <- current
          best_assignment <- assignment
        }
      }
    }

    trace[i] <- best$energy
    temp <- temp * cooling_rate
  }

  list(
    assignment = best_assignment,
    energy = best$energy,
    components = best$components,
    trace = trace
  )
}

#' Run [allocate_groups()] from multiple random starts, keep the best
#'
#' Simulated annealing is not guaranteed to find the global optimum from a
#' single run. We recommend independent restarts with different seeds and taking the
#' best result for this class of problem .
#'
#' @inheritParams allocate_groups
#' @param n_restarts Number of independent runs.
#' @param seeds Optional integer vector of length `n_restarts`. Defaults to
#'   `seq_len(n_restarts)` for reproducibility without having to specify seeds.
#' @param ... Passed on to [allocate_groups()].
#'
#' @return The single best result from [allocate_groups()] (lowest `energy`),
#'   with an added `$all_energies` element (numeric vector, one per restart)
#'   for inspecting how much restarts varied.
#' @param n_cores Number of restarts to run concurrently (default `1`). Each restart is a fully
#'   independent search seeded from `seeds[i]` (see [allocate_groups()]'s own
#'   `if (!is.null(seed)) set.seed(seed)`), so restarts share no RNG state and
#'   running them across processes changes nothing about the result -- only
#'   the wall-clock time. Implemented via `parallel::mclapply()` (forking,
#'   base R, no extra dependency), so on Windows the restarts run
#'   serially. Capped internally
#'   at `n_restarts`.
#' @param progress Whether to show a progress bar that advances as restarts
#'   finish. Defaults to `interactive()`, so scripts and rendered documents
#'   stay silent. With `n_cores > 1` the restarts run in batches of `n_cores`
#'   and the bar moves after each batch, so it shows nothing within a batch.
#'   It never changes the result.
#' @export
#' @examples
#' set.seed(1)
#' sim <- simulate_candidates(n = 20, n_groups = 4)
#' sim$sex[] <- rep(c("M", "F"), times = c(8, 12)) # enough for 2 + 3 per group
#' result <- allocate_groups_multistart(
#'   grm = sim$grm, sex = sim$sex,
#'   n_groups = 4, target_n = 5, target_male = 2, target_female = 3,
#'   n_iter = 500, n_restarts = 3
#' )
#' result$all_energies
#'
#' # Same result, restarts spread across up to 3 processes:
#' result_parallel <- allocate_groups_multistart(
#'   grm = sim$grm, sex = sim$sex,
#'   n_groups = 4, target_n = 5, target_male = 2, target_female = 3,
#'   n_iter = 500, n_restarts = 3, n_cores = 3
#' )
#' identical(result$all_energies, result_parallel$all_energies)
allocate_groups_multistart <- function(grm, sex, n_groups, target_n, target_male, target_female,
                                        ..., n_restarts = 5, seeds = NULL, n_cores = 1,
                                        progress = interactive()) {
  if (is.null(seeds)) seeds <- seq_len(n_restarts)
  stopifnot(length(seeds) == n_restarts)

  run_one <- function(s) {
    allocate_groups(
      grm = grm, sex = sex, n_groups = n_groups,
      target_n = target_n, target_male = target_male, target_female = target_female,
      ..., seed = s
    )
  }

  # mclapply() errors on Windows when mc.cores > 1, so run serially there.
  n_workers <- if (n_cores > 1 && .Platform$OS.type != "windows") min(n_cores, n_restarts) else 1

  # Restarts are independent, so running them in batches of `n_workers` gives
  # the same results as one big call; batches only give the progress bar
  # somewhere to update.
  pb <- if (progress) utils::txtProgressBar(min = 0, max = n_restarts, style = 3)
  if (!is.null(pb)) on.exit(close(pb), add = TRUE)

  runs <- vector("list", n_restarts)
  done <- 0
  for (idx in split(seq_len(n_restarts), ceiling(seq_len(n_restarts) / n_workers))) {
    runs[idx] <- if (n_workers > 1) {
      parallel::mclapply(seeds[idx], run_one, mc.cores = length(idx))
    } else {
      lapply(seeds[idx], run_one)
    }
    done <- done + length(idx)
    if (!is.null(pb)) utils::setTxtProgressBar(pb, done)
  }

  energies <- vapply(runs, function(r) r$energy, numeric(1))
  best <- runs[[which.min(energies)]]
  best$all_energies <- energies
  best
}

#' Check a user-supplied warm start is usable and hard-constraint-valid
#'
#' The search can only move between valid states, so an invalid warm start
#' would leave groups permanently broken. Rejecting it up front, with the
#' specific reason, beats silently annealing from an unreachable position.
#' @keywords internal
validate_initial_assignment <- function(initial_assignment, ids, n_groups, allow_unallocated, sex,
                                         capacity_g, min_diff_mf_g, max_diff_mf_g, eligible_groups,
                                         must_allocate = character(0)) {
  if (is.null(names(initial_assignment)) || !all(ids %in% names(initial_assignment))) {
    stop(
      "`initial_assignment` must be named with (at least) every id in `grm`.",
      call. = FALSE
    )
  }
  a <- initial_assignment[ids]
  storage.mode(a) <- "integer"

  if (!allow_unallocated && anyNA(a)) {
    stop(
      "`initial_assignment` leaves individuals unallocated but `allow_unallocated` is FALSE.",
      call. = FALSE
    )
  }
  if (length(must_allocate) > 0) {
    benched_must <- must_allocate[is.na(a[must_allocate])]
    if (length(benched_must) > 0) {
      stop(sprintf(
        "`initial_assignment` leaves %d must-allocate individual(s) unallocated: %s%s",
        length(benched_must),
        paste(utils::head(benched_must, 10), collapse = ", "),
        if (length(benched_must) > 10) ", ..." else ""
      ), call. = FALSE)
    }
  }
  placed <- a[!is.na(a)]
  if (length(placed) > 0 && (min(placed) < 1 || max(placed) > n_groups)) {
    stop(
      sprintf("`initial_assignment` has group labels outside 1..%d.", n_groups),
      call. = FALSE
    )
  }

  bad_eligibility <- names(placed)[!vapply(
    names(placed), function(id) is_eligible(id, a[[id]], eligible_groups), logical(1)
  )]
  if (length(bad_eligibility) > 0) {
    stop(sprintf(
      "`initial_assignment` places %d individual(s) in a group they are not eligible for (%s%s).",
      length(bad_eligibility),
      paste(utils::head(bad_eligibility, 10), collapse = ", "),
      if (length(bad_eligibility) > 10) ", ..." else ""
    ), call. = FALSE)
  }

  invalid <- Filter(function(g) {
    members <- ids[!is.na(a) & a == g]
    !group_valid(members, as.character(g), sex, capacity_g, min_diff_mf_g, max_diff_mf_g)
  }, seq_len(n_groups))
  if (length(invalid) > 0) {
    stop(sprintf(
      "`initial_assignment` violates capacity or min_diff_mf/max_diff_mf in group(s): %s.",
      paste(invalid, collapse = ", ")
    ), call. = FALSE)
  }

  a
}

#' @keywords internal
init_assignment <- function(ids, n_groups, allow_unallocated, must_allocate = character(0)) {
  n <- length(ids)
  # must-allocate ids first, so they fall in the placed (non-NA) prefix below
  ordered_ids <- c(sample(must_allocate), sample(setdiff(ids, must_allocate)))
  if (allow_unallocated) {
    # leftover individuals beyond an even split start unallocated, but never
    # a must-allocate one
    per_group <- n %/% n_groups
    n_placed <- min(n, max(per_group * n_groups, length(must_allocate)))
  } else {
    n_placed <- n
  }
  labels <- rep(NA_integer_, n)
  labels[seq_len(n_placed)] <- sample(rep(seq_len(n_groups), length.out = n_placed))
  stats::setNames(labels, ordered_ids)[ids]
}

#' @keywords internal
propose_move <- function(assignment, n_groups, allow_unallocated) {
  ids <- names(assignment)
  i <- sample(ids, 1)

  if (allow_unallocated && stats::runif(1) < 0.2) {
    # toggle one individual between its group and the unallocated pool
    if (is.na(assignment[i])) {
      assignment[i] <- sample.int(n_groups, 1)
    } else {
      assignment[i] <- NA
    }
    return(assignment)
  }

  j <- sample(setdiff(ids, i), 1)
  tmp <- assignment[i]
  assignment[i] <- assignment[j]
  assignment[j] <- tmp
  assignment
}

#' Propose moving one individual to a different group
#'
#' Used only when every candidate must be placed and there is spare room.
#' Returns NULL if the move would break eligibility, capacity, or
#' min_diff_mf/max_diff_mf in either affected group.
#' @keywords internal
propose_relocation <- function(assignment, n_groups, sex,
                               capacity_g, min_diff_mf_g, max_diff_mf_g, eligible_groups) {
  i <- sample.int(length(assignment), 1)
  from <- assignment[[i]]
  others <- seq_len(n_groups)[-from]
  to <- others[sample.int(length(others), 1)]
  if (!is_eligible(names(assignment)[i], to, eligible_groups)) {
    return(NULL)
  }

  trial <- assignment
  trial[i] <- to
  for (g in c(from, to)) {
    members <- names(trial)[!is.na(trial) & trial == g]
    if (!group_valid(members, as.character(g), sex, capacity_g, min_diff_mf_g, max_diff_mf_g)) {
      return(NULL)
    }
  }
  trial
}

#' Is a single group's membership valid under the configured hard constraints?
#' @keywords internal
group_valid <- function(members, group_chr, sex, capacity_g, min_diff_mf_g, max_diff_mf_g) {
  if (!is.null(capacity_g) && length(members) > capacity_g[[group_chr]]) {
    return(FALSE)
  }
  if (!is.null(min_diff_mf_g) || !is.null(max_diff_mf_g)) {
    diff_mf <- sum(sex[members] == "M") - sum(sex[members] == "F")
    if (!is.null(min_diff_mf_g) && diff_mf < min_diff_mf_g[[group_chr]]) {
      return(FALSE)
    }
    if (!is.null(max_diff_mf_g) && diff_mf > max_diff_mf_g[[group_chr]]) {
      return(FALSE)
    }
  }
  TRUE
}

#' Is `id` allowed in `group` under `eligible_groups`?
#' @keywords internal
is_eligible <- function(id, group, eligible_groups) {
  if (is.null(eligible_groups)) {
    return(TRUE)
  }
  allowed <- eligible_groups[[id]]
  if (is.null(allowed)) {
    return(TRUE)
  }
  group %in% allowed
}

#' Constrained initial assignment: random placement respecting eligibility
#' and hard capacity, then a best-effort local-search repair pass for
#' min_diff_mf/max_diff_mf. See [allocate_groups()] Details for why the
#' initial state must already be valid.
#' @keywords internal
init_assignment_constrained <- function(ids, n_groups, allow_unallocated, sex,
                                         capacity_g, min_diff_mf_g, max_diff_mf_g, eligible_groups,
                                         must_allocate = character(0),
                                         max_repair_attempts = 20000) {
  group_seq <- seq_len(n_groups)
  cap <- if (is.null(capacity_g)) stats::setNames(rep(Inf, n_groups), as.character(group_seq)) else capacity_g

  assignment <- stats::setNames(rep(NA_integer_, length(ids)), ids)
  count_in_group <- stats::setNames(rep(0L, n_groups), as.character(group_seq))
  unplaced <- character(0)

  # must-allocate individuals placed first, so they claim capacity before the
  # optional pool can crowd them onto the bench
  for (id in c(sample(must_allocate), sample(setdiff(ids, must_allocate)))) {
    allowed <- if (is.null(eligible_groups) || is.null(eligible_groups[[id]])) group_seq else eligible_groups[[id]]
    allowed <- allowed[count_in_group[as.character(allowed)] < cap[as.character(allowed)]]
    if (length(allowed) == 0) {
      unplaced <- c(unplaced, id)
      next
    }
    g <- if (length(allowed) == 1) allowed else sample(allowed, 1)
    assignment[id] <- g
    count_in_group[as.character(g)] <- count_in_group[as.character(g)] + 1L
  }

  benched_must <- intersect(unplaced, must_allocate)
  if (length(benched_must) > 0) {
    stop(sprintf(
      "allocate_groups(): %d must-allocate individual(s) have no eligible group with remaining capacity (%s%s). Check `capacity`/`eligible_groups` against `must_allocate`.",
      length(benched_must),
      paste(utils::head(benched_must, 10), collapse = ", "),
      if (length(benched_must) > 10) ", ..." else ""
    ), call. = FALSE)
  }

  if (length(unplaced) > 0 && !allow_unallocated) {
    stop(sprintf(
      "allocate_groups(): could not place %d individual(s) into any eligible group with remaining capacity (%s%s). Set allow_unallocated = TRUE, or check eligible_groups/capacity for a feasible configuration.",
      length(unplaced),
      paste(utils::head(unplaced, 10), collapse = ", "),
      if (length(unplaced) > 10) ", ..." else ""
    ), call. = FALSE)
  }

  if (is.null(min_diff_mf_g) && is.null(max_diff_mf_g)) {
    return(assignment)
  }

  n_violations <- function(a) {
    sum(!vapply(group_seq, function(g) {
      members <- names(a)[!is.na(a) & a == g]
      group_valid(members, as.character(g), sex, capacity_g, min_diff_mf_g, max_diff_mf_g)
    }, logical(1)))
  }

  # Repair is guided by total violation *magnitude*, not the count of
  # offending groups. Counting groups deadlocks: the greedy pass pushes most
  # groups to sit exactly on their bound, and then the only swap that could
  # rescue a badly-skewed group is one that tips a boundary group over,
  # raising the count and so being rejected. Scoring how far out of bounds
  # every group is makes that trade visible as the improvement it is
  # (e.g. 16 over + 4 within -> 14 over + 6 over is a net gain of 1).
  violation_magnitude <- function(a) {
    sum(vapply(group_seq, function(g) {
      g_chr <- as.character(g)
      members <- names(a)[!is.na(a) & a == g]
      excess <- 0
      if (!is.null(capacity_g)) {
        excess <- excess + max(0, length(members) - capacity_g[[g_chr]])
      }
      diff_mf <- sum(sex[members] == "M") - sum(sex[members] == "F")
      if (!is.null(min_diff_mf_g)) excess <- excess + max(0, min_diff_mf_g[[g_chr]] - diff_mf)
      if (!is.null(max_diff_mf_g)) excess <- excess + max(0, diff_mf - max_diff_mf_g[[g_chr]])
      excess
    }, numeric(1)))
  }

  placed_ids <- ids[!is.na(assignment)]
  unplaced_ids <- ids[is.na(assignment)]
  v <- violation_magnitude(assignment)
  attempt <- 0L
  while (v > 0 && attempt < max_repair_attempts && length(placed_ids) >= 2) {
    attempt <- attempt + 1L
    i <- sample(placed_ids, 1)

    # Two move types. A placed<->placed swap redistributes sexes between
    # groups; a placed<->unplaced exchange draws on the surplus pool, which is
    # the only way to fix a group when every other group is already balanced
    # and the individuals of the needed sex are sitting unallocated.
    use_bench <- length(unplaced_ids) > 0 && stats::runif(1) < 0.5
    trial <- assignment
    if (use_bench) {
      if (i %in% must_allocate) next # benching a must-allocate individual is not a legal repair
      u <- if (length(unplaced_ids) == 1) unplaced_ids else sample(unplaced_ids, 1)
      gi <- assignment[[i]]
      if (!is_eligible(u, gi, eligible_groups)) next
      trial[u] <- gi
      trial[i] <- NA_integer_
    } else {
      j <- sample(setdiff(placed_ids, i), 1)
      gi <- assignment[[i]]
      gj <- assignment[[j]]
      if (gi == gj) next
      if (!is_eligible(i, gj, eligible_groups) || !is_eligible(j, gi, eligible_groups)) next
      trial[i] <- gj
      trial[j] <- gi
    }

    v_trial <- violation_magnitude(trial)
    if (v_trial <= v) {
      assignment <- trial
      if (use_bench) {
        placed_ids <- ids[!is.na(assignment)]
        unplaced_ids <- ids[is.na(assignment)]
      }
      v <- v_trial
    }
  }

  n_bad <- n_violations(assignment)
  if (n_bad > 0) {
    warning(sprintf(
      "allocate_groups(): initial assignment still has %d group(s) violating min_diff_mf/max_diff_mf after %d repair attempts (total excess %g). Search can only ever move between hard-constraint-valid states, so these group(s) may never become fully valid -- consider loosening the bounds. See allocate_groups() Details.",
      n_bad, max_repair_attempts, v
    ), call. = FALSE)
  }

  assignment
}

#' Propose a hard-constraint-respecting move: reject (return NULL) rather
#' than produce a proposal that violates eligibility, capacity, or
#' min_diff_mf/max_diff_mf in either affected group.
#' @keywords internal
propose_move_constrained <- function(assignment, n_groups, allow_unallocated, sex,
                                      capacity_g, min_diff_mf_g, max_diff_mf_g, eligible_groups) {
  ids <- names(assignment)
  i <- sample(ids, 1)

  if (allow_unallocated && stats::runif(1) < 0.2) {
    if (is.na(assignment[i])) {
      candidates <- if (is.null(eligible_groups) || is.null(eligible_groups[[i]])) seq_len(n_groups) else eligible_groups[[i]]
      if (length(candidates) == 0) {
        return(NULL)
      }
      g <- if (length(candidates) == 1) candidates else sample(candidates, 1)
      trial <- assignment
      trial[i] <- g
      members <- names(trial)[!is.na(trial) & trial == g]
      if (!group_valid(members, as.character(g), sex, capacity_g, min_diff_mf_g, max_diff_mf_g)) {
        return(NULL)
      }
      return(trial)
    }
    g_old <- assignment[[i]]
    trial <- assignment
    trial[i] <- NA
    members <- names(trial)[!is.na(trial) & trial == g_old]
    if (!group_valid(members, as.character(g_old), sex, capacity_g, min_diff_mf_g, max_diff_mf_g)) {
      return(NULL)
    }
    return(trial)
  }

  # Placed <-> bench EXCHANGE, holding group size fixed.
  #
  # Without this the search cannot draw on the surplus pool at all once every
  # group sits at capacity: the add-toggle above needs a group that is UNDER
  # capacity, so a benched individual could otherwise only enter via a
  # two-step uphill detour (remove one, then add one) — and exact
  # min_diff_mf/max_diff_mf bounds forbid the intermediate state outright, so
  # the detour is not merely slow but impossible. init_assignment_constrained()'s
  # repair pass has always carried this move for exactly the same reason.
  #
  # It is also the ONLY move that exists when n_groups == 1, because the
  # placed<->placed swap below needs two DIFFERENT groups to exchange between
  # (it returns NULL when gi == gj). Before this branch existed, a
  # single-group hard-constrained run had an empty neighbourhood and returned
  # its random initial assignment unchanged — silently, since nothing errors.
  unplaced <- ids[is.na(assignment)]
  if (allow_unallocated && length(unplaced) > 0 && stats::runif(1) < 0.5) {
    if (is.na(assignment[i])) {
      return(NULL)
    }
    u <- if (length(unplaced) == 1) unplaced else sample(unplaced, 1)
    gi <- assignment[[i]]
    if (!is_eligible(u, gi, eligible_groups)) {
      return(NULL)
    }
    trial <- assignment
    trial[u] <- gi
    trial[i] <- NA_integer_
    members <- names(trial)[!is.na(trial) & trial == gi]
    if (!group_valid(members, as.character(gi), sex, capacity_g, min_diff_mf_g, max_diff_mf_g)) {
      return(NULL)
    }
    return(trial)
  }

  others <- setdiff(ids[!is.na(assignment)], i)
  if (length(others) == 0) {
    return(NULL)
  }
  j <- sample(others, 1)
  gi <- assignment[[i]]
  gj <- assignment[[j]]
  if (is.na(gi) || gi == gj) {
    return(NULL)
  }
  if (!is_eligible(i, gj, eligible_groups) || !is_eligible(j, gi, eligible_groups)) {
    return(NULL)
  }

  trial <- assignment
  trial[i] <- gj
  trial[j] <- gi

  members_i <- names(trial)[!is.na(trial) & trial == gj]
  members_j <- names(trial)[!is.na(trial) & trial == gi]
  if (!group_valid(members_i, as.character(gj), sex, capacity_g, min_diff_mf_g, max_diff_mf_g) ||
    !group_valid(members_j, as.character(gi), sex, capacity_g, min_diff_mf_g, max_diff_mf_g)) {
    return(NULL)
  }

  trial
}
