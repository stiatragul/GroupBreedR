#' Score and place surplus females into established breeding groups
#'
#' Answers a different question from [allocate_groups()], and one that comes up
#' constantly in practice: the males are already in their tanks holding nest
#' sites, some females are already placed, and you have leftover females to
#' distribute. Where should each one go?
#'
#' This is deliberately *not* a re-run of [allocate_groups()]. Three things
#' make it an easier problem, and the easier problem is worth solving
#' directly:
#'
#' * **The male roster is fixed.** Males set up and defend nest sites, so in a
#'   real facility they are not moved once established. That turns group
#'   composition from a free variable into a constant.
#' * **Female-female pairs do not count.** Under the default
#'   `relatedness_pairs = "cross_sex"` scoring (two females cannot produce
#'   offspring together), a female's genomic contribution to a group depends
#'   *only* on that group's males. So placing one female does not change what
#'   any other female is worth anywhere — the search does not have to consider
#'   them jointly the way [allocate_groups()]'s swap moves do.
#' * **Waves are invisible to the genetics.** Where females are introduced in
#'   batches and removed after laying — Taronga Zoo's SCF model, where ~8
#'   resident males meet ~10 females at a time but many more across a season —
#'   every resident male still meets every female, because no male leaves. The
#'   season's realised male-female pair set is exactly the full cross product
#'   of the group's roster, so scoring the accumulated roster as one flat set
#'   is correct and no temporal model is needed. What waves *do* change is
#'   capacity: see `capacity_female`, which is a season-throughput cap, not a
#'   concurrent-occupancy one.
#'
#' # What the score means
#'
#' `marginal` is the change in the group's mean cross-sex relatedness if this
#' female joins it — the quantity [energy_function()] would actually add to
#' its relatedness term. It is the number to rank on. Because
#' [energy_function()] divides by `n_male * n_female`, a group's existing size
#' and sex split change how much energy a given amount of kinship converts
#' into, so ranking on raw kinship alone mis-orders groups against each other.
#'
#' `mean_relatedness` is that female's plain mean relatedness to the group's
#' males. It does not drive the ranking, but it is the interpretable number:
#' on an EMIBD9-style scale 0 is unrelated, 0.125 half-sibs, 0.25 full-sibs.
#' Report it; rank on `marginal`.
#'
# # Why kinship alone is not the objective
#'
#' Minimizing relatedness *by itself* does not spread females out — it
#' concentrates them. Because a group's relatedness is a mean over its
#' male-female pairs, a group with no females contributes exactly zero, so
#' emptying groups is rewarded: on a 13-group test this packed 7 groups to
#' capacity and left 6 completely empty. That is the same artefact that makes
#' single-sex groups score 0 in [energy_function()], and it is biologically
#' backwards — crowding depresses reproductive success, and an empty tank is a
#' wasted breeding opportunity, not a good outcome.
#'
#' So the objective is relatedness **plus** a squared penalty on deviation
#' from `target_female`, exactly mirroring how [energy_function()]'s sex-ratio
#' term works. `w_spread` sets the trade-off.
#'
#' # Choosing w_spread
#'
#' The concentrating behaviour above is a defect *only* when you want females
#' spread out. Turned down deliberately it answers a different and legitimate
#' question: **how few groups could hold these animals, and which groupings
#' are genetically best if we consolidate?** A facility deciding how many
#' tanks to commission, or how many to run this season, can sweep `w_spread`
#' from 1 down to 0 and read the trade-off between number of groups used and
#' the relatedness that results.
#'
#' Two honest limits on that use. First, this function holds the **male roster
#' fixed**, so it can only consolidate females — the number of groups you
#' actually need is set by where the males go, which is [allocate_groups()]'s
#' problem, not this one. Second, the group count that falls out at
#' `w_spread = 0` is a by-product of capacity and kinship, not the answer to
#' an explicit "minimize group count" objective; with `capacity_female` set it
#' lands near `ceiling(n_females / capacity_female)`, and the informative part
#' is *which* females share a group, not the count itself.
#'
#' Do not read a `w_spread = 0` relatedness total as "better" than a
#' `w_spread = 1` one. Groups with no females score exactly 0, so emptying
#' groups lowers the total arithmetically — the two numbers are on different
#' effective scales, the same way summed per-group relatedness is not
#' comparable across allocations with different group counts.
#'
#' # How the assignment is chosen
#'
#' Greedy (repeatedly take the cheapest available female-group pairing on
#' relatedness *plus* spread, respecting capacity, recomputing after each
#' placement), then a pairwise-swap improvement pass until no swap lowers the
#' total. The two stages split the problem cleanly: swapping two already-placed
#' females between groups leaves every group's *count* unchanged, so the spread
#' penalty is invariant under swaps and the refinement pass optimizes purely on
#' kinship. Greedy therefore decides *how many* females each group gets; swaps
#' decide *which*.
#'
#' This is a heuristic, not a proven optimum. Exactly optimal placement *is*
#' available once the per-group counts are fixed — the denominators become
#' constants, the objective becomes linear, and it reduces to a linear
#' assignment problem — so if you supply counts you trust, the swap pass alone
#' is solving that problem approximately and converges within a few rounds at
#' realistic sizes (tens of females, tens of groups).
#'
#' @param grm Symmetric, ID-named genomic relationship matrix covering at
#'   least every male, every already-placed female, and every surplus female.
#' @param males Named vector mapping resident male ID -> group. Names are IDs,
#'   values are group labels. Alternatively pass an [allocate_groups()] result
#'   to `allocation` and let this be derived.
#' @param females Character vector of surplus female IDs to place.
#' @param placed_females Optional named vector mapping already-placed female
#'   ID -> group. These are not moved; they count toward each group's current
#'   relatedness and toward `capacity_female`. Default `NULL` (no females
#'   placed yet).
#' @param capacity_female Optional per-group cap on the *total* number of
#'   females (already-placed plus newly assigned). Scalar for a uniform cap,
#'   or a named vector per group. Under wave introduction this is a season
#'   throughput cap, not a concurrent-occupancy one — see Details. `NULL`
#'   (default) means uncapped, in which case every surplus female is placed.
#' @param target_female Per-group target number of females (already-placed
#'   plus newly assigned) that the spread penalty pulls toward. Scalar, or a
#'   named vector per group. Defaults to an even spread of all females across
#'   all groups with resident males — the right default when crowding
#'   depresses reproductive success, which is the usual case. Set it per-group
#'   when groups differ in the female load they can support.
#' @param w_spread Weight on the squared deviation from `target_female`,
#'   relative to relatedness. Any non-negative number; default `1`. Note the
#'   two terms are on very different scales: a squared count deviation is
#'   order 1 while relatedness marginals are order 0.01, so the default
#'   strongly prioritizes even spread and uses kinship to break ties among
#'   near-equally-balanced options. That matches the biology (a crowded or
#'   empty tank costs more than a slightly worse pairing) but it *is* a value
#'   judgement. The useful exploration range is roughly `0` to `1` — much
#'   above 1 the spread penalty dominates so completely that kinship stops
#'   mattering. See "Choosing w_spread" below for what the low end is good
#'   for.
#' @param allocation Optional [allocate_groups()] result to derive `males`
#'   and `placed_females` from, instead of supplying them directly. Requires
#'   `sex` so the assignment can be split by sex.
#' @param sex Named sex vector (`"M"`/`"F"`), required only when `allocation`
#'   is supplied.
#' @param validate Whether to check `grm` symmetry. `FALSE` skips an
#'   `O(N^2)` check when you have already validated it.
#'
#' @return A list with:
#'   \describe{
#'     \item{`scores`}{Data frame, one row per female-group combination:
#'       `female`, `group`, `n_male`, `mean_relatedness`, `marginal`, `rank`
#'       (1 = best group for that female). The full matrix, so a curator can
#'       see the trade-offs and override rather than being handed one answer.}
#'     \item{`assignment`}{Named character vector, female -> group. `NA` for
#'       any female that could not be placed within `capacity_female`.}
#'     \item{`summary`}{Data frame, one row per group: `n_male`,
#'       `n_female_before`, `n_female_added`, `n_female_after`,
#'       `mean_relatedness_before`, `mean_relatedness_after`.}
#'     \item{`unplaced`}{Character vector of females left unassigned.}
#'   }
#'
#' @seealso [allocate_groups()] for the full allocation problem, where group
#'   membership of both sexes is free.
#'
#' @examples
#' sim <- simulate_candidates(n = 40, n_groups = 4, seed = 1)
#' males <- names(sim$sex)[sim$sex == "M"]
#' females <- names(sim$sex)[sim$sex == "F"]
#' # Four groups, males already resident.
#' male_groups <- stats::setNames(
#'   rep(paste0("T", 1:4), length.out = length(males)), males
#' )
#' res <- place_surplus_females(sim$grm, males = male_groups, females = females)
#' head(res$scores)
#' res$summary
#'
#' @export
place_surplus_females <- function(grm,
                                  males = NULL,
                                  females,
                                  placed_females = NULL,
                                  capacity_female = NULL,
                                  target_female = NULL,
                                  w_spread = 1,
                                  allocation = NULL,
                                  sex = NULL,
                                  validate = TRUE) {
  if (validate) {
    validate_grm(grm)
  }

  if (!is.null(allocation)) {
    if (is.null(sex)) {
      stop(
        "`sex` is required when deriving the male roster from `allocation`: ",
        "the allocation records group membership but not sex.",
        call. = FALSE
      )
    }
    derived <- allocation_rosters(allocation, sex)
    if (is.null(males)) males <- derived$males
    if (is.null(placed_females)) placed_females <- derived$females
  }

  if (is.null(males)) {
    stop("Supply `males` (id -> group) or an `allocation` plus `sex`.", call. = FALSE)
  }
  if (is.null(names(males)) || anyNA(names(males))) {
    stop("`males` must be a named vector: names are male IDs, values are group labels.", call. = FALSE)
  }
  if (!is.character(females) || length(females) == 0) {
    stop("`females` must be a non-empty character vector of individual IDs.", call. = FALSE)
  }

  males <- males[!is.na(males)]
  male_ids <- names(males)
  male_group <- as.character(males)

  placed_ids <- character(0)
  placed_group <- character(0)
  if (!is.null(placed_females)) {
    placed_females <- placed_females[!is.na(placed_females)]
    if (length(placed_females) > 0) {
      if (is.null(names(placed_females))) {
        stop("`placed_females` must be a named vector: names are female IDs, values are group labels.", call. = FALSE)
      }
      placed_ids <- names(placed_females)
      placed_group <- as.character(placed_females)
    }
  }

  overlap <- intersect(females, c(male_ids, placed_ids))
  if (length(overlap) > 0) {
    stop(
      sprintf(
        "%d individual(s) appear both as surplus females and as already-placed individuals: %s.",
        length(overlap), paste(utils::head(overlap, 5), collapse = ", ")
      ),
      call. = FALSE
    )
  }

  missing_ids <- setdiff(c(male_ids, placed_ids, females), rownames(grm))
  if (length(missing_ids) > 0) {
    stop(
      sprintf(
        "%d individual(s) are not in `grm`: %s.",
        length(missing_ids), paste(utils::head(missing_ids, 5), collapse = ", ")
      ),
      call. = FALSE
    )
  }

  groups <- sort(unique(male_group))
  if (length(setdiff(placed_group, groups)) > 0) {
    stop(
      "`placed_females` references group(s) with no resident males: ",
      paste(setdiff(placed_group, groups), collapse = ", "),
      ". A group with no males contributes no cross-sex pairs and cannot be scored.",
      call. = FALSE
    )
  }

  males_by_group <- split(male_ids, factor(male_group, levels = groups))
  females_by_group <- if (length(placed_ids) > 0) {
    split(placed_ids, factor(placed_group, levels = groups))
  } else {
    stats::setNames(vector("list", length(groups)), groups)
  }
  females_by_group <- lapply(females_by_group, function(x) if (is.null(x)) character(0) else x)

  cap <- resolve_female_capacity(capacity_female, groups)

  # Spread target. Default: every group with males takes an equal share of all
  # females (already-placed plus surplus). See Details for why an unweighted
  # kinship objective must not be used on its own here.
  n_total_female <- length(placed_ids) + length(females)
  target <- if (is.null(target_female)) {
    stats::setNames(rep(n_total_female / length(groups), length(groups)), groups)
  } else {
    resolve_female_capacity(target_female, groups)
  }
  if (!is.numeric(w_spread) || length(w_spread) != 1 || is.na(w_spread) || w_spread < 0) {
    stop("`w_spread` must be a single non-negative number.", call. = FALSE)
  }

  # Per-group running state. `kin_sum` is the summed male-female relatedness
  # in the group; the group's mean (what energy_function() uses) is
  # kin_sum / (n_male * n_female).
  n_male <- vapply(males_by_group, length, integer(1))
  n_female <- vapply(females_by_group, length, integer(1))
  kin_sum <- vapply(groups, function(g) {
    m <- males_by_group[[g]]
    f <- females_by_group[[g]]
    if (length(m) == 0 || length(f) == 0) 0 else sum(grm[m, f, drop = FALSE])
  }, numeric(1))

  mean_before <- ifelse(n_male * n_female > 0, kin_sum / (n_male * n_female), 0)

  # Female x group summed kinship to that group's males. This is the only
  # O(F * M) work and it is done once -- every marginal below is arithmetic
  # on top of it.
  kin_to_group <- matrix(
    0, nrow = length(females), ncol = length(groups),
    dimnames = list(females, groups)
  )
  for (g in groups) {
    m <- males_by_group[[g]]
    if (length(m) > 0) {
      kin_to_group[, g] <- rowSums(grm[females, m, drop = FALSE])
    }
  }

  marginal_of <- function(f_idx, g, nf) {
    nm <- n_male[[g]]
    if (nm == 0) return(NA_real_)
    new_mean <- (kin_sum[[g]] + kin_to_group[f_idx, g]) / (nm * (nf + 1))
    old_mean <- if (nf > 0) kin_sum[[g]] / (nm * nf) else 0
    new_mean - old_mean
  }

  # --- Score matrix, reported against the state the caller handed us --------
  score_rows <- expand.grid(
    female = females, group = groups,
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
  score_rows$n_male <- n_male[score_rows$group]
  score_rows$mean_relatedness <- ifelse(
    score_rows$n_male > 0,
    kin_to_group[cbind(score_rows$female, score_rows$group)] / score_rows$n_male,
    NA_real_
  )
  score_rows$marginal <- vapply(
    seq_len(nrow(score_rows)),
    function(i) marginal_of(score_rows$female[i], score_rows$group[i], n_female[[score_rows$group[i]]]),
    numeric(1)
  )
  score_rows$rank <- stats::ave(
    score_rows$marginal, score_rows$female,
    FUN = function(x) rank(x, ties.method = "min", na.last = "keep")
  )
  score_rows <- score_rows[order(score_rows$female, score_rows$rank), ]
  rownames(score_rows) <- NULL

  # --- Greedy placement -----------------------------------------------------
  assignment <- stats::setNames(rep(NA_character_, length(females)), females)
  remaining <- females
  cur_female <- n_female
  cur_kin <- kin_sum

  repeat {
    if (length(remaining) == 0) break
    open <- groups[n_male > 0 & cur_female < cap[groups]]
    if (length(open) == 0) break

    best_cost <- Inf
    best_f <- NA_character_
    best_g <- NA_character_
    for (g in open) {
      nm <- n_male[[g]]
      nf <- cur_female[[g]]
      old_mean <- if (nf > 0) cur_kin[[g]] / (nm * nf) else 0
      # Squared-deviation delta from adding one female:
      # ((nf+1) - t)^2 - (nf - t)^2 = 2*(nf - t) + 1.
      spread_delta <- w_spread * (2 * (nf - target[[g]]) + 1)
      costs <- (cur_kin[[g]] + kin_to_group[remaining, g]) / (nm * (nf + 1)) -
        old_mean + spread_delta
      i <- which.min(costs)
      if (costs[[i]] < best_cost) {
        best_cost <- costs[[i]]
        best_f <- remaining[[i]]
        best_g <- g
      }
    }
    if (is.na(best_f)) break

    assignment[[best_f]] <- best_g
    cur_kin[[best_g]] <- cur_kin[[best_g]] + kin_to_group[best_f, best_g]
    cur_female[[best_g]] <- cur_female[[best_g]] + 1L
    remaining <- setdiff(remaining, best_f)
  }

  # --- Pairwise-swap improvement -------------------------------------------
  total_energy <- function(kin, nf) {
    sum(ifelse(n_male * nf > 0, kin / (n_male * nf), 0))
  }
  placed_now <- names(assignment)[!is.na(assignment)]
  if (length(placed_now) > 1) {
    improved <- TRUE
    rounds <- 0L
    while (improved && rounds < 50L) {
      improved <- FALSE
      rounds <- rounds + 1L
      for (i in seq_along(placed_now)) {
        for (j in seq_along(placed_now)) {
          if (j <= i) next
          fi <- placed_now[[i]]
          fj <- placed_now[[j]]
          gi <- assignment[[fi]]
          gj <- assignment[[fj]]
          if (identical(gi, gj)) next
          before <- total_energy(cur_kin, cur_female)
          trial <- cur_kin
          trial[[gi]] <- trial[[gi]] - kin_to_group[fi, gi] + kin_to_group[fj, gi]
          trial[[gj]] <- trial[[gj]] - kin_to_group[fj, gj] + kin_to_group[fi, gj]
          if (total_energy(trial, cur_female) < before - 1e-12) {
            cur_kin <- trial
            assignment[[fi]] <- gj
            assignment[[fj]] <- gi
            improved <- TRUE
          }
        }
      }
    }
  }

  mean_after <- ifelse(n_male * cur_female > 0, cur_kin / (n_male * cur_female), 0)

  summary_df <- data.frame(
    group = groups,
    n_male = as.integer(n_male[groups]),
    n_female_before = as.integer(n_female[groups]),
    n_female_added = as.integer(cur_female[groups] - n_female[groups]),
    n_female_after = as.integer(cur_female[groups]),
    mean_relatedness_before = unname(mean_before[groups]),
    mean_relatedness_after = unname(mean_after[groups]),
    stringsAsFactors = FALSE
  )
  rownames(summary_df) <- NULL

  unplaced <- names(assignment)[is.na(assignment)]
  if (length(unplaced) > 0) {
    warning(
      sprintf(
        "%d of %d surplus female(s) could not be placed within `capacity_female`: %s%s",
        length(unplaced), length(females),
        paste(utils::head(unplaced, 5), collapse = ", "),
        if (length(unplaced) > 5) ", ..." else ""
      ),
      call. = FALSE
    )
  }

  list(
    scores = score_rows,
    assignment = assignment,
    summary = summary_df,
    unplaced = unplaced
  )
}

#' Split an allocate_groups() result into per-sex id -> group vectors
#' @keywords internal
allocation_rosters <- function(allocation, sex) {
  if (is.null(allocation$assignment)) {
    stop("`allocation` does not look like an allocate_groups() result (no $assignment).", call. = FALSE)
  }
  a <- allocation$assignment
  a <- a[!is.na(a)]
  ids <- names(a)
  s <- sex[ids]
  list(
    males = stats::setNames(as.character(a[s == "M"]), ids[s == "M"]),
    females = stats::setNames(as.character(a[s == "F"]), ids[s == "F"])
  )
}

#' Resolve a scalar-or-per-group female capacity to a named vector
#' @keywords internal
resolve_female_capacity <- function(capacity_female, groups) {
  if (is.null(capacity_female)) {
    return(stats::setNames(rep(Inf, length(groups)), groups))
  }
  if (length(capacity_female) == 1 && is.null(names(capacity_female))) {
    return(stats::setNames(rep(as.numeric(capacity_female), length(groups)), groups))
  }
  if (is.null(names(capacity_female))) {
    if (length(capacity_female) != length(groups)) {
      stop(
        sprintf(
          "`capacity_female` has length %d but there are %d groups; supply a scalar, a named vector, or one value per group.",
          length(capacity_female), length(groups)
        ),
        call. = FALSE
      )
    }
    return(stats::setNames(as.numeric(capacity_female), groups))
  }
  missing_g <- setdiff(groups, names(capacity_female))
  if (length(missing_g) > 0) {
    stop(
      "`capacity_female` is missing entries for group(s): ",
      paste(missing_g, collapse = ", "), ".",
      call. = FALSE
    )
  }
  stats::setNames(as.numeric(capacity_female[groups]), groups)
}
