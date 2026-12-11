#' Composite energy (cost) of a group allocation
#'
#' Computes the weighted cost of an assignment of individuals to \eqn{K}
#' groups. Lower \deqn{E} is better for minimizing relatedness; [allocate_groups()] minimizes it:
#' \deqn{E = w_{rel} \sum_k \bar{g}_k
#'   + w_{sex} \sum_k [(M_k - M_k^*)^2 + (F_k - F_k^*)^2]
#'   + w_{size} \sum_k (N_k - N_k^*)^2
#'   + w_{tr} \sum_i t_i - w_{coh} \sum_k \bar{c}_k}
#' where, for group \eqn{k}:
#' * \eqn{\bar{g}_k} is the mean relatedness among its male-female pairs (or
#'   all pairs, see `relatedness_pairs`), optionally weighted by male `skew`;
#' * \eqn{M_k}, \eqn{F_k} and \eqn{N_k} are its numbers of males, females
#'   and individuals, and \eqn{M_k^*}, \eqn{F_k^*}, \eqn{N_k^*} their
#'   targets (`target_male`, `target_female`, `target_n`);
#' * \eqn{t_i} is the `transfer_cost` of individual \eqn{i}, summed over
#'   individuals placed away from their home institution;
#' * \eqn{\bar{c}_k} is the mean relatedness among its same-sex members
#'   (`cohesion_sex`), which is rewarded, hence the minus sign.
#'
#' The transfer and cohesion weights default to 0, which switches those terms
#' off.
#'
#' @param assignment Named integer/character vector: group label per
#'   individual, aligned to `grm` row/colnames. `NA` marks an individual as
#'   unallocated (excluded from every group's cost terms).
#' @param grm Symmetric numeric matrix of pairwise genomic relatedness, 
#' with `dimnames` matching individual IDs used in
#'   `assignment`, `sex`, and (if supplied) `skew`.
#' @param sex Named character vector, `"M"`/`"F"`, aligned to `grm` IDs.
#' @param target_n Target individuals per group (`N_bar`). Either a single
#'   value (recycled to every group) or a per-group vector — unnamed (one
#'   entry per group, in `group_ids` order) or named by group id. 
#' @param target_male,target_female Target male/female counts per group.
#'   Same scalar-or-per-group-vector rules as `target_n`.
#' @param group_ids Group labels to cost. Defaults to the groups present in
#'   `assignment`. List every group explicitly if some may be empty: an empty
#'   group is still charged against its size and sex-ratio targets, and
#'   per-group targets are matched to this order. [allocate_groups()] always
#'   sets it.
#' @param institution Optional named character vector giving each
#'   individual's *current* institution/site, used with `group_institution`
#'   and `transfer_cost` to penalize inter-institutional transfers. Only
#'   meaningful for a pooled allocation whose groups span more than one
#'   site; for a within-institution run every group is co-located and the
#'   term is always zero.
#' @param group_institution Named character vector giving the institution
#'   each *group* physically sits at, named by group id (or unnamed, one
#'   entry per group in `group_ids` order). Required whenever `institution`
#'   and `transfer_cost` are supplied — without it there is no way to tell
#'   which assignments constitute a move.
#' @param transfer_cost Optional named numeric vector giving the cost of
#'   moving each individual away from its home institution. An individual
#'   assigned to a group at its own institution contributes 0; one assigned
#'   to a group at any other institution contributes its `transfer_cost`.
#'   Unallocated individuals contribute 0 (they haven't been moved). Ignored
#'   unless `institution` is also supplied.
#' @param skew Optional named numeric vector of male reproductive dominance
#'   weights (e.g. from observed breeding-bias data). When supplied, males'
#'   contribution to a group's mean relatedness is weighted by this score
#'   instead of treated as equal. Defaults to equal weighting (`NULL`).
#' @param relatedness_pairs Which pairs within a group count toward the
#'   relatedness cost. `"cross_sex"` (default) counts only male-female pairs
#'   — the domain-correct choice for breeding-group allocation, since
#'   same-sex pairs don't produce offspring and so don't carry inbreeding
#'   risk. `"all"` counts every pair regardless of sex, for reuse of this
#'   function outside a breeding-group context.
#' @param cohesion_sex Which sex or sexes the `w_cohesion` term rewards
#'   kin-clustering in: `"M"` (default), `"F"`, or `c("M", "F")` for both.
#'   With both, the term adds each group's mean male-male and mean
#'   female-female relatedness, and one `w_cohesion` weights the two sides
#'   equally.
#' @param weights Named list of weighting scalars: `w_relatedness`,
#'   `w_sex_ratio`, `w_size`, `w_transfer`, `w_cohesion`. Unset names fall
#'   back to [default_weights()]. `w_size` weights the squared deviation of
#'   each group's headcount from its `target_n`. 
#'
#'   `w_cohesion` is a **reward**: it subtracts the summed
#'   mean same-sex relatedness within groups (see `cohesion_sex`) from the
#'   energy, so a higher value pushes the search toward groups whose members
#'   of that sex are close kin. We assume same-sex pairs do not produce offspring, so
#'   this does not affect inbreeding; `w_relatedness` still governs that.
#'   With `relatedness_pairs = "cross_sex"` the
#'   energy is otherwise blind to same-sex structure, and the search will
#'   erode it unless `w_cohesion` is set. The default is `0` (off).
#' @param validate Whether to re-check `grm`'s shape and symmetry. `TRUE`
#'   (default) for direct calls. [allocate_groups()] validates once up front
#'   and then passes `FALSE`, because the symmetry check is `O(N^2)` and
#'   would otherwise dominate the runtime of the annealing loop.
#'
#' @return A list with the total `energy` and its named `components`.
#' @export
#' @importFrom utils modifyList
#' @examples
#' sim <- simulate_candidates(n = 12, n_groups = 3, seed = 1)
#' assignment <- setNames(rep(1:3, times = 4), rownames(sim$grm))
#' energy_function(
#'   assignment, grm = sim$grm, sex = sim$sex,
#'   target_n = 4, target_male = 2, target_female = 2
#' )
energy_function <- function(assignment,
                             grm,
                             sex,
                             target_n,
                             target_male,
                             target_female,
                             group_ids = NULL,
                             institution = NULL,
                             group_institution = NULL,
                             transfer_cost = NULL,
                             skew = NULL,
                             relatedness_pairs = c("cross_sex", "all"),
                             cohesion_sex = "M",
                             weights = list(),
                             validate = TRUE) {
  if (validate) validate_grm(grm)
  relatedness_pairs <- match.arg(relatedness_pairs)
  cohesion_sex <- match.arg(cohesion_sex, c("M", "F"), several.ok = TRUE)
  ids <- rownames(grm)
  assignment <- assignment[ids]
  sex <- sex[ids]
  w <- modifyList(default_weights(), normalise_weights(weights))

  if (is.null(group_ids)) {
    group_ids <- sort(unique(stats::na.omit(assignment)))
  }
  group_ids_chr <- as.character(group_ids)

  target_n_g <- resolve_per_group(target_n, group_ids_chr)
  target_male_g <- resolve_per_group(target_male, group_ids_chr)
  target_female_g <- resolve_per_group(target_female, group_ids_chr)

  relatedness_term <- 0
  sex_ratio_term <- 0
  size_term <- 0
  cohesion_term <- 0

  for (g in group_ids_chr) {
    members <- ids[!is.na(assignment) & as.character(assignment) == g]
    relatedness_term <- relatedness_term + mean_group_relatedness(members, grm, sex, skew, relatedness_pairs)
    if (w$w_cohesion != 0) {
      cohesion_term <- cohesion_term + mean_same_sex_relatedness(members, grm, sex, cohesion_sex)
    }

    m_k <- sum(sex[members] == "M", na.rm = TRUE)
    f_k <- sum(sex[members] == "F", na.rm = TRUE)
    n_k <- length(members)

    sex_ratio_term <- sex_ratio_term + (m_k - target_male_g[[g]])^2 + (f_k - target_female_g[[g]])^2
    size_term <- size_term + (n_k - target_n_g[[g]])^2
  }

  transfer_term <- 0
  if (!is.null(institution) && !is.null(transfer_cost)) {
    if (is.null(group_institution)) {
      stop(
        "`group_institution` is required when `institution` and `transfer_cost` are supplied: ",
        "without knowing which site each group sits at, no assignment can be identified as a transfer.",
        call. = FALSE
      )
    }
    group_inst_g <- resolve_per_group(group_institution, group_ids_chr)
    allocated <- ids[!is.na(assignment)]
    # A move is only charged when the assigned group's site differs from the
    # individual's home site; unallocated individuals haven't moved at all.
    home <- institution[allocated]
    destination <- unname(group_inst_g[as.character(assignment[allocated])])
    moved <- allocated[!is.na(home) & home != destination]
    transfer_term <- sum(transfer_cost[moved], na.rm = TRUE)
  }

  components <- c(
    relatedness = w$w_relatedness * relatedness_term,
    sex_ratio   = w$w_sex_ratio * sex_ratio_term,
    size        = w$w_size * size_term,
    transfer    = w$w_transfer * transfer_term,
    # Negated: cohesion is rewarded, not penalized. This component is <= 0
    # whenever relatedness is non-negative, which is intentional -- see the
    # `weights` documentation. Components must still sum to `energy`.
    cohesion    = -w$w_cohesion * cohesion_term
  )

  list(energy = sum(components), components = components)
}

#' Default energy-function weights
#'
#' @return A named list of scalar weights: `w_relatedness`, `w_sex_ratio`,
#'   `w_size`, `w_transfer`, `w_cohesion`. These are starting points, not
#'   fitted values — tune them for the constraint priorities of a given
#'   allocation. `w_transfer` and `w_cohesion` both default to 0, so their
#'   terms are inert until deliberately switched on; see [energy_function()]
#'   for what each does and, for `w_cohesion`, why it is a reward rather than
#'   a penalty.
#' @export
#' @examples
#' weights <- default_weights()
#' weights$w_cohesion <- 0.25 # also reward kin among same-sex group members
#' str(weights)
default_weights <- function() {
  list(
    w_relatedness = 1, w_sex_ratio = 1, w_size = 1,
    w_transfer = 0, w_cohesion = 0
  )
}

# Accept `w_density`, the pre-2026-11-05 name of `w_size`, as a deprecated
# alias. This must be handled explicitly: modifyList() would otherwise accept
# the unknown name without complaint and leave `w_size` at its default, so a
# caller zeroing `w_density` would silently keep the size term on.
# allocate_groups() calls this once up front so the warning is not repeated
# on every iteration of the search.
normalise_weights <- function(weights) {
  if (!"w_density" %in% names(weights)) return(weights)
  if ("w_size" %in% names(weights)) {
    stop("Supply either `w_size` or its deprecated alias `w_density`, not both.",
         call. = FALSE)
  }
  warning("`w_density` is deprecated; use `w_size` instead.", call. = FALSE)
  names(weights)[names(weights) == "w_density"] <- "w_size"
  weights
}

#' Resolve a scalar-or-per-group value into a named, group-indexed vector
#'
#' @param x A single value (recycled to every group) or a vector — unnamed
#'   (must match `length(group_ids)`, taken in that order) or named by group id.
#' @param group_ids_chr Character vector of group ids to resolve against.
#' @return A numeric vector named by `group_ids_chr`.
#' @noRd
resolve_per_group <- function(x, group_ids_chr) {
  if (length(x) == 1) {
    return(stats::setNames(rep(x, length(group_ids_chr)), group_ids_chr))
  }
  if (!is.null(names(x))) {
    missing <- setdiff(group_ids_chr, names(x))
    if (length(missing) > 0) {
      stop(sprintf("Named per-group value is missing group(s): %s", paste(missing, collapse = ", ")), call. = FALSE)
    }
    return(x[group_ids_chr])
  }
  if (length(x) != length(group_ids_chr)) {
    stop("A per-group value must have length 1 or length(group_ids).", call. = FALSE)
  }
  stats::setNames(x, group_ids_chr)
}

#' Mean pairwise relatedness within a group, optionally skew-weighted
#'
#' @param members Character vector of individual IDs in the group.
#' @param grm Relatedness matrix (see [energy_function()]).
#' @param sex Named sex vector (see [energy_function()]).
#' @param skew Optional named male-dominance weights (see [energy_function()]).
#' @param relatedness_pairs `"cross_sex"` or `"all"` (see [energy_function()]).
#' @return A single numeric value; `0` for groups with no scoreable pairs
#'   (fewer than 2 members for `"all"`; no male or no female for `"cross_sex"`).
#' @noRd
mean_group_relatedness <- function(members, grm, sex, skew = NULL, relatedness_pairs = "cross_sex") {
  if (relatedness_pairs == "cross_sex") {
    males <- members[sex[members] == "M"]
    females <- members[sex[members] == "F"]
    if (length(males) == 0 || length(females) == 0) {
      return(0)
    }
    pair_grid <- expand.grid(m = males, f = females, stringsAsFactors = FALSE)
    values <- grm[cbind(pair_grid$m, pair_grid$f)]

    if (is.null(skew)) {
      return(mean(values))
    }
    dom <- skew[pair_grid$m]
    if (all(is.na(dom))) {
      dom[] <- 1
    } else {
      dom[is.na(dom)] <- mean(dom, na.rm = TRUE)
    }
    # No male in the group has any weight: fall back to equal weighting.
    if (sum(dom) == 0) {
      return(mean(values))
    }
    return(stats::weighted.mean(values, dom))
  }

  # relatedness_pairs == "all": every pair in the group counts, not just
  # cross-sex -- kept for reuse of this function outside a breeding context.
  if (length(members) < 2) {
    return(0)
  }
  pairs <- t(utils::combn(members, 2))
  values <- grm[pairs]

  if (is.null(skew)) {
    return(mean(values))
  }
  w <- stats::setNames(rep(1, length(members)), members)
  males <- members[sex[members] == "M"]
  if (length(males) > 0) {
    dom <- skew[males]
    dom[is.na(dom)] <- mean(dom, na.rm = TRUE)
    if (all(is.na(dom)) || sum(dom) == 0) dom[] <- 1
    w[males] <- dom / mean(dom)
  }
  pair_w <- w[pairs[, 1]] * w[pairs[, 2]]
  if (sum(pair_w) == 0) {
    return(mean(values))
  }
  stats::weighted.mean(values, pair_w)
}

#' Mean within-group relatedness among members of one sex
#'
#' Backs [energy_function()]'s `w_cohesion` term. Deliberately separate from
#' `mean_group_relatedness()`: that function measures *inbreeding risk* over
#' pairs that can reproduce, this one measures *family coherence* over pairs
#' that cannot. They point in opposite directions and must not be merged.
#'
#' Returns 0 for a group with fewer than two members of `cohesion_sex`, so a
#' group that has been emptied of that sex is scored as having no cohesion
#' rather than erroring — the same convention
#' `mean_group_relatedness()` uses for a group with no cross-sex pairs.
#'
#' `cohesion_sex` may be a length-2 vector `c("M", "F")`, in which case the
#' return value is the **sum** of the group's mean male-male and mean
#' female-female relatedness — the two-sided cohesion reward (an
#' internally-related male unit plus an internally-related female unit). The
#' two sexes' pair sets are disjoint, and disjoint from the male-female
#' pairs that `mean_group_relatedness()` scores, so the terms do not
#' double-count.
#'
#' @param members Character vector of individual IDs in the group.
#' @param grm Symmetric relatedness matrix.
#' @param sex Named sex vector aligned to `grm`.
#' @param cohesion_sex `"M"`, `"F"`, or `c("M", "F")` for both.
#' @return Scalar: mean relatedness over same-sex pairs within the group,
#'   summed over the requested sex(es).
#' @noRd
mean_same_sex_relatedness <- function(members, grm, sex, cohesion_sex = "M") {
  total <- 0
  for (s in cohesion_sex) {
    same <- members[!is.na(sex[members]) & sex[members] == s]
    if (length(same) < 2) next
    pairs <- t(utils::combn(same, 2))
    total <- total + mean(grm[pairs])
  }
  total
}
