#' Composite energy (cost) of a group allocation
#'
#' Computes the weighted multi-objective cost of a candidate assignment of
#' individuals to groups, following the formulation in
#' `reference_material/feasibility_gemini_output/01_GroupAllocationProblem.md`:
#' \deqn{E = w_1 \sum_k \bar{g}_k + w_2 \sum_k (M_k - M_{target})^2 +
#'   w_3 \sum_k (F_k - F_{target})^2 + w_4 \sum_k (N_k - \bar{N})^2 + w_5 \cdot transfers}
#'
#' Lower is better; [allocate_groups()] minimizes this function.
#'
#' @param assignment Named integer/character vector: group label per
#'   individual, aligned to `grm` row/colnames. `NA` marks an individual as
#'   unallocated (excluded from every group's cost terms).
#' @param grm Symmetric numeric matrix of pairwise genomic relatedness
#'   (coancestry), with `dimnames` matching individual IDs used in
#'   `assignment`, `sex`, and (if supplied) `skew`.
#' @param sex Named character vector, `"M"`/`"F"`, aligned to `grm` IDs.
#' @param target_n Target individuals per group (`N_bar`). Either a single
#'   value (recycled to every group) or a per-group vector — unnamed (one
#'   entry per group, in `group_ids` order) or named by group id. Real
#'   facilities rarely have uniform tank capacity (e.g. two 8-slot tanks plus
#'   one 16-slot tank for a pure lineage) — use a per-group vector for that,
#'   a scalar for the common case of identical tanks.
#' @param target_male,target_female Target male/female counts per group.
#'   Same scalar-or-per-group-vector rules as `target_n`.
#' @param group_ids The full set of group labels to cost, including any with
#'   zero current members (an empty group still costs against its size/
#'   sex-ratio targets — that's deliberate: an unused tank when
#'   `target_n > 0` is a real facility-utilization cost). Defaults to the
#'   groups actually present in `assignment`, which is fine as long as no
#'   per-group target vector needs to reference a currently-empty group;
#'   [allocate_groups()] always passes this explicitly.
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
#'   instead of treated as equal, per the skew-weighted coancestry term in
#'   the feasibility notes. Defaults to equal weighting (`NULL`).
#' @param relatedness_pairs Which pairs within a group count toward the
#'   relatedness cost. `"cross_sex"` (default) counts only male-female pairs
#'   — the domain-correct choice for breeding-group allocation, since
#'   same-sex pairs don't produce offspring and so don't carry inbreeding
#'   risk. `"all"` counts every pair regardless of sex, for reuse of this
#'   function outside a breeding-group context.
#' @param cohesion_sex Which sex or sexes the `w_cohesion` term rewards
#'   kin-clustering in. `"M"` (default) is the meaningful case for a rotation
#'   scheme, because males hold nest sites and it is the *sire* family that a
#'   tank carries across years. `"F"` clusters the female side instead (e.g.
#'   where maternity within a group cannot be resolved). Pass `c("M", "F")`
#'   to reward **both at once**: the term then adds each group's mean
#'   male-male *and* mean female-female relatedness, pushing the search
#'   toward tanks that are an internally-related male unit plus an
#'   internally-related female unit — while `w_relatedness` still drives the
#'   two units to be minimally related *to each other*, so a manager can
#'   treat them as swappable single-sex units for rotation. A single
#'   `w_cohesion` scalar weights the two sides equally; a per-sex weight is
#'   not yet available.
#' @param weights Named list of weighting scalars: `w_relatedness`,
#'   `w_sex_ratio`, `w_size`, `w_transfer`, `w_cohesion`. Unset names fall
#'   back to [default_weights()]. `w_size` weights the squared deviation of
#'   each group's headcount from its `target_n`. (`w_density`, the name used
#'   before 2026-11-05, is still accepted as a deprecated alias for
#'   `w_size` and gives a warning.)
#'
#'   `w_cohesion` is a **reward, not a penalty**, and is the one term whose
#'   sign runs the other way: it subtracts the summed mean within-group
#'   same-sex (see `cohesion_sex`) relatedness from the energy, so a higher
#'   value pushes the search toward groups whose males are close kin. That
#'   sounds backwards for an inbreeding-avoidance tool and is not — it serves
#'   a different objective from the relatedness term, on a different
#'   timescale:
#'
#'   * `w_relatedness` acts on **male-female** pairs and controls the
#'     inbreeding of *this cohort's offspring*. Always minimize it.
#'   * `w_cohesion` acts on **male-male** pairs, which produce no offspring
#'     and so carry no inbreeding risk at all. What they carry is *scheme
#'     coherence*: if a group's males are one family, the group remains a
#'     stable sire-family unit as individual males rotate in and out between
#'     seasons, which is what makes a traditional Maximal Avoidance of
#'     Inbreeding rotation well-defined. Scramble the families and the
#'     rotation loses its meaning even though no single year looks worse.
#'
#'   Defaults to `0`, i.e. off — with `relatedness_pairs = "cross_sex"` the
#'   energy is otherwise entirely blind to male-male structure, so an
#'   unconstrained search will erode family coherence for free while
#'   optimizing something else. Set it when a facility runs a rotation scheme
#'   it wants preserved. The two objectives are not strongly opposed in
#'   practice — which family meets which females is still free — so a modest
#'   weight typically buys back most of the coherence for little relatedness.
#' @param validate Whether to re-check `grm`'s shape and symmetry. `TRUE`
#'   (default) for direct calls. [allocate_groups()] validates once up front
#'   and then passes `FALSE`, because the symmetry check is `O(N^2)` and
#'   would otherwise dominate the runtime of the annealing loop — at 600
#'   individuals it costs more per iteration than the energy itself.
#'
#' @return A list with the total `energy` and its named `components`.
#' @export
#' @importFrom utils modifyList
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
#' @keywords internal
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
#' @keywords internal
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
    if (all(is.na(dom))) dom[] <- 1
    w[males] <- dom / mean(dom)
  }
  pair_w <- w[pairs[, 1]] * w[pairs[, 2]]
  stats::weighted.mean(values, pair_w)
}

#' Mean within-group relatedness among members of one sex
#'
#' Backs [energy_function()]'s `w_cohesion` term. Deliberately separate from
#' [mean_group_relatedness()]: that function measures *inbreeding risk* over
#' pairs that can reproduce, this one measures *family coherence* over pairs
#' that cannot. They point in opposite directions and must not be merged.
#'
#' Returns 0 for a group with fewer than two members of `cohesion_sex`, so a
#' group that has been emptied of that sex is scored as having no cohesion
#' rather than erroring — the same convention
#' [mean_group_relatedness()] uses for a group with no cross-sex pairs.
#'
#' `cohesion_sex` may be a length-2 vector `c("M", "F")`, in which case the
#' return value is the **sum** of the group's mean male-male and mean
#' female-female relatedness — the two-sided cohesion reward (an
#' internally-related male unit plus an internally-related female unit). The
#' two sexes' pair sets are disjoint, and disjoint from the male-female
#' pairs that [mean_group_relatedness()] scores, so the terms do not
#' double-count.
#'
#' @param members Character vector of individual IDs in the group.
#' @param grm Symmetric relatedness matrix.
#' @param sex Named sex vector aligned to `grm`.
#' @param cohesion_sex `"M"`, `"F"`, or `c("M", "F")` for both.
#' @return Scalar: mean relatedness over same-sex pairs within the group,
#'   summed over the requested sex(es).
#' @keywords internal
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
