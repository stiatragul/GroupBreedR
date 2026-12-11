#' Validate a genomic relationship matrix
#'
#' @param grm Candidate matrix to check.
#' @return Invisibly `TRUE`; called for its side effect of erroring on an
#'   invalid matrix.
#' @noRd
validate_grm <- function(grm) {
  if (!is.matrix(grm) || !is.numeric(grm)) {
    stop("`grm` must be a numeric matrix.", call. = FALSE)
  }
  if (nrow(grm) != ncol(grm)) {
    stop("`grm` must be square.", call. = FALSE)
  }
  if (is.null(rownames(grm)) || is.null(colnames(grm))) {
    stop("`grm` must have row and column names (individual IDs).", call. = FALSE)
  }
  if (!identical(rownames(grm), colnames(grm))) {
    stop("`grm` row names and column names must match, in the same order.", call. = FALSE)
  }
  if (!isTRUE(all.equal(grm, t(grm), check.attributes = FALSE))) {
    stop("`grm` must be symmetric.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Build a genomic relationship matrix from a dartR genlight object
#'
#' Thin convenience wrapper around `dartR.captive::gl.grm()` that guarantees
#' the ID-named, symmetric matrix shape [allocate_groups()] expects. Kept
#' separate from the core allocator so `GroupBreedR` has no hard dependency
#' on dartR — use this if you already have a genlight object, or call
#' `dartR.captive::gl.grm()` yourself and pass the matrix directly.
#'
#' @param gl A `genlight` object (from `dartR`/`adegenet`).
#' @param ... Passed on to `dartR.captive::gl.grm()`.
#' @return A symmetric, ID-named numeric matrix suitable for
#'   [allocate_groups()] and [energy_function()].
#' @export
#' @examplesIf requireNamespace("dartR.captive", quietly = TRUE) && requireNamespace("adegenet", quietly = TRUE) && requireNamespace("rrBLUP", quietly = TRUE) && requireNamespace("gplots", quietly = TRUE)
#' # Simulated SNPs for 12 individuals; use your own genlight object here
#' gl <- adegenet::glSim(n.ind = 12, n.snp.nonstruc = 200, ploidy = 2,
#'                       parallel = FALSE)
#' adegenet::indNames(gl) <- paste0("ind_", 1:12)
#' grm <- grm_from_genlight(gl, plotheatmap = FALSE, verbose = 0)
#' dim(grm)
grm_from_genlight <- function(gl, ...) {
  if (!requireNamespace("dartR.captive", quietly = TRUE)) {
    stop("grm_from_genlight() requires the dartR.captive package.", call. = FALSE)
  }
  # gl.grm() also needs these, which installing dartR.captive does not guarantee
  for (pkg in c("rrBLUP", "gplots")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("grm_from_genlight() requires the ", pkg, " package.", call. = FALSE)
    }
  }
  grm <- dartR.captive::gl.grm(gl, ...)
  grm <- as.matrix(grm)
  validate_grm(grm)
  grm
}

#' Summarize a group allocation
#'
#' @param result Output of [allocate_groups()].
#' @param sex Named sex vector aligned to the same IDs (see [energy_function()]).
#' @param grm Optional GRM. When supplied, a `mean_relatedness` column is
#'   added giving each group's mean pairwise relatedness — the same quantity
#'   [energy_function()] sums into its relatedness term, and the one to
#'   compare when contrasting two allocations of the same individuals.
#'   Omitted (`NULL`, default) if you only need group sizes and sex splits.
#' @param relatedness_pairs Which pairs count toward `mean_relatedness`;
#'   must match the setting used for the allocation run to be comparable.
#'   See [energy_function()].
#' @param skew Optional male-dominance weights, as passed to the allocation
#'   run. See [energy_function()].
#' @param cohesion Whether to add a `mean_cohesion` column: each group's mean
#'   within-sex relatedness among members of `cohesion_sex`. Reported
#'   separately from `mean_relatedness` because they measure opposite things
#'   — `mean_relatedness` is inbreeding risk over pairs that can reproduce
#'   and should be low; `mean_cohesion` is kin clustering among same-sex
#'   pairs that cannot, and is rewarded (higher is more clustered). See [energy_function()]'s
#'   `w_cohesion`. Requires `grm`. Default `FALSE`.
#' @param cohesion_sex Which sex `mean_cohesion` is computed over; `"M"` by
#'   default. Pass `c("M", "F")` to report the two-sided value (mean
#'   male-male plus mean female-female relatedness), matching a
#'   `cohesion_sex = c("M", "F")` allocation run. See [energy_function()].
#' @return A data frame with one row per group: `group`, `n`, `n_male`,
#'   `n_female`, `mean_relatedness` if `grm` was supplied, and
#'   `mean_cohesion` if `cohesion = TRUE`.
#' @export
#' @examples
#' sim <- simulate_candidates(n = 12, n_groups = 3, seed = 1)
#' sim$sex[] <- rep(c("M", "F"), each = 6)
#' result <- allocate_groups(
#'   grm = sim$grm, sex = sim$sex,
#'   n_groups = 3, target_n = 4, target_male = 2, target_female = 2,
#'   n_iter = 500, seed = 1
#' )
#' summarize_groups(result, sim$sex, grm = sim$grm)
summarize_groups <- function(result, sex, grm = NULL,
                             relatedness_pairs = c("cross_sex", "all"),
                             skew = NULL,
                             cohesion = FALSE,
                             cohesion_sex = "M") {
  relatedness_pairs <- match.arg(relatedness_pairs)
  cohesion_sex <- match.arg(cohesion_sex, c("M", "F"), several.ok = TRUE)
  if (cohesion && is.null(grm)) {
    stop("`cohesion = TRUE` requires `grm`.", call. = FALSE)
  }
  assignment <- result$assignment
  groups <- sort(unique(stats::na.omit(assignment)))

  rows <- lapply(groups, function(g) {
    members <- names(assignment)[!is.na(assignment) & assignment == g]
    row <- data.frame(
      group = g,
      n = length(members),
      n_male = sum(sex[members] == "M"),
      n_female = sum(sex[members] == "F")
    )
    if (!is.null(grm)) {
      row$mean_relatedness <- mean_group_relatedness(members, grm, sex, skew, relatedness_pairs)
    }
    if (cohesion) {
      row$mean_cohesion <- mean_same_sex_relatedness(members, grm, sex, cohesion_sex)
    }
    row
  })

  do.call(rbind, rows)
}
