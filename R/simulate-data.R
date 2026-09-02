#' Simulate a toy candidate pool and relatedness matrix
#'
#' Generates a synthetic population for testing and demonstrating
#' [allocate_groups()] without real genomic data: a random sex vector and a
#' symmetric relatedness matrix built from `n_groups` latent "families" (high
#' within-family relatedness, low between-family), so a good allocation is
#' recoverable and checkable. Not a substitute for real coancestry estimates
#' (e.g. `dartR.captive::gl.grm()`) — for realistic pedigree/relatedness
#' simulation see `dartR.captive::gl.sim.relatedness()`.
#'
#' @param n Number of candidates to simulate.
#' @param n_groups Number of latent families to simulate relatedness
#'   structure around (need not equal the `n_groups` later passed to
#'   [allocate_groups()]).
#' @param within_family_mean,between_family_mean Mean relatedness for pairs
#'   within vs. between latent families (Beta-distributed noise added).
#' @param seed Optional integer seed.
#'
#' @return A list with `grm` (symmetric, ID-named matrix), `sex` (named
#'   character vector, `"M"`/`"F"`), and `family` (named integer vector of
#'   latent family membership, for checking that the allocator actually
#'   spreads related individuals across groups).
#' @export
#' @examples
#' sim <- simulate_candidates(n = 20, n_groups = 4, seed = 42)
#' dim(sim$grm)
#' table(sim$sex)
simulate_candidates <- function(n,
                                 n_groups,
                                 within_family_mean = 0.25,
                                 between_family_mean = 0.02,
                                 seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  ids <- sprintf("ind_%03d", seq_len(n))
  sex <- stats::setNames(sample(c("M", "F"), n, replace = TRUE), ids)
  family <- stats::setNames(sample(seq_len(n_groups), n, replace = TRUE), ids)

  grm <- matrix(0, n, n, dimnames = list(ids, ids))
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      if (i == j) {
        grm[i, j] <- 0.5 # self-relatedness
      } else if (family[i] == family[j]) {
        grm[i, j] <- stats::rbeta(1, 5, 15) * within_family_mean / (5 / 20) # centered near within_family_mean
      } else {
        # LOW shape parameters (a < 1, and a+b small) so the density PEAKS AT
        # ZERO, decays monotonically, and has a fat enough tail to still reach
        # 0.2-0.3+ with real frequency -- matching real background
        # relatedness (e.g. EMIBD9 on SCF: most pairs are unrelated, with a
        # long right tail, not a hump away from zero). Beta(2, 40) -- the
        # original shape -- peaks near its mean instead; Beta(0.8, 15) (a
        # first attempt, 2026-08-25) fixed the zero-peak but was still too
        # CONCENTRATED, understating the near-zero share.
        #
        # RECALIBRATED 2026-08-25 against the full band profile, not just
        # quantiles: matched real SCF EMIBD9's share of pairs in
        # [<=0.02, 0.02-0.05, 0.05-0.1, 0.1-0.2, 0.2-0.3, >0.3] --
        # (0.297, 0.188, 0.184, 0.202, 0.094, 0.035) -- by grid search over
        # (a, a+b, between_family_mean, n_families) at n=1000, minimizing
        # squared error across all six bands (not just central tendency).
        # a=0.6, b=4.4 (concentration a+b=5, LOW -- this is what gives the
        # fat tail) with between_family_mean=0.07 reproduces that profile
        # almost exactly: (0.302, 0.190, 0.181, 0.190, 0.092, 0.045). Only
        # verified at n_families=10; other family counts are not guaranteed
        # to match as closely, though the shape fix helps regardless (see
        # code/12d_stress_test_relatedness_check.R).
        grm[i, j] <- stats::rbeta(1, 0.6, 4.4) * between_family_mean / (0.6 / 5) # centered near between_family_mean, peaked at 0, fat tail
      }
    }
  }
  grm[lower.tri(grm)] <- t(grm)[lower.tri(grm)] # force symmetry

  list(grm = grm, sex = sex, family = family)
}
