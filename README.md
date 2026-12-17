# GroupBreedR

Simulated-annealing group allocation for ex situ captive breeding programs:
partitions genotyped candidates into discrete multi-male/multi-female
housing groups (tanks, enclosures, or institutions) that jointly satisfy
facility capacity, sex-ratio, and group-size constraints while minimizing
intra-group genomic relatedness.

It was developed for, and tested on, corroboree frog captive breeding
programmes, and works for any species that breeds in mixed-sex groups.

## Install

```r
# install.packages("remotes")
remotes::install_github("stiatragul/GroupBreedR", build_vignettes = TRUE)
```

## Tutorial

```r
vignette("getting-started", package = "GroupBreedR")
```

It walks through a complete analysis on a simulated data set included with the
package (`system.file("extdata", package = "GroupBreedR")`). The source is in
[vignettes/getting-started.Rmd](vignettes/getting-started.Rmd).

## Usage

```r
library(GroupBreedR)

# GRM + sex vector from real data, e.g.:
#   grm <- grm_from_genlight(gl)          # wraps dartR.captive::gl.grm()
# or simulated data for exploration/testing:
sim <- simulate_candidates(n = 24, n_groups = 4, seed = 1)
sim$sex[] <- rep(c("M", "F"), each = 12) # 12 of each, so 3 + 3 per group is possible

result <- allocate_groups(
  grm = sim$grm, sex = sim$sex,
  n_groups = 4, target_n = 6, target_male = 3, target_female = 3,
  n_iter = 20000, seed = 1
)

summarize_groups(result, sim$sex)
```

`grm` only needs to be a symmetric, ID-named numeric matrix — no `genlight`
or dartR dependency is required unless you use `grm_from_genlight()`.

## Citation

Tiatragul, S. and Keogh, J. S. (2026). GroupBreedR: using simulated annealing
to optimise group allocation in captive breeding programmes. *bioRxiv*.
<https://doi.org/10.64898/2026.12.10.773058>

In R, `citation("GroupBreedR")` gives the same reference.

## Development

```r
devtools::document()  # after editing roxygen comments in R/
devtools::test()
devtools::check()
```
