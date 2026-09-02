# cbpAllocateR

Simulated-annealing group allocation for ex situ captive breeding programs:
partitions genotyped candidates into discrete multi-male/multi-female
housing groups (tanks, enclosures, or institutions) that jointly satisfy
facility capacity, sex-ratio, and density constraints while minimizing
intra-group genomic relatedness.

Developed alongside — but designed to be usable independently of — the
[cbp-optimiser](https://github.com/keoghlab/cbp-optimiser) research
compendium, which applies it to Southern and Northern Corroboree Frog
(*Pseudophryne corroboree* / *P. pengilleyi*) captive breeding data. See that
repo's `reference_material/` for the full rationale and mathematical
formulation, and `CLAUDE.md` (repo root) for how this package fits into the
wider analysis pipeline.

## Install

```r
# from within a checkout of cbp-optimiser:
devtools::install("cbpAllocateR")

# or for iterative development:
devtools::load_all("cbpAllocateR")
```

## Usage

```r
library(cbpAllocateR)

# GRM + sex vector from real data, e.g.:
#   grm <- grm_from_genlight(gl)          # wraps dartR.captive::gl.grm()
# or simulated data for exploration/testing:
sim <- simulate_candidates(n = 24, n_groups = 4, seed = 1)

result <- allocate_groups(
  grm = sim$grm, sex = sim$sex,
  n_groups = 4, target_n = 6, target_male = 3, target_female = 3,
  n_iter = 20000, seed = 1
)

summarize_groups(result, sim$sex)
```

`grm` only needs to be a symmetric, ID-named numeric matrix — no `genlight`
or dartR dependency is required unless you use `grm_from_genlight()`.

## Development

```r
devtools::document()  # after editing roxygen comments in R/
devtools::test()
devtools::check()
```
