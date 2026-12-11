# The tutorial's searches take a few minutes, too slow for CRAN's checks, so its
# results are computed here and saved into the .Rmd. Run from the package root
# after changing the tutorial or the allocation code.
lib <- tempfile("lib")
dir.create(lib)
install.packages(".", repos = NULL, type = "source", lib = lib)
library(GroupBreedR, lib.loc = lib)

knitr::knit(
  "vignettes/getting-started.Rmd.orig",
  output = "vignettes/getting-started.Rmd"
)
