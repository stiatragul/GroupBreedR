# Regenerates the simulated files in inst/extdata used by the "getting-started"
# vignette. Run from the package root. No real animals are involved.
devtools::load_all(".", quiet = TRUE)

n <- 72
sim <- simulate_candidates(n = n, n_groups = 8, between_family_mean = 0.07, seed = 2026)
ids <- rownames(sim$grm)

# Two made-up institutions with 36 candidates each, half of each sex
sex <- rep(c("F", "M"), length.out = n)
institution <- rep(c("Zoo_A", "Zoo_B"), each = n / 2)

# A made-up record of last season's egg counts for some of the males
set.seed(2026)
eggs <- rep(NA_integer_, n)
bred <- sample(which(sex == "M"), 14)
eggs[bred] <- as.integer(round(stats::rgamma(14, shape = 2, scale = 20))) + 1L

candidates <- data.frame(id = ids, sex = sex, institution = institution, eggs = eggs)
enclosures <- data.frame(
  enclosure = c(paste0("A", 1:3), paste0("B", 1:3)),
  institution = rep(c("Zoo_A", "Zoo_B"), each = 3),
  capacity = 12, target_male = 5, target_female = 5
)

write.csv(round(sim$grm, 4), "inst/extdata/example_relatedness.csv")
write.csv(candidates, "inst/extdata/example_candidates.csv", row.names = FALSE, na = "")
write.csv(enclosures, "inst/extdata/example_enclosures.csv", row.names = FALSE)
