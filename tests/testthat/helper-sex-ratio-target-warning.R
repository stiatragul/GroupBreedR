# Several tests use targets the simulated pool cannot fully meet (the pool's
# sex split is uneven) because they test something else, such as hard
# constraints. Mute only the sex-target warning there; every other warning
# still surfaces.
suppress_sex_ratio_target_warning <- function(expr) {
  withCallingHandlers(
    expr,
    warning = function(w) {
      if (grepl("^Sex-ratio targets need", conditionMessage(w))) invokeRestart("muffleWarning")
    }
  )
}
