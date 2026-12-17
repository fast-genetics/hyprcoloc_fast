# From the repository root, compare the R bridge in both modes:
# Rscript tests/r_bridge.R target/release/hyprcoloc_fast [r/hyprcoloc_fast.R]
# Rebuild the answers only in the pinned original image:
# Rscript tests/r_bridge.R --generate > tests/r_bridge.dput
argv <- commandArgs(trailingOnly = TRUE)
stopifnot(length(argv) %in% 1:2)
b <- matrix(0.004, 4, 4)
b[2, ] <- c(0.6, 0.65, -0.68, -0.52)
se <- matrix(0.05, 4, 4)
co <- diag(4)
co[1, 2] <- co[2, 1] <- NA_real_
traits <- c("Height", "Pulse", "BP", "Mass")
cases <- list(
  reversed = list(sense.1 = 2, sense.2 = 1),
  equal = list(sense.2 = 1),
  range = list(sense.2 = 5),
  missing_step = list(sense.1 = NA_real_),
  boundary = list(sense.1 = 0, sense.2 = 4),
  active = list(sensitivity = TRUE, sense.1 = 2, sense.2 = 2),
  binary = list(binary.outcomes = c(0, NA, 1, 0)),
  subset_integer = list(trait.subset = c(1L, NA_integer_)),
  subset_character = list(trait.names = traits, trait.subset = c("BP", NA_character_)),
  missing_trait = list(trait.names = replace(traits, 3, NA_character_)),
  missing_variant = list(snp.id = c("a", NA_character_, "c", "d")),
  missing_ld = list(ld.matrix = co),
  missing_cor = list(trait.cor = co),
  missing_overlap = list(sample.overlap = co),
  effects_first = list(effect.est = co, trait.cor = co, trait.subset = NA_integer_),
  se_first = list(effect.se = replace(se, 1, 0), binary.outcomes = rep(NA, 4)),
  binary_first = list(binary.outcomes = c(0, 1, 2, 0), trait.names = rep(NA, 4)),
  subset_first = list(trait.subset = NA_integer_, trait.names = rep(NA, 4)),
  names_first = list(snp.id = rep(NA, 4), ld.matrix = co),
  ld_first = list(ld.matrix = co, trait.cor = co),
  dropped = list(effect.est = matrix(0.004, 4, 4), trait.names = c("X", "Inf", "NA_character_", "NA")),
  named = list(trait.names = c("NA", "Inf", "X", "Y"), trait.subset = c("na", "INF"))
)
for (id in c("NA", "NA_character_", "NA_real_", "Inf", "-Inf", "NaN", "0x1p+1", "rs123")) {
  cases[[paste0("snp_", id)]] <- list(snp.id = c("a", id, "c", "d"))
}
observe <- function(args, fn, ...) {
  if (is.null(args$effect.est)) args$effect.est <- b
  if (is.null(args$effect.se)) args$effect.se <- se
  warnings <- character()
  lines <- capture.output(value <- tryCatch(withCallingHandlers(
    do.call(fn, c(args, list(...))),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = function(e) list(error = conditionMessage(e))))
  list(value = value, warnings = warnings, lines = lines)
}
if (identical(argv, "--generate")) {
  stopifnot(getRversion() == "4.3.3", packageVersion("hyprcoloc") == "0.0.2")
  answers <- lapply(cases, observe, fn = hyprcoloc::hyprcoloc)
  writeLines(trimws(capture.output(dput(answers, control = c("all", "hexNumeric"))), "right"))
} else {
  source(if (length(argv) == 2L) argv[2] else "r/hyprcoloc_fast.R")
  expected <- dget("tests/r_bridge.dput")
  stopifnot(length(cases) > 0, identical(names(cases), names(expected)))
  failed <- character()
  for (exact in c(TRUE, FALSE)) {
    actual <- lapply(cases, observe, fn = hyprcoloc_fast, exact = exact, program = argv[1])
    match <- mapply(identical, actual, expected, MoreArgs = list(num.eq = FALSE, single.NA = FALSE))
    cat(if (exact) "exact" else "default", sum(match), "of", length(cases), "matched\n")
    failed <- union(failed, names(cases)[!match])
  }
  if (length(failed)) stop("R bridge differences in ", paste(failed, collapse = ", "))
}
