# hyprcoloc_fast from R: the arguments and the value of hyprcoloc::hyprcoloc().
#
#   source("hyprcoloc_fast.R")
#   res <- hyprcoloc_fast(betas, ses, trait.names = traits, snp.id = rsid)
#
# The matrices go to the program with every bit (a binary file each), and the numbers come back
# with every bit (hexadecimal notation), so with `exact = TRUE` the value is identical() to that
# of hyprcoloc() of version 0.0.2. The program is found on the PATH, in the option
# "hyprcoloc_fast.program", or given as `program`.
.hyprcoloc_fast_matrix <- function(x, path) {
  x <- as.matrix(x); storage.mode(x) <- "double"
  con <- file(path, "wb"); on.exit(close(con))
  writeBin(charToRaw("HYPRMAT1"), con)
  writeBin(c(nrow(x), ncol(x)), con, size = 8L, endian = "little")           # doubles of whole numbers ...
  seek(con, 8L); writeBin(as.integer(c(nrow(x), 0L, ncol(x), 0L)), con, size = 4L, endian = "little")   # ... replaced by 64-bit integers
  writeBin(as.vector(x), con, size = 8L, endian = "little")
}
.hyprcoloc_fast_run <- function(args, program) {
  err <- tempfile("hyprcoloc_fast_err")
  on.exit(unlink(err))
  status <- suppressWarnings(system2(program, shQuote(args), stdout = FALSE, stderr = err))
  msg <- readLines(err, warn = FALSE)
  # what the original prints, its warnings, its error
  stop_at <- grep("^Error: ", msg)
  for (l in msg[setdiff(seq_along(msg), stop_at)]) {
    if (startsWith(l, "Warning: ")) warning(gsub("\\\\n", "\n", sub("^Warning: ", "", l)), call. = FALSE) else if (nzchar(l)) cat(l, "\n", sep = "")
  }
  if (length(stop_at)) stop(sub("^Error: ", "", msg[stop_at[1]]), call. = FALSE)
  if (!identical(status, 0L)) stop("hyprcoloc_fast stopped with status ", status, ": ", paste(msg, collapse = " "), call. = FALSE)
  invisible(NULL)
}
.hyprcoloc_fast_frame <- function(path) {
  d <- utils::read.delim(path, colClasses = "character", na.strings = character(0), quote = "", check.names = FALSE, stringsAsFactors = FALSE)
  # a missing value names the type of its column: NA (logical), NA_real_, NA_character_
  for (n in names(d)) {
    v <- d[[n]]
    d[[n]] <- if (all(v == "NA")) rep(NA, length(v))
      else if (any(v == "NA_character_") || any(!grepl("^(NA_real_|NA|NaN|-?Inf|-?0x[0-9a-f.]+p[-+][0-9]+)$", v))) ifelse(v %in% c("NA_character_", "NA"), NA_character_, v)
      else { v[v == "NA_real_"] <- "NA"; suppressWarnings(as.numeric(v)) }
  }
  d
}

hyprcoloc_fast <- function(effect.est, effect.se, binary.outcomes = rep(0, dim(effect.est)[2]),
                           trait.subset = c(1:dim(effect.est)[2]), trait.names = c(1:dim(effect.est)[2]),
                           snp.id = c(1:dim(effect.est)[1]), ld.matrix = diag(1, dim(effect.est)[1], dim(effect.est)[1]),
                           trait.cor = diag(1, dim(effect.est)[2], dim(effect.est)[2]),
                           sample.overlap = matrix(rep(1, dim(effect.est)[2]^2), nrow = dim(effect.est)[2]),
                           bb.alg = TRUE, bb.selection = "regional",
                           reg.steps = 1, reg.thresh = "default", align.thresh = "default",
                           prior.1 = 1e-4, prior.c = 0.02, prior.12 = NULL,
                           sensitivity = FALSE, sense.1 = 1, sense.2 = 2,
                           uniform.priors = FALSE, ind.traits = FALSE, snpscores = FALSE,
                           exact = FALSE, program = getOption("hyprcoloc_fast.program", "hyprcoloc_fast")) {
  # Missing labels and selectors lose their type in text. Check in the original's
  # order before formatting arguments or reading the correlation matrix for the RNG.
  if (anyNA(effect.est)) stop("there are missing values in effect.est")
  if (anyNA(effect.se)) stop("there are missing values in effect.se")
  if (any(effect.se == 0)) stop("there are zero values in effect.se")
  if (any(!binary.outcomes %in% c(0, 1))) stop("there are missing values in binary.outcomes")
  if (anyNA(trait.subset)) stop("there are missing values in trait.subset")
  if (anyNA(trait.names)) stop("there are missing values in trait.names")
  if (anyNA(snp.id)) stop("there are missing values in snp.id")
  if (!missing(ld.matrix) && anyNA(ld.matrix)) stop("there are missing values in ld.matrix")
  if (!missing(trait.cor) && anyNA(trait.cor)) stop("there are missing values in trait.cor")
  if (!missing(sample.overlap) && anyNA(sample.overlap)) stop("there are missing values in sample.overlap")

  dir <- tempfile("hyprcoloc_fast"); dir.create(dir); on.exit(unlink(dir, recursive = TRUE))
  f <- function(n) file.path(dir, n)
  .hyprcoloc_fast_matrix(effect.est, f("betas")); .hyprcoloc_fast_matrix(effect.se, f("ses"))
  args <- c("run", "--betas", f("betas"), "--ses", f("ses"), "--out", f("out"), "--hex")
  if (exact) args <- c(args, "--exact")
  # Transport labels by position. A literal "NA", "Inf" or hex number must
  # never look like a typed value to the result reader.
  if (missing(trait.names)) args <- c(args, "--number-traits") else {
    writeLines(paste0("T", seq_along(trait.names)), f("traits"))
    args <- c(args, "--trait-names", f("traits"))
  }
  if (missing(snp.id)) args <- c(args, "--number-variants") else {
    writeLines(paste0("V", seq_along(snp.id)), f("snps"))
    args <- c(args, "--snp-names", f("snps"))
  }
  if (!missing(binary.outcomes)) args <- c(args, "--binary", paste(format(as.numeric(binary.outcomes), digits = 17), collapse = ","))
  if (!missing(trait.subset)) {
    if (is.character(trait.subset) && is.character(trait.names)) {
      selected <- which(tolower(trait.names) %in% tolower(trait.subset))
      args <- c(args, "--traits", paste0("T", selected, collapse = ","))
    } else if (is.integer(trait.subset)) args <- c(args, "--trait-numbers", paste(trait.subset, collapse = ","))
    else args <- c(args, "--trait-subset-not-integer")
  }
  if (!missing(ld.matrix)) { .hyprcoloc_fast_matrix(ld.matrix, f("ld")); args <- c(args, "--ld", f("ld")) }
  if (!missing(trait.cor)) { .hyprcoloc_fast_matrix(trait.cor, f("cor")); args <- c(args, "--trait-cor", f("cor")) }
  if (!missing(sample.overlap)) { .hyprcoloc_fast_matrix(sample.overlap, f("overlap")); args <- c(args, "--sample-overlap", f("overlap")) }
  num <- function(x) format(as.numeric(x), digits = 17)
  if (!isTRUE(bb.alg)) args <- c(args, "--no-bb")
  if (!identical(bb.selection, "regional")) args <- c(args, "--bb-selection", bb.selection)
  if (!identical(reg.steps, 1)) args <- c(args, "--reg-steps", num(reg.steps))
  if (!identical(reg.thresh, "default")) args <- c(args, "--reg-thresh", num(reg.thresh))
  if (!identical(align.thresh, "default")) args <- c(args, "--align-thresh", num(align.thresh))
  args <- c(args, "--prior-1", num(prior.1), "--prior-c", num(prior.c))
  if (!is.null(prior.12)) args <- c(args, "--prior-12", num(prior.12))
  # Both bounds are checked even when sensitivity is off. Pass NA as NaN
  # so the program can apply its checks in order, including earlier errors.
  bound <- function(x) if (is.na(x)) "NaN" else num(x)
  args <- c(args, "--sense-1", bound(sense.1), "--sense-2", bound(sense.2))
  if (isTRUE(sensitivity)) args <- c(args, "--sensitivity")
  if (isTRUE(uniform.priors)) args <- c(args, "--uniform-priors")
  if (isTRUE(ind.traits)) args <- c(args, "--ind-traits")
  if (isTRUE(snpscores)) args <- c(args, "--snpscores")
  # the original draws the order of correlated traits with sample(): R's generator goes to the
  # program and comes back as the original would leave it
  independent <- all(trait.cor[lower.tri(trait.cor)] == 0) || isTRUE(ind.traits)
  if (exact && !independent) {
    if (!exists(".Random.seed", envir = globalenv())) stats::runif(1)
    writeLines(as.character(get(".Random.seed", envir = globalenv())), f("seed"))
    args <- c(args, "--random-seed", f("seed"))
  }
  .hyprcoloc_fast_run(args, program)
  if (exact && !independent) assign(".Random.seed", as.integer(readLines(f("seed"))), envir = globalenv())
  frame <- .hyprcoloc_fast_frame(f("out.results.tsv"))
  # Preserve logical columns of missing values and the "None" marker.
  restore <- function(x, labels) {
    use <- !is.na(x) & x != "None"
    parts <- strsplit(x[use], ", ", fixed = TRUE)
    x[use] <- vapply(parts, function(ids) toString(labels[as.integer(substring(ids, 2L))]), "")
    x
  }
  if (!missing(trait.names)) {
    for (n in c("traits", "dropped_trait")) {
      if (is.character(frame[[n]])) frame[[n]] <- restore(frame[[n]], trait.names)
    }
  }
  if (!missing(snp.id) && is.character(frame$candidate_snp)) {
    frame$candidate_snp <- restore(frame$candidate_snp, snp.id)
  }
  results <- list(results = frame)
  if (file.exists(f("out.snpscores.tsv"))) {
    s <- utils::read.delim(f("out.snpscores.tsv"), colClasses = "character", quote = "", check.names = FALSE)
    cols <- setdiff(names(s), "snp")
    # the scores carry the row names of effect.est where the original computes them in R
    rapid <- independent && identical(as.numeric(reg.steps), 1)
    nm <- if (rapid) rownames(effect.est) else NULL
    one <- function(col) { v <- as.numeric(s[[col]]); names(v) <- nm; v }
    if (identical(cols, "score")) results$snpscores <- one("score")
    else if (length(cols)) {
      k <- as.integer(sub("iteration_", "", cols)); sc <- vector("list", max(k))
      for (j in seq_along(cols)) sc[[k[j]]] <- one(cols[j])
      results$snpscores <- sc
    }
  }
  class(results) <- "hyprcoloc"
  results
}
