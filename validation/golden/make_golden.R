# Builds the bundled answer key (tier 1): small synthetic regions and what the pinned original
# (hyprcoloc 0.0.2 in R 4.3.3, see container/original) returns on them, for `cargo test` and
# `selftest` to check the port without R.
#   Rscript make_golden.R ../../tests/golden [rapid|ind|cor|opts|err|edge|cred|sens|pkg]...
# Run inside the container of the original. Nothing in tests/golden is edited by hand.
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "lib.R"))
a <- commandArgs(TRUE); root <- a[1]
ALL <- c("rapid", "ind", "cor", "opts", "err", "edge", "cred", "sens", "pkg")
parts <- if (length(a) > 1) a[-1] else ALL
dir.create(root, showWarnings = FALSE, recursive = TRUE)
pdf(NULL)

# ---- a region: Q variants, m traits ----------------------------------------------------------
# clusters: list of trait sets that share a causal variant; the other traits have none.
# rho: LD between neighbours (the LD matrix is rho^|i-j|). tc: correlation between the traits'
# estimates (NULL: independent). strength: the Z score of a causal variant.
region <- function(Q, m, seed, clusters = list(1:m), strength = 8, rho = 0.9, tc = NULL, style = "rs") {
  set.seed(seed)
  maf <- runif(Q, 0.02, 0.5)
  N <- round(runif(m, 3000, 60000))
  ld <- rho^abs(outer(seq_len(Q), seq_len(Q), "-"))
  L <- t(chol(ld + diag(1e-10, Q)))
  E <- matrix(rnorm(Q * m), Q, m)
  if (!is.null(tc)) E <- E %*% chol(tc)
  Z <- L %*% E
  causal <- integer(0)
  for (cl in clusters) { s <- sample.int(Q, 1); causal <- c(causal, s)
    for (k in cl) Z[, k] <- Z[, k] + strength * runif(1, 0.8, 1.3) * sample(c(-1, 1), 1) * ld[, s] }
  se <- sapply(seq_len(m), function(k) 1 / sqrt(2 * N[k] * maf * (1 - maf)))
  se <- matrix(se, Q, m)
  snp <- switch(style, rs = paste0("rs", sample.int(9e6, Q)), chrpos = paste0("chr3:", sort(sample.int(4e6, Q)) + 5e7), int = as.character(seq_len(Q)))
  snp <- make.unique(snp, sep = "~")
  tn <- paste0("T", seq_len(m))
  b <- as.data.frame(matrix(r6(Z * se), Q, m, dimnames = list(NULL, tn))); s <- as.data.frame(matrix(r6(se), Q, m, dimnames = list(NULL, tn)))
  list(betas = cbind(snp = snp, b, stringsAsFactors = FALSE), ses = cbind(snp = snp, s, stringsAsFactors = FALSE), ld = ld, tc = tc, causal = causal)
}
exch <- function(m, r) { x <- matrix(r, m, m); diag(x) <- 1; x }              # every pair of traits correlated by r
block <- function(m, k, r) { x <- diag(m); x[1:k, 1:k] <- r; diag(x) <- 1; x } # the first k traits correlated by r
mat_frame <- function(x, names) { d <- as.data.frame(matrix(r6(x), nrow(x), ncol(x), dimnames = list(NULL, names))); d }
arg <- function(...) { v <- list(...); v <- v[!vapply(v, is.null, TRUE)]
  if (!length(v)) return("")
  paste0(names(v), "=", vapply(v, function(x) if (is.character(x)) paste(x, collapse = ",") else paste(format(x, digits = 17), collapse = ","), ""), collapse = ";") }
num <- function(s) as.numeric(strsplit(as.character(s), ",", fixed = TRUE)[[1]])

# The arguments of hyprcoloc() from a spec (the same names as in calls.tsv) and the tables read
# back from their files.
hy_args <- function(sp, tb) {
  tn <- setdiff(names(tb$betas), "snp")
  B <- as.matrix(tb$betas[, tn, drop = FALSE]); S <- as.matrix(tb$ses[, tn, drop = FALSE])
  if (isTRUE(sp$dimnames == 0)) { dimnames(B) <- NULL; dimnames(S) <- NULL }
  al <- list(effect.est = B, effect.se = S)
  if (is.null(sp$names) || sp$names != 0) al$trait.names <- tn
  if (is.null(sp$snpid) || sp$snpid != 0) al$snp.id <- tb$betas$snp
  if (!is.null(sp$binary)) al$binary.outcomes <- num(sp$binary)
  if (!is.null(sp$subset)) al$trait.subset <- strsplit(sp$subset, ",", fixed = TRUE)[[1]]
  if (!is.null(sp$subset_int)) al$trait.subset <- as.integer(num(sp$subset_int))
  if (!is.null(sp$subset_dbl)) al$trait.subset <- num(sp$subset_dbl)
  if (!is.null(sp$ld)) al$ld.matrix <- unname(as.matrix(tb$ld))
  if (!is.null(sp$cor)) al$trait.cor <- unname(as.matrix(tb$tc))
  if (!is.null(sp$overlap)) al$sample.overlap <- unname(as.matrix(tb$ov))
  for (k in c("bb.alg", "sensitivity", "uniform.priors", "ind.traits", "snpscores", "equal.thresholds")) if (!is.null(sp[[k]])) al[[k]] <- sp[[k]] == 1
  if (!is.null(sp$bb.selection)) al$bb.selection <- sp$bb.selection
  for (k in c("reg.steps", "prior.1", "prior.12", "sense.1", "sense.2")) if (!is.null(sp[[k]])) al[[k]] <- as.numeric(sp[[k]])
  for (k in c("reg.thresh", "align.thresh", "prior.c")) if (!is.null(sp[[k]])) al[[k]] <- num(sp[[k]])
  al
}
# One case: the tables of a region and a list of calls. spec: list(fn =, seed =, and the arguments)
hy_case <- function(name, rg, specs, edit = NULL, ov = NULL) {
  dir <- new_case(root, name)
  if (!is.null(edit)) rg <- edit(rg)
  tn <- setdiff(names(rg$betas), "snp")
  tb <- list(betas = write_input(rg$betas, file.path(dir, "betas.tsv")), ses = write_input(rg$ses, file.path(dir, "ses.tsv")))
  if (any(vapply(specs, function(sp) !is.null(sp$ld), TRUE))) tb$ld <- write_input(mat_frame(rg$ld, paste0("v", seq_len(nrow(rg$ld)))), file.path(dir, "ld.tsv"), keep_bits = FALSE)
  if (!is.null(rg$tc)) tb$tc <- write_input(mat_frame(rg$tc, tn), file.path(dir, "traitcor.tsv"))
  if (!is.null(ov)) tb$ov <- write_input(mat_frame(ov, tn), file.path(dir, "overlap.tsv"))
  calls <- list()
  for (nm in names(specs)) { sp <- specs[[nm]]; fn <- if (is.null(sp$fn)) "hyprcoloc" else sp$fn
    al <- hy_args(sp, tb)
    if (!is.null(sp$seed)) set.seed(sp$seed)
    lines <- if (fn == "hyprcoloc") run_original(nm, do.call(hyprcoloc, al))
      else if (fn == "cred.sets") { res <- suppressWarnings(do.call(hyprcoloc, c(al, list(snpscores = TRUE)))); run_original(nm, cred.sets(res, value = as.numeric(sp$value))) }
      else if (fn == "sensitivity.plot") run_original(nm, do.call(sensitivity.plot, c(al, list(similarity.matrix = TRUE)))[[2]])
      else stop(fn)
    writeLines(lines, file.path(dir, "expected", paste0(nm, ".txt")))
    keep <- sp[setdiff(names(sp), c("fn", "seed"))]
    calls[[nm]] <- list(fn = fn, seed = sp$seed, args = do.call(arg, keep))
  }
  save_calls(dir, calls)
}
s <- function(...) list(...)

# ---- the default path: independent traits, one regional step ("rapid") ------------------------
if ("rapid" %in% parts) {
  i <- 0
  for (cl in list(list(1:5), list(1:3, 4:5), list(1:2, 3:4, 5:6), list(), list(1:2), list(2:9))) for (style in c("rs", "chrpos")) { i <- i + 1
    m <- max(6, unlist(cl)) + (i %% 3); Q <- c(40, 120, 300)[1 + i %% 3]
    hy_case(sprintf("rapid_%02d", i), region(Q, m, 200 + i, cl, strength = c(8, 5, 14)[1 + i %% 3], style = style), list(
      default = s(),
      snpscores = s(snpscores = 1),
      nonames = s(names = 0, snpid = 0),
      binary = s(binary = paste(rep(c(1, 0, 0), length.out = m), collapse = ",")),
      align = s(bb.selection = "align"),
      regonly = s(bb.selection = "reg.only", reg.thresh = 0.9),
      regonly_low = s(bb.selection = "reg.only"),
      nobb = s(bb.alg = 0, snpscores = 1),
      thresh = s(reg.thresh = 0.6, align.thresh = 0.8),
      thresh9 = s(reg.thresh = 0.95, align.thresh = 0.95),
      prior = s(prior.1 = 1e-5, prior.c = 0.05),
      prior12 = s(prior.12 = 1e-6),
      uniform = s(uniform.priors = 1, snpscores = 1),
      uniform_nobb = s(uniform.priors = 1, bb.alg = 0),
      subset = s(subset = "T2,T1,T4"),
      subset_int = s(subset_int = "1,3,4,5")))
  }
  # many traits, as in the package's vignette
  hy_case("rapid_many", region(150, 60, 77, list(1:20, 21:30, 31:33, 40:41)), list(default = s(snpscores = 1), align = s(bb.selection = "align"), uniform = s(uniform.priors = 1), nobb = s(bb.alg = 0)))
}

# ---- independent traits, other regional steps: the sums at 120 bits and the C++ routines ------
if ("ind" %in% parts) {
  i <- 0
  for (cl in list(list(1:4), list(1:2, 3:5), list(), list(1:3, 5:6))) { i <- i + 1
    m <- 6 + (i %% 2); Q <- c(30, 75)[1 + i %% 2]
    hy_case(sprintf("ind_%02d", i), region(Q, m, 300 + i, cl, strength = c(7, 12)[1 + i %% 2]), list(
      steps0 = s(reg.steps = 0, snpscores = 1),
      steps2 = s(reg.steps = 2, snpscores = 1),
      steps3 = s(reg.steps = 3),
      stepsm = s(reg.steps = m),
      steps2_align = s(reg.steps = 2, bb.selection = "align"),
      steps2_regonly = s(reg.steps = 2, bb.selection = "reg.only", reg.thresh = 0.9),
      steps2_nobb = s(reg.steps = 2, bb.alg = 0, snpscores = 1),
      steps0_nobb = s(reg.steps = 0, bb.alg = 0),
      steps2_uniform = s(reg.steps = 2, uniform.priors = 1),
      steps2_binary = s(reg.steps = 2, binary = paste(rep(c(0, 1), length.out = m), collapse = ",")),
      steps2_prior = s(reg.steps = 2, prior.1 = 1e-3, prior.c = 0.1),
      sens = s(sensitivity = 1),
      sens13 = s(sensitivity = 1, sense.1 = 1, sense.2 = 3),
      sens02 = s(sensitivity = 1, sense.1 = 0, sense.2 = 2),
      ind_forced = s(ind.traits = 1, reg.steps = 2)))
  }
}

# ---- correlated traits: Cholesky factors per variant and per pair of variants, and sample() ---
if ("cor" %in% parts) {
  i <- 0
  for (tcf in list(function(m) exch(m, 0.3), function(m) block(m, 3, 0.6), function(m) exch(m, 0.05), function(m) block(m, 2, -0.4))) for (cl in list(list(1:3), list(1:2, 3:4), list())) { i <- i + 1
    m <- c(4, 5, 6, 3)[1 + i %% 4]; Q <- c(12, 25, 40)[1 + i %% 3]
    cl <- lapply(cl, function(x) x[x <= m]); cl <- cl[vapply(cl, length, 1L) > 1]
    tc <- tcf(m)
    hy_case(sprintf("cor_%02d", i), region(Q, m, 400 + i, cl, strength = c(7, 11)[1 + i %% 2], tc = tc),
      ov = if (i %% 3 == 0) exch(m, 0.5) else NULL, list(
      default = s(cor = 1, seed = 1, snpscores = 1),
      seed2 = s(cor = 1, seed = 2),
      seed3 = s(cor = 1, seed = 3),
      ld = s(cor = 1, ld = 1, seed = 1, snpscores = 1),
      overlap = if (i %% 3 == 0) s(cor = 1, overlap = 1, seed = 4) else s(cor = 1, seed = 4),
      align = s(cor = 1, ld = 1, bb.selection = "align", seed = 5),
      regonly = s(cor = 1, bb.selection = "reg.only", reg.thresh = 0.9, seed = 6),
      nobb = s(cor = 1, ld = 1, bb.alg = 0, seed = 7, snpscores = 1),
      steps0 = s(cor = 1, reg.steps = 0, seed = 8),
      steps2 = s(cor = 1, ld = 1, reg.steps = 2, seed = 9, snpscores = 1),
      uniform = s(cor = 1, uniform.priors = 1, seed = 10),
      binary = s(cor = 1, binary = paste(rep(c(1, 0), length.out = m), collapse = ","), seed = 11),
      ind = s(cor = 1, ind.traits = 1, seed = 12),
      sens = s(cor = 1, sensitivity = 1, seed = 13),
      subset = s(cor = 1, ld = 1, subset = "T1,T2,T3", seed = 14)))
  }
}

# ---- thresholds and priors over a grid, on one region of each kind ---------------------------
if ("opts" %in% parts) {
  grid <- list(); k <- 0
  for (rt in c(0.5, 0.6, 0.75, 0.9, 0.99)) for (at in c(0.5, 0.7, 0.95)) for (pc in c(0.02, 0.005, 0.2)) { k <- k + 1
    grid[[sprintf("g%02d", k)]] <- s(reg.thresh = rt, align.thresh = at, prior.c = pc) }
  hy_case("opts_rapid", region(80, 8, 501, list(1:3, 4:6)), grid)
  hy_case("opts_ind", region(50, 6, 502, list(1:3, 4:5)), lapply(grid, function(g) c(g, list(reg.steps = 2))))
  hy_case("opts_cor", region(20, 5, 503, list(1:3), tc = exch(5, 0.25)), lapply(seq_along(grid), function(j) c(grid[[j]], list(cor = 1, ld = 1, seed = j))) |> setNames(names(grid)))
  ug <- list(); k <- 0
  for (rt in c(0.6, 0.7, 0.9)) for (at in c(0.6, 0.7, 0.9)) { k <- k + 1; ug[[sprintf("u%02d", k)]] <- s(uniform.priors = 1, reg.thresh = rt, align.thresh = at) }
  hy_case("opts_uniform", region(60, 7, 504, list(1:4)), ug)
}

# ---- what stops the original, and what it only warns about ----------------------------------
if ("err" %in% parts) {
  rg <- region(30, 5, 601, list(1:3))
  hy_case("err_args", rg, list(
    reg_low = s(reg.thresh = 0.4), align_low = s(align.thresh = 0.3), uniform_low = s(uniform.priors = 1, reg.thresh = 0.55),
    low_nobb = s(reg.thresh = 0.4, bb.alg = 0), steps_big = s(reg.steps = 9), steps_neg = s(reg.steps = -1), steps_frac = s(reg.steps = 1.5),
    sense_order = s(sensitivity = 1, sense.1 = 2, sense.2 = 2), sense_big = s(sensitivity = 1, sense.1 = 1, sense.2 = 9),
    subset_dbl = s(subset_dbl = "1,2"), subset_unknown = s(subset = "T1,Tx"), subset_one = s(subset = "T1"), subset_none = s(subset = "Ta,Tb"),
    subset_nonames = s(subset = "T1,T2", names = 0), subset_case = s(subset = "t1,T3,t2"),
    regonly_warn = s(bb.selection = "reg.only", reg.thresh = 0.6), selection_other = s(bb.selection = "Regional"), selection_bad = s(bb.selection = "nothing"),
    binary_bad = s(binary = "0,1,2,0,0"), prior12 = s(prior.12 = 0.5), prior_c1 = s(prior.c = 1), prior_c0 = s(prior.c = 0), prior1_0 = s(prior.1 = 0)))
  hy_case("err_na_beta", rg, list(default = s()), edit = function(r) { r$betas$T2[4] <- NA; r })
  hy_case("err_na_se", rg, list(default = s()), edit = function(r) { r$ses$T3[1] <- NA; r })
  hy_case("err_se_zero", rg, list(default = s()), edit = function(r) { r$ses$T1[7] <- 0; r })
  hy_case("err_se_neg", rg, list(default = s(), steps2 = s(reg.steps = 2)), edit = function(r) { r$ses$T1[7] <- -r$ses$T1[7]; r })
  hy_case("err_cor_na", region(15, 4, 602, list(1:2), tc = exch(4, 0.2)), list(default = s(cor = 1, seed = 1)), edit = function(r) { r$tc[2, 1] <- NA; r })
  # a trait correlation matrix that is not positive definite: the Cholesky factors hold NaN
  hy_case("err_cor_singular", region(15, 4, 603, list(1:3), tc = exch(4, 0.2)), list(default = s(cor = 1, seed = 1), nobb = s(cor = 1, bb.alg = 0, seed = 2), steps0 = s(cor = 1, reg.steps = 0, seed = 3)),
          edit = function(r) { r$tc[1, 2] <- r$tc[2, 1] <- 1; r })
  hy_case("err_cor_indefinite", region(15, 4, 604, list(1:3), tc = exch(4, 0.2)), list(default = s(cor = 1, seed = 1), nobb = s(cor = 1, bb.alg = 0, seed = 2)),
          edit = function(r) { r$tc[1, 2] <- r$tc[2, 1] <- 1.4; r })
}

# ---- small, tied and extreme input ------------------------------------------------------------
if ("edge" %in% parts) {
  both <- function(extra = list()) list(default = c(s(snpscores = 1), extra), steps2 = c(s(reg.steps = 2, snpscores = 1), extra), nobb = c(s(bb.alg = 0), extra), steps0_nobb = c(s(reg.steps = 0, bb.alg = 0), extra))
  hy_case("edge_two_traits", region(25, 2, 701, list(1:2)), both())
  hy_case("edge_two_traits_cor", region(25, 2, 702, list(1:2), tc = exch(2, 0.4)), list(default = s(cor = 1, seed = 1, snpscores = 1), ld = s(cor = 1, ld = 1, seed = 2), nobb = s(cor = 1, bb.alg = 0, seed = 3), uniform = s(cor = 1, uniform.priors = 1, seed = 4)))
  hy_case("edge_three_snps", region(3, 4, 703, list(1:3)), both())
  hy_case("edge_two_snps", region(2, 3, 704, list(1:3)), both())
  hy_case("edge_two_snps_cor", region(2, 3, 705, list(1:3), tc = exch(3, 0.3)), list(default = s(cor = 1, seed = 1), nobb = s(cor = 1, bb.alg = 0, seed = 1)))
  hy_case("edge_one_trait", region(20, 1, 706, list()), both())
  hy_case("edge_one_snp", region(1, 3, 707, list()), both())
  # every trait the same column: ties in every maximum
  hy_case("edge_identical_traits", region(30, 5, 708, list(1:5)), both(), edit = function(r) { for (k in 2:5) { r$betas[[k + 1]] <- r$betas[[2]]; r$ses[[k + 1]] <- r$ses[[2]] }; r })
  hy_case("edge_identical_snps", region(30, 5, 709, list(1:5)), both(), edit = function(r) { r$betas[2:30, -1] <- r$betas[rep(1, 29), -1]; r$ses[2:30, -1] <- r$ses[rep(1, 29), -1]; r })
  hy_case("edge_zero_betas", region(30, 4, 710, list()), both(), edit = function(r) { r$betas[, -1] <- 0; r })
  # Z scores in the hundreds: exp() of the sums leaves the range of a double
  hy_case("edge_huge", region(40, 5, 711, list(1:3, 4:5), strength = 150), c(both(), list(align = s(bb.selection = "align"), regonly = s(bb.selection = "reg.only", reg.thresh = 0.9))))
  hy_case("edge_huge_cor", region(15, 4, 712, list(1:3), strength = 120, tc = exch(4, 0.3)), list(default = s(cor = 1, seed = 1, snpscores = 1), nobb = s(cor = 1, bb.alg = 0, seed = 1), steps0 = s(cor = 1, reg.steps = 0, seed = 2)))
  hy_case("edge_enormous", region(40, 5, 713, list(1:5), strength = 4000), both())
  hy_case("edge_tiny_se", region(30, 4, 714, list(1:4)), both(), edit = function(r) { r$ses[, -1] <- r$ses[, -1] * 1e-150; r$betas[, -1] <- r$betas[, -1] * 1e-150; r })
  hy_case("edge_huge_se", region(30, 4, 715, list(1:4)), both(), edit = function(r) { r$ses[, -1] <- r$ses[, -1] * 1e150; r })
  hy_case("edge_duplicate_snps", region(30, 4, 716, list(1:4)), c(both(), list(subset = s(subset = "T1,T2"))), edit = function(r) { r$betas$snp[5] <- r$ses$snp[5] <- r$betas$snp[4]; r })
  hy_case("edge_weak", region(60, 6, 717, list(1:6), strength = 2.5), both())
  hy_case("edge_null_many", region(60, 12, 718, list(), strength = 0), both())
}

# ---- credible sets ---------------------------------------------------------------------------
if ("cred" %in% parts) {
  i <- 0
  for (cl in list(list(1:4), list(1:2, 3:5), list(), list(1:3))) { i <- i + 1
    rg <- region(c(25, 60, 150)[1 + i %% 3], 6, 800 + i, cl, strength = c(6, 9, 4)[1 + i %% 3], rho = c(0.95, 0.6)[1 + i %% 2])
    hy_case(sprintf("cred_%02d", i), rg, list(c95 = s(fn = "cred.sets", value = 0.95), c50 = s(fn = "cred.sets", value = 0.5), c99 = s(fn = "cred.sets", value = 0.99), c999 = s(fn = "cred.sets", value = 0.9999),
      c0 = s(fn = "cred.sets", value = 0), c1 = s(fn = "cred.sets", value = 1), steps2 = s(fn = "cred.sets", value = 0.95, reg.steps = 2), nobb = s(fn = "cred.sets", value = 0.95, bb.alg = 0),
      uniform = s(fn = "cred.sets", value = 0.9, uniform.priors = 1)))
  }
  hy_case("cred_cor", region(20, 4, 810, list(1:3), tc = exch(4, 0.3)), list(c95 = s(fn = "cred.sets", value = 0.95, cor = 1, seed = 1), c80 = s(fn = "cred.sets", value = 0.8, cor = 1, ld = 1, seed = 2)))
}

# ---- the matrix behind sensitivity.plot ----------------------------------------------------
if ("sens" %in% parts) {
  i <- 0
  for (cl in list(list(1:4), list(1:2, 3:5), list(1:3, 4:6))) { i <- i + 1
    hy_case(sprintf("sens_%02d", i), region(c(40, 80)[1 + i %% 2], 6, 900 + i, cl, strength = c(5, 7)[1 + i %% 2]), list(
      default = s(fn = "sensitivity.plot"),
      equal = s(fn = "sensitivity.plot", equal.thresholds = 1),
      grid = s(fn = "sensitivity.plot", reg.thresh = "0.5,0.7,0.9", align.thresh = "0.6,0.9", prior.c = "0.02,0.002"),
      prior12 = s(fn = "sensitivity.plot", prior.12 = 1e-6),
      steps2 = s(fn = "sensitivity.plot", reg.steps = 2, reg.thresh = "0.6,0.8", align.thresh = "0.7", prior.c = "0.02"),
      regonly = s(fn = "sensitivity.plot", bb.selection = "reg.only", reg.thresh = "0.9,0.95"),
      uniform = s(fn = "sensitivity.plot", uniform.priors = 1, reg.thresh = "0.7,0.9", align.thresh = "0.7,0.9"),
      subset = s(fn = "sensitivity.plot", subset = "T1,T2,T3,T4"),
      nonames = s(fn = "sensitivity.plot", names = 0)))
  }
  hy_case("sens_cor", region(15, 4, 910, list(1:3), tc = exch(4, 0.3)), list(default = s(fn = "sensitivity.plot", cor = 1, ind.traits = 0, seed = 1, reg.thresh = "0.6,0.8", align.thresh = "0.6,0.8", prior.c = "0.02,0.01"),
    ind = s(fn = "sensitivity.plot", cor = 1, seed = 2)))
}

# ---- the data set of the package, with the calls of its vignette ---------------------------
if ("pkg" %in% parts) {
  B <- hyprcoloc::test.betas; S <- hyprcoloc::test.ses
  tn <- paste0("T", seq_len(ncol(B))); snp <- rownames(B)
  pk <- function(rows) list(betas = cbind(snp = snp[rows], as.data.frame(matrix(r6(B[rows, ]), length(rows), dimnames = list(NULL, tn))), stringsAsFactors = FALSE),
             ses = cbind(snp = snp[rows], as.data.frame(matrix(r6(S[rows, ]), length(rows), dimnames = list(NULL, tn))), stringsAsFactors = FALSE),
             ld = hyprcoloc::test.ld[rows, rows], tc = hyprcoloc::test.corr)
  hy_case("pkg_vignette", pk(seq_len(nrow(B))), list(
    default = s(), binary = s(binary = paste(c(1, 1, rep(0, ncol(B) - 2)), collapse = ",")), subset = s(subset = "T1,T2"), snpscores = s(snpscores = 1),
    cred = s(fn = "cred.sets", value = 0.95), regional = s(bb.selection = "regional"), align = s(bb.selection = "align"), nobb = s(bb.alg = 0),
    regonly = s(bb.selection = "reg.only", reg.thresh = 0.9), prior = s(prior.1 = 1e-10, prior.c = 0.02), uniform = s(uniform.priors = 1),
    sens = s(fn = "sensitivity.plot", reg.thresh = "0.6,0.7,0.8,0.9", align.thresh = "0.6,0.7,0.8,0.9", prior.c = "0.05,0.02,0.01,0.005"),
    steps2 = s(reg.steps = 2, snpscores = 1), steps0 = s(reg.steps = 0)))
  # the trait correlation and the LD matrix of the package, on the 120 variants around the strongest one
  top <- which.max(rowSums((B / S)^2)); rows <- max(1, top - 60):min(nrow(B), top + 59)
  hy_case("pkg_correlated", pk(rows), list(
    cor = s(cor = 1, seed = 1, snpscores = 1), cor_ld = s(cor = 1, ld = 1, seed = 1), cor_nobb = s(cor = 1, ld = 1, bb.alg = 0, seed = 2),
    cor_align = s(cor = 1, ld = 1, bb.selection = "align", seed = 3), cor_steps2 = s(cor = 1, reg.steps = 2, seed = 4), cred = s(fn = "cred.sets", value = 0.95, cor = 1, ld = 1, seed = 5)))
}
cat("answer key written to", root, "\n")
