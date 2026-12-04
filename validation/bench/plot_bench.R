# Charts of the benchmarks, as hand-written SVG in a light and a dark version (docs/img/).
# Usage: Rscript plot_bench.R <campaign runs.tsv> <scaling runs.tsv> <output directory>
# Times are CPU seconds (user plus system). The runs tables are written by collect_runs.py.
a <- commandArgs(trailingOnly = TRUE)
camp <- read.delim(a[1], stringsAsFactors = FALSE); scal <- read.delim(a[2], stringsAsFactors = FALSE); out <- a[3]
theme <- list(light = list(bg = "#ffffff", text = "#1f2328", sub = "#59636e", grid = "#e7e7e4", stock = "#898781", fast = "#2a78d6", fast4 = "#7fb2ee"),
              dark  = list(bg = "#0d1117", text = "#f0f6fc", sub = "#9198a1", grid = "#30363d", stock = "#898781", fast = "#3987e5", fast4 = "#1f4f8f"))
fmt <- function(v) formatC(v, format = "fg", digits = 3, big.mark = ",", flag = "")

# Line chart with both axes on a log scale. series: list of list(name, colour key, x, y).
line_chart <- function(name, title, subtitle, series, xlab, unit, alt) {
    series <- lapply(series, function(s) { o <- order(s$x); k <- is.finite(s$y[o]) & s$y[o] > 0; s$x <- s$x[o][k]; s$y <- s$y[o][k]; s })
    series <- series[vapply(series, function(s) length(s$x) > 0, TRUE)]
    xs <- unlist(lapply(series, `[[`, "x")); ys <- unlist(lapply(series, `[[`, "y"))
    W <- 760; H <- 380; x0 <- 62; x1 <- 740; y0 <- 324; y1 <- 84
    lx <- range(log10(xs)); ly <- c(floor(min(log10(ys))), ceiling(max(log10(ys))))
    if (diff(lx) == 0) lx <- lx + c(-0.5, 0.5)
    px <- function(x) x0 + (log10(x) - lx[1]) / diff(lx) * (x1 - x0)
    py <- function(y) y0 - (log10(y) - ly[1]) / diff(ly) * (y0 - y1)
    for (mode in names(theme)) {
        t <- theme[[mode]]
        s <- sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" role="img" aria-label="%s" font-family="-apple-system,BlinkMacSystemFont,\'Segoe UI\',\'Noto Sans\',Helvetica,Arial,sans-serif">', W, H, W, H, alt)
        s <- c(s, sprintf('<rect width="%d" height="%d" fill="%s"/>', W, H, t$bg),
               sprintf('<text x="0" y="22" font-size="17" font-weight="600" fill="%s">%s</text>', t$text, title),
               sprintf('<text x="0" y="44" font-size="13" fill="%s">%s</text>', t$sub, subtitle))
        lxpos <- 0
        for (q in series) {
            s <- c(s, sprintf('<rect x="%.0f" y="58" width="12" height="12" rx="2" fill="%s"/><text x="%.0f" y="69" font-size="13" fill="%s">%s</text>', lxpos, t[[q$col]], lxpos + 18, t$text, q$name))
            lxpos <- lxpos + 34 + 7.2 * nchar(q$name)
        }
        for (e in seq(ly[1], ly[2])) {
            y <- py(10^e)
            s <- c(s, sprintf('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="1"/><text x="%d" y="%.1f" font-size="12" fill="%s" text-anchor="end">%s %s</text>', x0, y, x1 + 10, y, t$grid, x0 - 8, y + 4, t$sub, fmt(10^e), unit))
        }
        for (x in sort(unique(xs))) s <- c(s, sprintf('<text x="%.1f" y="%d" font-size="12" fill="%s" text-anchor="middle">%s</text>', px(x), y0 + 20, t$sub, fmt(x)))
        s <- c(s, sprintf('<text x="%d" y="%d" font-size="12" fill="%s" text-anchor="middle">%s</text>', (x0 + x1) %/% 2, y0 + 42, t$sub, xlab))
        for (q in series) {
            s <- c(s, sprintf('<polyline fill="none" stroke="%s" stroke-width="2" points="%s"/>', t[[q$col]], paste(sprintf("%.1f,%.1f", px(q$x), py(q$y)), collapse = " ")),
                   sprintf('<circle cx="%.1f" cy="%.1f" r="3.5" fill="%s"/>', px(q$x), py(q$y), t[[q$col]]))
        }
        # the last value of each line, written above its point; labels that would collide are moved apart
        ex <- vapply(series, function(q) px(q$x[length(q$x)]), 0); ev <- vapply(series, function(q) q$y[length(q$y)], 0)
        ey <- py(ev) - 9; o <- order(ey)
        if (length(ev) > 2) ey[which.min(ev)] <- py(min(ev)) + 18      # the lowest of three lines is labelled below its point
        for (i in seq_along(o)[-1]) if (ey[o[i]] - ey[o[i - 1]] < 14 && abs(ex[o[i]] - ex[o[i - 1]]) < 60) ey[o[i]] <- py(ev[o[i]]) + 18
        s <- c(s, sprintf('<text x="%.1f" y="%.1f" font-size="12" fill="%s" text-anchor="end">%s %s</text>', ex, ey, t$text, fmt(ev), unit))
        writeLines(paste(c(s, "</svg>"), collapse = ""), file.path(out, sprintf("%s-%s.svg", name, mode)))
    }
}
bar_chart <- function(name, rows, alt) {
    W <- 760; H <- 80 * length(rows); x0 <- 0; x1 <- 470
    for (mode in names(theme)) {
        t <- theme[[mode]]
        s <- c(sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" role="img" aria-label="%s" font-family="-apple-system,BlinkMacSystemFont,\'Segoe UI\',\'Noto Sans\',Helvetica,Arial,sans-serif">', W, H, W, H, alt),
               sprintf('<rect width="%d" height="%d" fill="%s"/>', W, H, t$bg))
        for (i in seq_along(rows)) { r <- rows[[i]]; y <- 8 + (i - 1) * 80; w <- max(3, (x1 - x0) * r$fast / r$stock)
            s <- c(s, sprintf('<text x="0" y="%d" font-size="14" font-weight="600" fill="%s">%s</text><text x="%d" y="%d" font-size="12" fill="%s" text-anchor="end">%s</text>', y + 12, t$text, r$name, W, y + 12, t$sub, r$what),
                   sprintf('<rect x="%d" y="%d" width="%d" height="18" rx="3" fill="%s"/><text x="%d" y="%d" font-size="12" fill="%s">%s %s</text>', x0, y + 20, x1 - x0, t$stock, x1 + 8, y + 33, t$sub, r$stock_label, fmt_big(r$stock, r$unit)),
                   sprintf('<rect x="%d" y="%d" width="%.1f" height="18" rx="3" fill="%s"/><text x="%.1f" y="%d" font-size="12" fill="%s">hyprcoloc_fast %s</text><text x="%d" y="%d" font-size="14" font-weight="600" fill="%s" text-anchor="end">%s× less</text>',
                           x0, y + 42, w, t$fast, x0 + w + 8, y + 55, t$text, fmt_big(r$fast, r$unit), W, y + 55, t$fast, formatC(r$stock / r$fast, format = "fg", digits = 2))) }
        writeLines(paste(c(s, "</svg>"), collapse = ""), file.path(out, sprintf("%s-%s.svg", name, mode)))
    }
}
fmt_big <- function(v, unit) if (v >= 7200) sprintf("%.1f h", v / 3600) else if (v >= 120) sprintf("%.0f min", v / 60) else sprintf("%.0f s", v)
ORIG <- "hyprcoloc 0.0.2"; FAST <- "hyprcoloc_fast"; EXACT <- "hyprcoloc_fast --exact"
get <- function(d, set, program, col = "cpu_s") { v <- d[d$set == set & d$program == program, col]; if (length(v)) v[1] else NA }
# 1: the totals of the public campaign
sets <- list(c("many200", "One region, many traits (200 regions, 7 to 303 traits)"),
             c("pairs", "Many regions, a few traits (2,396 regions, 5 to 7 traits)"),
             c("corlong", "Correlated traits, no LD matrix (800 regions, 4 GWAS)"),
             c("cor", "Correlated traits with the LD matrix (800 regions, 4 GWAS)"))
rows <- lapply(sets, function(s) list(name = s[2], what = "CPU time, one thread", stock = get(camp, s[1], ORIG), fast = get(camp, s[1], FAST), stock_label = "fread + hyprcoloc() in R", unit = "s"))
bar_chart("speedup", rows, sprintf("CPU time of a pipeline in R with hyprcoloc 0.0.2 against hyprcoloc_fast: %s", paste(vapply(rows, function(r) sprintf("%s: %.0f s against %.1f s", r$name, r$stock, r$fast), ""), collapse = "; ")))
cat(vapply(rows, function(r) sprintf("speedup chart: %s: %.1f / %.2f s = %.1f times\n", r$name, r$stock, r$fast, r$stock / r$fast), ""))
# 2: scaling; a series is the sets named SERIES_VALUE
series <- function(name, col, scale = 1) {
    k <- scal[startsWith(scal$set, paste0(name, "_")), ]; k$x <- as.numeric(sub(".*_", "", k$set))
    # a run under 0.01 s of CPU time is drawn at 0.01 s
    lapply(list(c(ORIG, "stock", "hyprcoloc 0.0.2 in R"), c(EXACT, "fast4", "hyprcoloc_fast --exact"), c(FAST, "fast", "hyprcoloc_fast")), function(p) { q <- k[k$program == p[1], ]; list(name = p[3], col = p[2], x = q$x, y = pmax(q[[col]] * scale, if (col == "cpu_s") 0.01 else 0)) })
}
charts <- list(c("traits", "traits", "independent traits, a region of 1,000 variants"), c("variants", "variants", "20 independent traits"),
               c("cor", "variants", "5 correlated traits, no LD matrix"), c("corld", "variants", "5 correlated traits and the LD matrix"), c("cortraits", "correlated traits", "correlated traits, a region of 200 variants, no LD matrix"))
for (ch in charts) {
    line_chart(sprintf("bench_%s_time", ch[1]), sprintf("CPU time of one region as the number of %s grows", ch[2]), sprintf("CPU seconds of a whole run, one thread (under 0.01 s drawn at 0.01 s); %s", ch[3]), series(ch[1], "cpu_s"), ch[2], "s",
               sprintf("CPU time of one region by number of %s (%s): hyprcoloc in R against hyprcoloc_fast in both modes", ch[2], ch[3]))
    line_chart(sprintf("bench_%s_memory", ch[1]), sprintf("Peak memory of one region as the number of %s grows", ch[2]), sprintf("MB; %s", ch[3]), series(ch[1], "peak_mb"), ch[2], "MB",
               sprintf("Peak memory of one region by number of %s (%s): hyprcoloc in R against hyprcoloc_fast in both modes", ch[2], ch[3]))
}
