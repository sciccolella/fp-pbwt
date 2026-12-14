#!/usr/bin/env Rscript
# plot_150k.R -- figures of the benchmarks on the 150k-haplotype panel (ggplot2).
#
# usage: Rscript plots/plot_150k.R DATA_DIR OUT_DIR
#   Needs R with ggplot2, ggpattern, dplyr, scales and ragg.
#   DATA_DIR holds the four CSV files written by experiments/summary/summarize.py (family 150k); OUT_DIR receives
#   fig_150k_external, fig_150k_external_long, fig_150k_internal and fig_150k_scaling, each as .png (300 dpi) and .pdf.
#
# Input CSV files (time = median of the timed repetitions, error bars = min-max of the repetitions, RSS = max over repetitions):
#   plot_data_external.csv            Q,tool,bar,P,total_s,segments,peak_rss_GB,index_s,conv_s,query_s,query_min_s,query_max_s
#       external SMEMs; tool = fp-pbwt | Durbin | muPBWT; bar = q (query only) | iq (index build [+ query conversion] + query)
#   plot_data_scaling.csv             kind,tool,P,wall_s,wall_min_s,wall_max_s,peak_rss_GB,Q
#       thread scaling of the query phase; kind = external | internal; tool = fp-pbwt | muPBWT | parallel_pbwt; Q empty for internal
#   plot_data_internal_grouped.csv    setting,tool,P,wall_s,wall_min_s,wall_max_s,peak_rss_GB
#       internal matches; setting = S (set-maximal) | L<n> (long matches of length n);
#       tool = fp-pbwt | parallel_pbwt | Durbin pbwt (single thread)
#   plot_data_external_long_grouped.csv   Q,L,tool,P,index_s,query_s,total_s,query_min_s,query_max_s,peak_rss_GB
#       external long matches; tool = fp-pbwt | Syllable - query only | Syllable - index + query
# The algorithm of fp-pbwt is called "fillpar" in the figures. Axis ranges, breaks and legends are derived from the data.
suppressMessages({library(ggplot2); library(ggpattern); library(dplyr)})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) { message("usage: Rscript plot_150k.R DATA_DIR OUT_DIR"); quit(status = 2) }
indir <- args[1]
outdir <- args[2]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

rd <- function(f) {
  path <- file.path(indir, f)
  if (!file.exists(path)) { message("error: input file not found: ", path); quit(status = 1) }
  read.csv(path, stringsAsFactors = FALSE)
}

# ---- style helpers
# Okabe-Ito tool colors
COL <- c(fp = "#0072B2", syl = "#D55E00", ppbwt = "#56B4E9", durbin = "#E69F00", mupbwt = "#009E73")
shade <- function(hex, f) {                      # blend towards white, f = 1 the color itself
  v <- col2rgb(hex)[, 1]
  rgb(255 - (255 - v[1]) * f, 255 - (255 - v[2]) * f, 255 - (255 - v[3]) * f, maxColorValue = 255)
}
fmt_t <- function(s) ifelse(s >= 10, sprintf("%d", round(s)), sprintf("%.1f", s))
fmt_g <- function(g) ifelse(g >= 10, sprintf("%.0f", g), ifelse(g >= 1, sprintf("%.1f", g), sprintf("%.2f", g)))
big <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)

theme_ms <- theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 11),
        panel.grid.major.x = element_line(colour = "#dddddd", linewidth = 0.3), axis.line.y = element_blank(),
        axis.ticks.y = element_blank(), axis.text.y = element_text(size = 10, colour = "black"),
        legend.position = "bottom", legend.title = element_blank(), legend.key.size = unit(0.5, "cm"),
        legend.text = element_text(size = 10), panel.spacing.x = unit(0.5, "cm"),
        plot.caption = element_blank(), plot.title = element_blank())
theme_ms2 <- theme_ms + theme(strip.text = element_text(hjust = 0, face = "plain", size = 12), axis.text.x = element_text(size = 10))

lev <- c("Wall time (s)", "Peak RSS (GB)")
panel_lab <- as_labeller(c("Wall time (s)" = "(a) Time", "Peak RSS (GB)" = "(b) Peak memory"))
facet_ab <- function() facet_wrap(~panel, scales = "free_x", labeller = panel_lab)
fac <- function(z) { z$panel <- factor(z$panel, levels = lev); z }
# left edge of a log axis: the 1-2-5 value just below min(x) / h (h = headroom for the bars)
nice_floor <- function(x, h) {
  t <- min(x, na.rm = TRUE) / h; e <- 10^floor(log10(t)); m <- c(1, 2, 5)
  m[max(which(m * e <= t * (1 + 1e-9)))] * e
}
# black vertical axis line at the left edge of every panel
vlines <- function(f1, f2) geom_vline(data = data.frame(panel = factor(lev, levels = lev), x = c(f1, f2)), aes(xintercept = x), linewidth = 0.4)
xlog <- function() scale_x_log10(name = NULL, expand = expansion(mult = c(0, 0.02)), labels = scales::label_number(big.mark = ",", drop0trailing = TRUE))
# groups with a bold header row on top; rows run top to bottom, y is flipped so first = highest
row_layout <- function(g, gap = 0.6, hdr_h = 1, step = 1) {
  g <- as.character(g); pos <- numeric(length(g)); hp <- c(); hl <- c(); p <- 0
  for (gl in unique(g)) { hp <- c(hp, p); hl <- c(hl, gl); p <- p + hdr_h; i <- which(g == gl); pos[i] <- p + (seq_along(i) - 1) * step; p <- p + length(i) * step + gap }
  top <- p - gap
  list(y = top - pos, hy = top - hp, hl = hl, top = top)
}
yaxis_tk <- function(y, lab) { TK <- data.frame(y = y, lab = lab); TK <- TK[!duplicated(TK), ]; TK[order(TK$y), ] }
yaxis <- function(TK) scale_y_continuous(breaks = TK$y, labels = TK$lab, expand = expansion(add = 0.35))
# bold group headers right-aligned in the label column (above their group), plus a blank layer so the range includes them
hdr_layer <- function(hy, hl, xf, lm = 8) list(
  geom_text(data = data.frame(panel = factor(lev[1], levels = lev), x = xf * 0.85, y = hy, lab = hl), aes(x = x, y = y, label = lab),
            hjust = 1, fontface = "bold", size = 4),
  geom_blank(data = data.frame(panel = factor(lev[1], levels = lev), x = xf, y = hy), aes(x = x, y = y)),
  coord_cartesian(clip = "off"), theme(plot.margin = margin(6, 8, 6, lm)))
# legend keys (grey ramp, darkest first), drawn by an off-screen dummy layer
legend_layer <- function(labels, lo, hi, with_S = FALSE) {
  greys <- colorRampPalette(c("#555555", if (with_S) "#d2d2d2" else "#cccccc"))(length(labels))
  d <- data.frame(lab = factor(labels, levels = labels), xmin = lo, xmax = hi, ymin = 0, ymax = 0.001)
  list(geom_rect(data = d, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = lab), inherit.aes = FALSE, alpha = 0),
       scale_fill_manual(values = setNames(greys, labels), name = NULL),
       guides(fill = guide_legend(override.aes = list(alpha = 1))))
}
# bar shades for n ordered levels (lightest first), and their legend labels (darkest first)
shades <- function(n, lo) if (n == 1) 1 else seq(lo, 1, length.out = n)
legend_labels <- function(Ls, with_S) {
  l <- sprintf("L = %s", big(rev(Ls)))
  if (with_S) l <- c(l, "set-maximal (-S)")
  n <- length(l)
  if (n > 1) l[1] <- paste0(l[1], " (darkest)")
  if (n > 1) l[n] <- if (with_S) "set-maximal (-S, lightest)" else paste0(l[n], " (lightest)")
  l
}
save_fig <- function(p, name, w, h) {
  ggsave(file.path(outdir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, device = ragg::agg_png)
  ggsave(file.path(outdir, paste0(name, ".pdf")), p, width = w, height = h)
}

## ---------------------------------------------------------------------------------------------- internal matches
internal <- function() {
  d <- rd("plot_data_internal_grouped.csv")
  tl <- data.frame(tool = c("fp-pbwt", "parallel_pbwt", "Durbin pbwt (single thread)"),
                   lab = c("fillpar", "parallel_pbwt", "Durbin pbwt (1 thread)"), col = c(COL[["fp"]], COL[["ppbwt"]], COL[["durbin"]]))
  tl <- tl[tl$tool %in% d$tool, ]
  Ls <- sort(as.numeric(sub("^L", "", setdiff(unique(d$setting), "S"))))
  hasS <- "S" %in% d$setting
  sets <- c(if (hasS) "S", if (length(Ls)) paste0("L", Ls))
  SH <- c(if (hasS) 0.4, if (length(Ls)) shades(length(Ls), 0.55)); names(SH) <- sets
  bh <- 0.26; step <- 0.29; ns <- length(sets)
  fl_t <- nice_floor(c(d$wall_s, d$wall_min_s), 2); fl_m <- nice_floor(d$peak_rss_GB, 1.2)
  rows <- list(); ticks <- list()
  for (ti in seq_len(nrow(tl))) {
    y0 <- (ti - 1) * (ns * step + 0.3)
    P <- d$P[d$tool == tl$tool[ti] & d$setting == sets[1]]
    ticks[[ti]] <- data.frame(y = y0 + (ns - 1) / 2 * step, lab = if (P > 1) sprintf("%s  (P%d)", tl$lab[ti], P) else tl$lab[ti])
    for (k in seq_along(sets)) {
      r <- d[d$tool == tl$tool[ti] & d$setting == sets[k], ]
      ym <- y0 + (k - 1) * step
      rows[[length(rows) + 1]] <- data.frame(
        panel = lev, x = c(r$wall_s, r$peak_rss_GB), floor = c(fl_t, fl_m),
        lo = c(r$wall_min_s, NA), hi = c(r$wall_max_s, NA), ym = ym, ymin = ym - bh / 2, ymax = ym + bh / 2,
        fill = shade(tl$col[ti], SH[[sets[k]]]),
        lab = c(paste0(fmt_t(r$wall_s), " s"), paste0(fmt_g(r$peak_rss_GB), " GB")))
    }
  }
  D <- bind_rows(rows); TK <- bind_rows(ticks)
  D$panel <- factor(D$panel, levels = lev)
  blank <- data.frame(panel = factor(lev, levels = lev), x = c(max(d$wall_max_s) * 5, max(d$peak_rss_GB) * 5), ym = 0)
  p <- ggplot(D) +
    geom_rect(aes(xmin = floor, xmax = x, ymin = ymin, ymax = ymax, fill = I(fill)), colour = "white", linewidth = 0.15) +
    geom_errorbar(aes(y = ym, xmin = lo, xmax = hi), orientation = "y", width = 0.11, linewidth = 0.35, na.rm = TRUE) +
    geom_text(aes(x = ifelse(is.na(hi), x, hi) * 1.1, y = ym, label = lab), hjust = 0, size = 3.0) +
    geom_blank(data = blank, aes(x = x, y = ym)) +
    legend_layer(legend_labels(Ls, hasS), fl_t, fl_t * 2, hasS) +
    facet_ab() + xlog() +
    scale_y_reverse(breaks = TK$y, labels = TK$lab, expand = expansion(add = 0.2)) +
    coord_cartesian(ylim = c(max(D$ymax) + 0.2, min(D$ymin) - 0.2), clip = "on") +
    labs(x = NULL, y = NULL) + vlines(fl_t, fl_m) + theme_ms2
  save_fig(p, "fig_150k_internal", 12, 4.6)
}

## ---------------------------------------------------------------------------------------------- external long matches (header Q on top)
longm <- function() {
  d <- rd("plot_data_external_long_grouped.csv")
  tl <- data.frame(tool = c("fp-pbwt", "Syllable - query only", "Syllable - index + query"),
                   lab = c("fillpar", "Syllable - query only", "Syllable - index + query"), col = c(COL[["fp"]], COL[["syl"]], COL[["syl"]]))
  tl <- tl[tl$tool %in% d$tool, ]
  Ls <- sort(unique(d$L)); Lmid <- Ls[ceiling(length(Ls) / 2)]
  SH <- setNames(shades(length(Ls), 0.45), Ls)
  bh <- 0.26; step <- 0.29; gtool <- length(Ls) * step + 0.25
  fl_t <- nice_floor(c(d$total_s, d$index_s + d$query_min_s), 2); fl_m <- nice_floor(d$peak_rss_GB, 6)
  rows <- list(); hdr <- list(); ticks <- list(); p <- 0
  for (Qv in sort(unique(d$Q))) {
    hdr[[length(hdr) + 1]] <- data.frame(pos = p, lab = sprintf("Q = %s", big(Qv))); p <- p + 0.75
    for (ti in seq_len(nrow(tl))) {
      P <- d$P[d$tool == tl$tool[ti] & d$L == Lmid & d$Q == Qv]
      ticks[[length(ticks) + 1]] <- data.frame(pos = p + (length(Ls) - 1) / 2 * step, lab = if (ti == 1) sprintf("%s  (P%d)", tl$lab[ti], P) else tl$lab[ti])
      for (k in seq_along(Ls)) {
        r <- d[d$tool == tl$tool[ti] & d$L == Ls[k] & d$Q == Qv, ]
        s <- SH[[as.character(Ls[k])]]
        rows[[length(rows) + 1]] <- data.frame(pos = p + (k - 1) * step, col = tl$col[ti], c1 = shade(tl$col[ti], s),
          c2 = shade(tl$col[ti], s * 0.45), idx = r$index_s, tot = r$total_s, lo = r$index_s + r$query_min_s,
          hi = r$index_s + r$query_max_s, rss = r$peak_rss_GB)
      }
      p <- p + gtool
    }
    p <- p + 0.35
  }
  top <- p - 0.75; D <- bind_rows(rows); D$ym <- top - D$pos; D$ymin <- D$ym - bh / 2; D$ymax <- D$ym + bh / 2
  tk <- bind_rows(ticks); hd <- bind_rows(hdr)
  TK <- yaxis_tk(top - tk$pos, tk$lab)
  tp <- D; tp$panel <- lev[1]
  idx <- tp[tp$idx > 0, ]; idx$xa <- fl_t; idx$xb <- idx$idx
  qry <- tp; qry$xa <- ifelse(tp$idx > 0, tp$idx, fl_t); qry$xb <- tp$tot
  mm <- D; mm$panel <- lev[2]; mm$xa <- fl_m; mm$xb <- mm$rss
  memp <- mm[mm$idx > 0, ]; memq <- mm[mm$idx == 0, ]
  lt <- tp; lt$xt <- lt$hi * 1.1; lt$txt <- paste0(fmt_t(lt$tot), " s")
  lm <- mm; lm$xt <- lm$rss * 1.1; lm$txt <- paste0(fmt_g(lm$rss), " GB")
  blank <- data.frame(panel = factor(lev, levels = lev), x = c(max(D$hi) * 3.5, max(D$rss) * 6), ym = 0)
  pat <- function(z) geom_rect_pattern(data = fac(z), aes(xmin = xa, xmax = xb, ymin = ymin, ymax = ymax, fill = I(c2), pattern_colour = I(c1), pattern_fill = I(c1)),
                                       pattern = "stripe", pattern_angle = 45, pattern_density = 0.12, pattern_spacing = 0.018, pattern_size = 0, colour = "white", linewidth = 0.15)
  p <- ggplot() +
    geom_rect(data = fac(qry), aes(xmin = xa, xmax = xb, ymin = ymin, ymax = ymax, fill = I(c1)), colour = "white", linewidth = 0.15) +
    geom_rect(data = fac(memq), aes(xmin = xa, xmax = xb, ymin = ymin, ymax = ymax, fill = I(c1)), colour = "white", linewidth = 0.15) +
    pat(idx) + pat(memp) +
    geom_errorbar(data = fac(tp), aes(y = ym, xmin = lo, xmax = hi), orientation = "y", width = 0.11, linewidth = 0.35, na.rm = TRUE) +
    geom_text(data = fac(lt), aes(x = xt, y = ym, label = txt), hjust = 0, size = 3.0) +
    geom_text(data = fac(lm), aes(x = xt, y = ym, label = txt), hjust = 0, size = 3.0) +
    geom_blank(data = fac(blank), aes(x = x, y = ym)) + vlines(fl_t, fl_m) +
    legend_layer(legend_labels(Ls, FALSE), fl_t, fl_t * 2) +
    hdr_layer(top - hd$pos, hd$lab, fl_t) + facet_ab() + xlog() + yaxis(TK) +
    labs(x = NULL, y = NULL) + theme_ms2 + theme(plot.margin = margin(6, 8, 6, 8))
  save_fig(p, "fig_150k_external_long", 11.5, 8.8)
}

## ---------------------------------------------------------------------------------------------- external SMEMs (stacked, header Q on top)
smem <- function() {
  d <- rd("plot_data_external.csv")
  d <- d[order(d$Q), ]
  tc <- c("fp-pbwt" = COL[["fp"]], "Durbin" = COL[["durbin"]], "muPBWT" = COL[["mupbwt"]])
  d$col <- tc[d$tool]
  nm <- ifelse(d$tool == "fp-pbwt", "fillpar", d$tool)
  d$lab <- ifelse(d$tool == "fp-pbwt", nm, paste0(nm, " - ", ifelse(d$bar == "q", "query only", "index + query")))
  g <- sprintf("Q = %s", big(d$Q))
  ly <- row_layout(g, step = 1); d$ym <- ly$y; hw <- 0.38
  d$idxq <- d$bar == "iq"
  d$lo <- d$total_s - (d$query_s - d$query_min_s); d$hi <- d$total_s + (d$query_max_s - d$query_s)
  fl_t <- nice_floor(c(d$total_s, d$lo), 3); fl_m <- nice_floor(d$peak_rss_GB, 2)
  geo <- function(z, panel) { z$ymin <- z$ym - hw; z$ymax <- z$ym + hw; z$panel <- panel; z }
  tint <- function(z, f = 0.4) { z$tint <- sapply(z$col, shade, f = f); z }
  idx <- geo(d[d$idxq, ], lev[1]); idx$xa <- fl_t; idx$xb <- idx$index_s; idx <- tint(idx)
  cnv <- geo(d[d$conv_s > 0, ], lev[1]); cnv$xa <- cnv$index_s; cnv$xb <- cnv$index_s + cnv$conv_s; cnv <- tint(cnv)
  qry <- geo(d, lev[1]); qry$xa <- ifelse(d$idxq, d$index_s + d$conv_s, fl_t); qry$xb <- d$total_s
  mem <- geo(d, lev[2]); mem$xa <- fl_m; mem$xb <- mem$peak_rss_GB
  memp <- tint(mem[mem$idxq, ]); memq <- mem[!mem$idxq, ]
  lab_t <- geo(d, lev[1]); lab_t$xt <- d$hi * 1.1; lab_t$txt <- paste0(fmt_t(d$total_s), " s", ifelse(d$P > 1, paste0("  (P", d$P, ")"), ""))
  lab_m <- geo(d, lev[2]); lab_m$xt <- d$peak_rss_GB * 1.1; lab_m$txt <- paste0(fmt_g(d$peak_rss_GB), " GB")
  TK <- yaxis_tk(d$ym, d$lab)
  blank <- data.frame(panel = factor(lev, levels = lev), x = c(max(d$hi) * 4, max(d$peak_rss_GB) * 4), ym = 0)
  pat <- function(z, ang, dens = 0.12, sp = 0.018)
    geom_rect_pattern(data = fac(z), aes(xmin = xa, xmax = xb, ymin = ymin, ymax = ymax, fill = I(tint), pattern_colour = I(col), pattern_fill = I(col)),
                      pattern = "stripe", pattern_angle = ang, pattern_density = dens, pattern_spacing = sp, pattern_size = 0, colour = "white", linewidth = 0.15)
  p <- ggplot() +
    geom_rect(data = fac(qry), aes(xmin = xa, xmax = xb, ymin = ymin, ymax = ymax, fill = I(col)), colour = "white", linewidth = 0.15) +
    geom_rect(data = fac(memq), aes(xmin = xa, xmax = xb, ymin = ymin, ymax = ymax, fill = I(col)), colour = "white", linewidth = 0.15) +
    pat(idx, 45) + pat(cnv, -45, 0.2, 0.012) + pat(memp, 45) +
    geom_errorbar(data = fac(geo(d, lev[1])), aes(y = ym, xmin = lo, xmax = hi), orientation = "y", width = 0.25, linewidth = 0.35, na.rm = TRUE) +
    geom_text(data = fac(lab_t), aes(x = xt, y = ym, label = txt), hjust = 0, size = 3.0) +
    geom_text(data = fac(lab_m), aes(x = xt, y = ym, label = txt), hjust = 0, size = 3.0) +
    geom_blank(data = fac(blank), aes(x = x, y = ym)) + vlines(fl_t, fl_m) +
    hdr_layer(ly$hy, ly$hl, fl_t) + facet_ab() + xlog() + yaxis(TK) +
    labs(x = NULL, y = NULL) + theme_ms2 + theme(plot.margin = margin(6, 8, 6, 8))
  h <- 1.6 + 0.2 * nrow(d) + 0.2 * length(ly$hl)
  save_fig(p, "fig_150k_external", 12, h)
}

## ---------------------------------------------------------------------------------------------- thread scaling
scaling <- function() {
  d <- rd("plot_data_scaling.csv")
  tl <- c("fp-pbwt" = "fillpar", "muPBWT" = "muPBWT", "parallel_pbwt" = "parallel_pbwt")
  tcol <- c("fillpar" = COL[["fp"]], "muPBWT" = COL[["mupbwt"]], "parallel_pbwt" = COL[["ppbwt"]])
  Qext <- max(d$Q[d$kind == "external"], na.rm = TRUE)
  d$tool2 <- factor(tl[d$tool], levels = names(tcol))
  d$kind <- factor(d$kind, levels = c("external", "internal"), labels = c(sprintf("external (Q = %s)", big(Qext)), "internal (-S)"))
  long <- rbind(data.frame(d, panel = lev[1], y = d$wall_s, ylo = d$wall_min_s, yhi = d$wall_max_s),
                data.frame(d, panel = lev[2], y = d$peak_rss_GB, ylo = NA_real_, yhi = NA_real_))
  long$panel <- factor(long$panel, levels = lev)
  long$grp <- interaction(long$tool, long$kind)
  p <- ggplot(long, aes(x = P, y = y, colour = tool2, shape = kind, linetype = kind, group = grp)) +
    geom_line(linewidth = 0.7) +
    geom_errorbar(aes(ymin = ylo, ymax = yhi), width = 0.04, linewidth = 0.4, linetype = "solid", na.rm = TRUE) +
    geom_point(size = 2.3, stroke = 0.8) +
    facet_wrap(~panel, scales = "free_y", labeller = panel_lab) +
    scale_x_continuous(trans = "log2", breaks = sort(unique(d$P))) +
    scale_y_log10(labels = scales::label_number(big.mark = ",", drop0trailing = TRUE)) +
    scale_colour_manual(values = tcol, name = NULL) +
    scale_shape_manual(values = c(16, 0), name = NULL) + scale_linetype_manual(values = c("solid", "dashed"), name = NULL) +
    guides(colour = guide_legend(order = 1, nrow = 2), shape = guide_legend(order = 2, nrow = 2), linetype = guide_legend(order = 2, nrow = 2)) +
    labs(x = "Threads (P)", y = NULL) +
    theme_ms + theme(panel.grid.major = element_line(colour = "#dddddd", linewidth = 0.3), axis.text.y = element_text(size = 10),
                     strip.text = element_text(hjust = 0, face = "plain", size = 12), axis.ticks.y = element_line(), legend.key.width = unit(0.9, "cm"))
  save_fig(p, "fig_150k_scaling", 11, 4.6)
}

smem(); scaling(); internal(); longm()
cat("wrote", paste0("fig_150k_", c("external", "external_long", "internal", "scaling"), collapse = ", "), "to", outdir, "\n")
