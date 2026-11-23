## =====================================================================
## make_pool_marker_figures.R
## Figures for simulation experiment 2 (pool size x number of markers).
## Input : results_pool_marker/pool_marker_raw.csv
## Output: figures/sim_fa_vs_loci.pdf     false assignment vs number of loci
##         figures/sim_fa_vs_pool.pdf     false assignment vs candidate sires
##         figures/sim_power_vs_pool.pdf  right sire found vs candidate sires
##         results_pool_marker/pool_marker_summary.csv
## All figures 8 x 4 in. Rates pooled over replicates; ribbons are 95%
## Wilson intervals.
## =====================================================================

suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(scales) })
IN  <- "results_pool_marker"
FIG <- "figures"; dir.create(FIG, showWarnings = FALSE)
W <- 8; H <- 4
POOLS_LOCI_FIG <- c(30, 120, 480)              # columns of the loci figure
LOCI_POOL_FIG  <- c(STR = 15, SNP = 96)        # panel used in the pool figures
METHODS <- c("CERVUS", "Pairwise", "Pairwise-Exact")
COLS    <- c("CERVUS" = "#555555", "Pairwise" = "#E69F00", "Pairwise-Exact" = "#0B3C8C")

wilson <- function(x, n, z = 1.96) {
  p <- ifelse(n > 0, x / n, NA_real_); d <- 1 + z^2 / n
  c0 <- (p + z^2 / (2 * n)) / d; h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
  data.frame(est = p, lo = pmax(c0 - h, 0), hi = pmin(c0 + h, 1))
}

raw <- read.csv(file.path(IN, "pool_marker_raw.csv"))
s <- raw |>
  group_by(type, L, pool, dam, method) |>
  summarise(reps = n(), across(starts_with("n_"), sum), .groups = "drop")
fa <- wilson(s$n_false, s$n_assigned); pw <- wilson(s$n_correct, s$n_present)
s <- s |> mutate(far = fa$est, far_lo = fa$lo, far_hi = fa$hi,
                 power = pw$est, pow_lo = pw$lo, pow_hi = pw$hi,
                 tnr = n_absent_unassigned / n_absent,
                 method = factor(method, levels = METHODS),
                 type = factor(type, levels = c("STR", "SNP")),
                 dam_lab = factor(ifelse(dam, "Dam typed", "Dam untyped"),
                                  levels = c("Dam untyped", "Dam typed")))
write.csv(s |> select(type, L, pool, dam, method, reps, n_off, n_assigned, n_false,
                      far, far_lo, far_hi, power, pow_lo, pow_hi, tnr),
          file.path(IN, "pool_marker_summary.csv"), row.names = FALSE)

theme_paper <- theme_bw(base_size = 8) +
  theme(text = element_text(face = "bold"),
        legend.position = "bottom", legend.key.height = unit(3, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey92"),
        strip.text = element_text(size = 7, face = "bold", margin = margin(2, 2, 2, 2)),
        plot.margin = margin(3, 3, 3, 3))
y_pct <- function(brk) scale_y_sqrt(labels = percent_format(accuracy = 1), breaks = brk)
far_breaks <- c(0, .01, .05, .1, .2, .4, .6)
target <- geom_hline(yintercept = 0.05, linetype = "dashed", colour = "grey30", linewidth = 0.3)
save <- function(p, f) {
  ggsave(file.path(FIG, f), p, width = W, height = H, device = "pdf")
  message(sprintf("%s (%.0f KB)", f, file.size(file.path(FIG, f)) / 1024))
}

## ---- 1. false assignment vs number of loci -----------------------------
d1 <- s |> filter(pool %in% POOLS_LOCI_FIG) |>
  mutate(col = factor(paste0(type, ", ", pool, " candidate sires"),
                      levels = paste0(rep(c("STR", "SNP"), each = 3), ", ",
                                      POOLS_LOCI_FIG, " candidate sires")))
p1 <- ggplot(d1, aes(L, far, colour = method, fill = method, linetype = dam_lab)) +
  geom_ribbon(aes(ymin = far_lo, ymax = far_hi), alpha = 0.12, colour = NA,
              show.legend = c(fill = TRUE, linetype = FALSE)) +
  geom_line(linewidth = 0.45) + geom_point(size = 0.9) + target +
  scale_x_log10(breaks = sort(unique(s$L))) + y_pct(far_breaks) +
  facet_wrap(~ col, nrow = 2, scales = "free_x") +
  scale_colour_manual(values = COLS, name = NULL) + scale_fill_manual(values = COLS, name = NULL) +
  scale_linetype_manual(values = c("solid", "22"), name = NULL) +
  guides(linetype = guide_legend(override.aes = list(colour = "grey20"))) +
  labs(x = "Number of loci (log scale)", y = "False assignment rate") + theme_paper
save(p1, "sim_fa_vs_loci.pdf")

## ---- 2/3. false assignment and power vs candidate pool size ------------
d2 <- s |> filter(L == LOCI_POOL_FIG[as.character(type)]) |>
  mutate(row = factor(paste0(type, L), levels = paste0(names(LOCI_POOL_FIG), LOCI_POOL_FIG)))
pool_plot <- function(y, lo, hi, ylab, brk, tgt = TRUE) {
  ggplot(d2, aes(pool, .data[[y]], colour = method, fill = method)) +
    geom_ribbon(aes(ymin = .data[[lo]], ymax = .data[[hi]]), alpha = 0.12, colour = NA) +
    geom_line(linewidth = 0.5) + geom_point(size = 1) +
    { if (tgt) target } +
    scale_x_continuous(trans = "log2", breaks = sort(unique(s$pool))) + brk +
    facet_grid(row ~ dam_lab) +
    scale_colour_manual(values = COLS, name = NULL) + scale_fill_manual(values = COLS, name = NULL) +
    labs(x = "Number of candidate sires (log2 scale)", y = ylab) + theme_paper
}
save(pool_plot("far", "far_lo", "far_hi", "False assignment rate", y_pct(far_breaks)),
     "sim_fa_vs_pool.pdf")
save(pool_plot("power", "pow_lo", "pow_hi", "Right sire found (sire in pool)",
               scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)),
               tgt = FALSE),
     "sim_power_vs_pool.pdf")
