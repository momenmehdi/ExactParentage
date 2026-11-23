## =====================================================================
## Parentage assignment on your HS mouse PLINK data:
## CERVUS vs Pairwise vs Pairwise-Exact
##
##   1. reads HSmice.bed/.bim/.fam, keeps SNPs with 0.4 <= MAF <= 0.5
##   2. ranks SNPs by MAF and prunes LD (r2 < 0.2), so any panel size is
##      the most informative, spread-out set
##   3. checks the pedigree: are sires and dams genotyped (real trios)?
##      Mendelian check removes recorded parents that are clearly wrong
##   4. masks the sire (or dam) and searches all genotyped animals of that
##      sex, varying
##        - number of SNPs                 (snp_levels)
##        - extra missing genotypes        (miss_levels)
##        - proportion of true parents in the candidate pool (present_levels)
##   5. writes tables (CSV) and A4 figures (PNG + PDF) to out_dir
##
## Run in R or RStudio:  source("run_parentage.R")
## Re-running resumes: finished batches are kept in out_dir/batches.
## =====================================================================
library(genio)
setwd("/Users/mem0503/Auburn_University/Projects/Parent of origin/parentage_hsmice")   # the folder that contains run_parentage.R and R/
source("run_parentage.R")
## ---------------------------- SETTINGS -------------------------------
cfg <- list(
  data_dir   = "/Users/mem0503/Auburn_University/Projects/Parent of origin/Parent_Assignemnt/HSmice/1_QTL_data",
  in_prefix  = "HSmice",                 # HSmice.bed / .bim / .fam
  code_dir   = getwd(),                  # folder that holds this script and R/
  out_dir    = "results_parentage",      # created inside code_dir
  maf_min    = 0.40, maf_max = 0.50, max_miss = 0.10,
  ld_r2_max  = 0.2,                      # set to 1 to switch LD pruning off
  ## experiments (baseline = 100 SNPs, 0 extra missing, 80% of parents present)
  snp_levels     = c(50, 100, 200, 500),
  miss_levels    = c(0, 0.05, 0.10, 0.20),
  present_levels = c(1, 0.8, 0.5),
  base_snps = 100, base_miss = 0, base_present = 0.8,
  targets   = c("sire", "dam"),
  other_typed_levels = c(TRUE, FALSE),   # other parent genotyped or not
  n_reps      = 3,                       # batches per setting
  n_per_batch = 200,                     # offspring per batch
  n_cores     = max(1, parallel::detectCores() - 2),
  ## method settings
  delta = 0.05, alpha = 0.05,            # Pairwise-Exact grid width and Bayesian FDR
  nsim_pairwise = 1000, nsim_cervus = 2000,
  em_max_trios = 1000,
  use_generation_filter = TRUE,          # candidates must be from an earlier generation
  min_real_trios = 50,                   # fewer than this -> gene-drop mode
  genedrop_error = 0.01, genedrop_missing = 0.01,
  oh_max = 0.01,                         # max opposite-homozygote rate for a recorded parent
  use_genio = TRUE,
  quick_test = TRUE                     # TRUE = tiny run to check that everything works
)
## ---------------------------------------------------------------------

if (cfg$quick_test) { cfg$snp_levels <- c(50, 100); cfg$miss_levels <- c(0, 0.1); cfg$present_levels <- c(1, 0.8)
  cfg$n_reps <- 1; cfg$n_per_batch <- 30; cfg$nsim_cervus <- 300; cfg$nsim_pairwise <- 200 }
for (f in list.files(file.path(cfg$code_dir, "R"), full.names = TRUE)) source(f)
suppressMessages(library(ggplot2)); library(parallel)
out <- file.path(cfg$code_dir, cfg$out_dir); dir.create(file.path(out, "batches"), recursive = TRUE, showWarnings = FALSE)
say <- function(...) { msg <- sprintf(...); cat(msg, "\n"); cat(msg, "\n", file = file.path(out, "log.txt"), append = TRUE) }

## ---- 1. read and filter ------------------------------------------------
dat <- read_plink_filtered(file.path(cfg$data_dir, cfg$in_prefix), cfg$maf_min, cfg$maf_max, cfg$max_miss,
                           use_genio = cfg$use_genio)
say("Read %d animals; %d of %d SNPs pass %.2f <= MAF <= %.2f, missing <= %.0f%%, autosomes",
    nrow(dat$X), ncol(dat$X), dat$n_snps_total, cfg$maf_min, cfg$maf_max, 100 * cfg$max_miss)

## ---- 2. SNP ranking and LD pruning ---------------------------------------
sel <- select_snps(dat$X, dat$bim, n_max = max(cfg$snp_levels), r2_max = cfg$ld_r2_max)
if (length(sel) < max(cfg$snp_levels)) { say("Only %d SNPs after LD pruning; largest panel reduced", length(sel))
  cfg$snp_levels <- unique(pmin(cfg$snp_levels, length(sel))) }
G <- dat$X[, sel, drop = FALSE]
fr <- colMeans(G, na.rm = TRUE) / 2
write.csv(data.frame(rank = seq_along(sel), snp = dat$bim$id[sel], chr = dat$bim$chr[sel], pos = dat$bim$pos[sel],
                     maf = round(pmin(fr, 1 - fr), 4), missing = round(colMeans(is.na(G)), 4)),
          file.path(out, "selected_snps.csv"), row.names = FALSE)
say("Selected %d SNPs (LD r2 < %.2f); MAF of the first 100: %.3f-%.3f", length(sel), cfg$ld_r2_max,
    min(pmin(fr, 1 - fr)[1:min(100, length(fr))]), max(pmin(fr, 1 - fr)))

## ---- 3. pedigree ------------------------------------------------------------
## Mendelian check uses up to 2000 filtered SNPs for power
chk <- dat$X[, select_snps(dat$X, dat$bim, n_max = min(2000, ncol(dat$X)), r2_max = 1), drop = FALSE]
ped <- prepare_pedigree(dat$fam, chk, cfg$oh_max)
n_sire <- sum(!is.na(ped$sire)); n_dam <- sum(!is.na(ped$dam)); n_trio <- sum(ped$sire_ok & ped$dam_ok)
say("Pedigree: %d animals with a genotyped sire (%d pass Mendel check), %d with a genotyped dam (%d pass), %d complete trios",
    n_sire, sum(ped$sire_ok), n_dam, sum(ped$dam_ok), n_trio)
say("Sex: %d males, %d females, %d unknown", sum(ped$sex %in% "1"), sum(ped$sex %in% "2"), sum(is.na(ped$sex)))
cfg$mode <- if (n_trio >= cfg$min_real_trios) "real" else "genedrop"
say("MODE: %s", if (cfg$mode == "real") "REAL trios (real offspring, real parents masked)" else
    "GENE-DROP (too few genotyped trios: offspring drawn from real parent pairs)")
write.csv(ped, file.path(out, "pedigree_check.csv"), row.names = FALSE)
if (cfg$mode == "real") {
  oh <- rbind(data.frame(parent = "sire", oh = ped$oh_sire[!is.na(ped$oh_sire)]),
              data.frame(parent = "dam", oh = ped$oh_dam[!is.na(ped$oh_dam)]))
  say("Recorded parents failing the Mendel check (opposite homozygotes > %.0f%%): sires %d, dams %d",
      100 * cfg$oh_max, sum(!ped$sire_ok & !is.na(ped$sire)), sum(!ped$dam_ok & !is.na(ped$dam)))
}
G <- G[ped$id, , drop = FALSE]

## ---- 4. experiments ---------------------------------------------------------
base <- expand.grid(target = cfg$targets, other_typed = cfg$other_typed_levels, stringsAsFactors = FALSE)
mk <- function(exp, var, levels) do.call(rbind, lapply(levels, function(v) {
  g <- base; g$n_snps <- cfg$base_snps; g$extra_miss <- cfg$base_miss; g$prop_present <- cfg$base_present
  g[[var]] <- v; g$experiment <- exp; g }))
grid <- rbind(mk("Number of SNPs", "n_snps", cfg$snp_levels), mk("Extra missing genotypes", "extra_miss", cfg$miss_levels),
              mk("Parents in candidate pool", "prop_present", cfg$present_levels))
grid <- grid[!duplicated(grid[, c("target", "other_typed", "n_snps", "extra_miss", "prop_present")]), ]
grid$experiment <- NULL
grid <- grid[rep(seq_len(nrow(grid)), each = cfg$n_reps), ]; grid$rep <- ave(seq_len(nrow(grid)), grid$target, grid$other_typed, grid$n_snps, grid$extra_miss, grid$prop_present, FUN = seq_along)
grid$key <- with(grid, sprintf("%s_%s_snp%d_miss%02d_pres%03d_r%d", target, ifelse(other_typed, "otherTyped", "otherUntyped"),
                               n_snps, round(100 * extra_miss), round(100 * prop_present), rep))
grid$seed <- 1000 + seq_len(nrow(grid))
todo <- which(!file.exists(file.path(out, "batches", paste0(grid$key, ".rds"))))
say("%d batches in total, %d to run on %d cores", nrow(grid), length(todo), cfg$n_cores)
t0 <- Sys.time()
invisible(mclapply(todo, function(i) {
  g <- grid[i, ]
  d <- tryCatch(run_batch(cfg, ped, G, g$target, g$other_typed, g$n_snps, g$extra_miss, g$prop_present, g$seed),
                error = function(e) conditionMessage(e))
  saveRDS(d, file.path(out, "batches", paste0(g$key, ".rds")))
  if (is.character(d)) message("batch ", g$key, " failed: ", d) else message("done ", g$key)
}, mc.cores = cfg$n_cores, mc.preschedule = FALSE))
say("Batches finished in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))

## ---- 5. summaries -----------------------------------------------------------
B <- lapply(file.path(out, "batches", paste0(grid$key, ".rds")), function(f) if (file.exists(f)) readRDS(f) else NULL)
okb <- vapply(B, is.data.frame, logical(1)); if (!all(okb)) say("%d batches failed: see the .rds files", sum(!okb))
setting_lab <- function(target, other) paste0(ifelse(target == "sire", "Find sire", "Find dam"), ", ",
  ifelse(other, ifelse(target == "sire", "dam typed", "sire typed"), ifelse(target == "sire", "dam untyped", "sire untyped")))
## a batch belongs to every experiment whose other two factors are at baseline
exps_of <- function(g) c(if (g$extra_miss == cfg$base_miss && g$prop_present == cfg$base_present) "Number of SNPs",
                         if (g$n_snps == cfg$base_snps && g$prop_present == cfg$base_present) "Extra missing genotypes",
                         if (g$n_snps == cfg$base_snps && g$extra_miss == cfg$base_miss) "Parents in candidate pool")
S <- do.call(rbind, lapply(which(okb), function(i) { sc <- score_batch(B[[i]])
  do.call(rbind, lapply(exps_of(grid[i, ]), function(e) cbind(experiment = e, grid[i, c("target", "other_typed", "n_snps", "extra_miss", "prop_present", "rep")],
                                                              sc, row.names = NULL))) }))
S$setting <- setting_lab(S$target, S$other_typed); S$method <- factor(S$method, levels = METHODS)
mets <- c("right_parent_found", "wrong_assignments", "correctly_unassigned_absent", "wrong_when_present",
          "unassigned_when_present", "wrong_to_full_sib", "top_candidate_correct")
A <- aggregate(S[, mets], by = S[, c("experiment", "setting", "n_snps", "extra_miss", "prop_present", "method")],
               FUN = function(v) round(mean(v, na.rm = TRUE), 1))
A <- A[order(A$experiment, A$setting, A$n_snps, A$extra_miss, -A$prop_present, A$method), ]
write.csv(A, file.path(out, "summary_all_settings.csv"), row.names = FALSE)

## power at a fixed false-assignment rate (fair comparison), baseline settings
isb <- with(grid, n_snps == cfg$base_snps & extra_miss == cfg$base_miss & prop_present == cfg$base_present)
PF <- do.call(rbind, lapply(which(okb & isb), function(i) cbind(setting = setting_lab(grid$target[i], grid$other_typed[i]), power_at_fa(B[[i]]))))
PF <- aggregate(power ~ setting + method + fa_level, PF, function(v) round(mean(v), 1))
PF$method <- factor(PF$method, levels = METHODS)
write.csv(PF, file.path(out, "power_at_fixed_false_assignment.csv"), row.names = FALSE)

## posterior calibration of Pairwise-Exact (all batches)
C <- do.call(rbind, lapply(which(okb), function(i) data.frame(post = B[[i]]$pe_score, correct = B[[i]]$pe_top == B[[i]]$true)))
C$bin <- cut(C$post, c(0, .1, .3, .5, .7, .8, .9, .95, .99, 1), include.lowest = TRUE)
Cb <- aggregate(cbind(post, correct) ~ bin, C, mean); Cb$n <- as.vector(table(C$bin)[as.character(Cb$bin)])
write.csv(Cb, file.path(out, "pairwise_exact_calibration.csv"), row.names = FALSE)

## ---- 6. A4 figures (17 cm wide, bold text) ---------------------------------
pal <- c(CERVUS = "#8c8c8c", Pairwise = "#e69f00", `Pairwise-Exact` = "#08519c")
th <- theme_bw(base_size = 8) + theme(text = element_text(face = "bold"), axis.text = element_text(face = "bold", colour = "black"),
  plot.title = element_text(size = 9.5), plot.subtitle = element_text(size = 7.5), legend.position = "bottom",
  legend.key.size = unit(3.2, "mm"), strip.text = element_text(face = "bold", size = 7.5),
  strip.background = element_rect(fill = "grey93"), panel.grid.minor = element_blank(), plot.margin = margin(4, 6, 4, 4))
save_a4 <- function(g, name, h) { ggsave(file.path(out, paste0(name, ".png")), g, width = 17, height = h, units = "cm", dpi = 400)
  ggsave(file.path(out, paste0(name, ".pdf")), g, width = 17, height = h, units = "cm") }
mlab <- c(right_parent_found = "Right parent found (%)", wrong_assignments = "Wrong assignments (%)",
          correctly_unassigned_absent = "Correctly unassigned,\nparent absent (%)")
line_fig <- function(exp, xvar, xlab, name, xfmt = identity) {
  a <- A[A$experiment == exp, ]
  L <- do.call(rbind, lapply(names(mlab), function(m) data.frame(a[, c("setting", "method")], x = xfmt(a[[xvar]]), metric = mlab[[m]], value = a[[m]])))
  L$metric <- factor(L$metric, levels = mlab); L <- L[!is.na(L$value), ]
  g <- ggplot(L, aes(x, value, colour = method)) + geom_line(linewidth = 0.7) + geom_point(size = 1.6) +
    facet_grid(metric ~ setting, scales = "free_y", switch = "y") + scale_colour_manual(values = pal, name = NULL) +
    labs(x = xlab, y = NULL, title = paste0("Parentage assignment: ", exp),
         subtitle = sprintf("%s mode; %d offspring per point; other settings at baseline (%d SNPs, %.0f%% extra missing, %.0f%% of parents in pool)",
                            ifelse(cfg$mode == "real", "Real-trio", "Gene-drop"), cfg$n_reps * cfg$n_per_batch,
                            cfg$base_snps, 100 * cfg$base_miss, 100 * cfg$base_present)) +
    th + theme(strip.placement = "outside")
  if (exp == "Number of SNPs") g <- g + scale_x_continuous(breaks = cfg$snp_levels)
  save_a4(g, name, 14)
}
line_fig("Number of SNPs", "n_snps", "Number of SNPs", "fig1_number_of_snps")
line_fig("Extra missing genotypes", "extra_miss", "Extra missing genotypes (%)", "fig2_missing_genotypes", function(v) 100 * v)
line_fig("Parents in candidate pool", "prop_present", "True parents present in the candidate pool (%)", "fig3_parents_in_pool", function(v) 100 * v)

g4 <- ggplot(PF, aes(factor(paste0(fa_level, "%")), power, fill = method)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_text(aes(label = sprintf("%.0f", power)), position = position_dodge(0.8), vjust = -0.3, size = 2.2, fontface = "bold") +
  facet_wrap(~setting, nrow = 1) + scale_fill_manual(values = pal, name = NULL) +
  scale_y_continuous(limits = c(0, 108), breaks = seq(0, 100, 25)) +
  labs(x = "Allowed wrong assignments", y = "Right parent found (%)", title = "Fair comparison: right parents found at the same error rate",
       subtitle = sprintf("Each method's score thresholded so its wrong-assignment rate is at most 1, 2 or 5%%; baseline settings (%d SNPs)", cfg$base_snps)) + th
save_a4(g4, "fig4_power_at_equal_error", 8)

g5 <- ggplot(Cb, aes(post, correct)) + geom_abline(linetype = 2, colour = "grey50") +
  geom_line(colour = pal[["Pairwise-Exact"]]) + geom_point(aes(size = n), colour = pal[["Pairwise-Exact"]]) +
  scale_size_area(max_size = 4, name = "Offspring") + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Pairwise-Exact posterior (top candidate is the parent)", y = "Observed proportion correct",
       title = "Are Pairwise-Exact probabilities honest?") + th + theme(legend.position = "right")
ggsave(file.path(out, "fig5_posterior_calibration.png"), g5, width = 11, height = 9, units = "cm", dpi = 400)
ggsave(file.path(out, "fig5_posterior_calibration.pdf"), g5, width = 11, height = 9, units = "cm")

say("Done. Tables and figures are in %s", out)
print(A[A$experiment == "Number of SNPs" & A$n_snps == cfg$base_snps,
        c("setting", "method", "right_parent_found", "wrong_assignments", "correctly_unassigned_absent", "wrong_to_full_sib")], row.names = FALSE)
