## =====================================================================
## run_pool_marker_sim.R
## Simulation experiment 2: size of the candidate pool and number of
## markers. CERVUS, Pairwise and Pairwise-Exact on the same offspring.
##
##   Population : hierarchically mated breeding line (as in experiment 1),
##                enlarged so that pools of up to 480 related males exist
##   Pools      : 15, 30, 60, 120, 240, 480 candidate sires per offspring,
##                drawn from the males of the parental generation (so
##                larger pools contain more brothers of the true sire)
##   Panels     : STR 6, 10, 15, 20 loci; SNP 48, 96, 192 loci
##   Dam        : genotyped or not
##   Missing    : true sire absent from the pool for 30% of offspring
##
## Run from this folder:   Rscript run_pool_marker_sim.R
## Resumable: one .rds per replicate in results_pool_marker/raw/.
## =====================================================================

suppressPackageStartupMessages(library(parallel))
for (f in c("core.R", "comparators.R", "error_em.R", "exact_assign.R", "simpop.R"))
  source(file.path("R", f))

## ---------------- SETTINGS --------------------------------------------
QUICK      <- FALSE                     # TRUE: 1 replicate, 3 pool sizes, 4 panels
POOLS      <- c(15, 30, 60, 120, 240, 480)
PANELS     <- data.frame(type = c(rep("STR", 4), rep("SNP", 3)),
                         L    = c(6, 10, 15, 20, 48, 96, 192))
DAM        <- c(FALSE, TRUE)            # dam genotyped?
N_REP      <- 3                         # replicates per scenario
N_OFF      <- 100                       # offspring assigned per replicate
P_PRESENT  <- 0.7                       # share of offspring whose sire is in the pool
ALPHA      <- 0.05                      # Bayesian FDR of Pairwise-Exact
NSIM_PW    <- 1000                      # Pairwise Monte Carlo draws
NSIM_CV    <- 1000                      # CERVUS simulated offspring
N_CORES    <- max(1, detectCores() - 1)
if (nzchar(Sys.getenv("PE_CORES"))) N_CORES <- as.integer(Sys.getenv("PE_CORES"))
OUT        <- "results_pool_marker"
if (QUICK) { POOLS <- c(15, 120, 480); PANELS <- PANELS[c(2, 3, 5, 6), ]; N_REP <- 1 }
## ----------------------------------------------------------------------

dir.create(file.path(OUT, "raw"), recursive = TRUE, showWarnings = FALSE)
scen <- merge(merge(PANELS, data.frame(pool = POOLS)), data.frame(dam = DAM))
jobs <- merge(scen, data.frame(rep = seq_len(N_REP)))
jobs$file <- file.path(OUT, "raw", sprintf("%s%03d_pool%03d_dam%d_r%d.rds",
                                           jobs$type, jobs$L, jobs$pool, jobs$dam, jobs$rep))

one_replicate <- function(j) {
  J <- jobs[j, ]
  if (file.exists(J$file)) return(invisible(NULL))
  set.seed(1000 * j + 7)
  freqs <- make_panel(J$type, J$L); kvec <- lengths(freqs)
  delta <- if (J$type == "STR") 0.01 else 0.05

  ## population: G0 -> G1 -> G2 (candidates, recorded pedigree) -> G3 (offspring)
  pop <- simulate_population(freqs, n_found = 800, n_sire = 150, dams_per_sire = 2,
                             offs_per_dam = 4, offs_final = 1)
  ped <- pop$ped
  e_true <- runif(J$L, 0.002, 0.04); mu_true <- runif(J$L, 0.01, 0.05)
  obs <- observe(pop$T1, pop$T2, freqs, e_true, mu_true); O1 <- obs$O1; O2 <- obs$O2
  fr <- est_freqs(O1, O2, kvec); mu <- colMeans(is.na(O1))

  ## recorded pedigree of 400 G2 animals, 3% wrong sires -> error rates
  g1m <- ped$id[ped$gen == 1 & ped$sex == "M"]
  rp <- ped[ped$gen == 2, ][sample(sum(ped$gen == 2), 400), ]
  wrong <- runif(400) < 0.03
  rp$sire[wrong] <- sample(g1m, sum(wrong), TRUE)
  emP <- em_pairs(fr, O1[c(rp$id, rp$id), ], O2[c(rp$id, rp$id), ],
                  O1[c(rp$dam, rp$sire), ], O2[c(rp$dam, rp$sire), ])
  emT <- em_trios(fr, O1[rp$id, ], O2[rp$id, ], O1[rp$dam, ], O2[rp$dam, ],
                  O1[rp$sire, ], O2[rp$sire, ])
  eps_leg <- legacy_error(O1[rp$id, ], O2[rp$id, ], O1[rp$dam, ], O2[rp$dam, ],
                          O1[rp$sire, ], O2[rp$sire, ], min_typed = min(7, J$L))
  model <- build_model(fr, emP$eps, emT$eps, mu)

  ## offspring and candidate pools
  males <- ped$id[ped$gen == 2 & ped$sex == "M"]
  offs <- sample(ped$id[ped$gen == 3], N_OFF)
  thr <- cervus_threshold(fr, 0.01, mu, J$pool, P_PRESENT, J$dam, nsim = NSIM_CV)
  P1 <- vector("list", N_OFF); res <- vector("list", N_OFF)
  for (k in seq_len(N_OFF)) {
    o <- offs[k]; s <- ped$sire[ped$id == o]; d <- ped$dam[ped$id == o]
    present <- runif(1) < P_PRESENT
    others <- sample(setdiff(males, s), J$pool - present)
    pool <- if (present) c(s, others) else others
    C1 <- O1[pool, , drop = FALSE]; C2 <- O2[pool, , drop = FALSE]
    m1 <- if (J$dam) O1[d, ] else NULL; m2 <- if (J$dam) O2[d, ] else NULL
    P1[[k]] <- exact_pass1(model, O1[o, ], O2[o, ], m1, m2, C1, C2, delta = delta)
    lg <- legacy_case(fr, eps_leg, 1 - mu, O1[o, ], O2[o, ], m1, m2, C1, C2,
                      Nsim = NSIM_PW, alpha = 0.01)
    cv <- cervus_delta(cervus_lods(fr, 0.01, O1[o, ], O2[o, ], m1, m2, C1, C2))
    sib <- function(a) if (is.na(a)) NA else
      ped$sire[ped$id == a] == ped$sire[ped$id == s] || ped$dam[ped$id == a] == ped$dam[ped$id == s]
    res[[k]] <- data.frame(present = present,
      cv_top = pool[cv$top], cv_acc = is.finite(cv$lod1) && cv$lod1 > 0 && cv$delta >= thr,
      pw_top = if (is.na(lg$top)) NA else pool[lg$top], pw_acc = isTRUE(lg$accept),
      true = s, pool_id = I(list(pool)))
  }
  d <- do.call(rbind, res)
  fit <- estimate_kin_weights(P1); po <- exact_posteriors(P1, fit)
  d$pe_top <- vapply(seq_len(N_OFF), function(k) d$pool_id[[k]][po[k, "top"]], 0)
  d$pe_acc <- bfdr_select(po[, "post"], ALPHA)

  out <- do.call(rbind, lapply(c(CERVUS = "cv", Pairwise = "pw", `Pairwise-Exact` = "pe"),
    function(m) {
      acc <- d[[paste0(m, "_acc")]]; top <- d[[paste0(m, "_top")]]
      ok <- acc & !is.na(top) & top == d$true
      data.frame(n_off = N_OFF, n_present = sum(d$present), n_absent = sum(!d$present),
                 n_assigned = sum(acc), n_correct = sum(ok), n_false = sum(acc & !ok),
                 n_absent_unassigned = sum(!d$present & !acc))
    }))
  out$method <- rownames(out); rownames(out) <- NULL
  out <- cbind(J[rep(1, nrow(out)), c("type", "L", "pool", "dam", "rep")], out)
  saveRDS(out, J$file)
  invisible(NULL)
}

todo <- which(!file.exists(jobs$file))
todo <- todo[order(-(jobs$L[todo] * jobs$pool[todo]))]   # largest first
cat(sprintf("%d scenarios x %d replicates; %d jobs to run on %d cores\n",
            nrow(scen), N_REP, length(todo), N_CORES))
t0 <- Sys.time()
invisible(mclapply(todo, function(j) tryCatch(one_replicate(j),
  error = function(e) message("job ", j, ": ", conditionMessage(e))),
  mc.cores = N_CORES, mc.preschedule = FALSE))
cat("Done in", format(round(Sys.time() - t0, 1)), "\n")

raw <- do.call(rbind, lapply(list.files(file.path(OUT, "raw"), full.names = TRUE), readRDS))
write.csv(raw, file.path(OUT, "pool_marker_raw.csv"), row.names = FALSE)
