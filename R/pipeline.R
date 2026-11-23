## =====================================================================
## Pipeline helpers: SNP selection, pedigree checks, one batch of masked
## trios with CERVUS, Pairwise and Pairwise-Exact, scoring and plots.
## =====================================================================

## ---- SNP selection: MAF closest to 0.5 first, greedy LD pruning ----------
select_snps <- function(X, bim, n_max = 2000, r2_max = 0.2, window_mb = 20) {
  fr <- colMeans(X, na.rm = TRUE) / 2; maf <- pmin(fr, 1 - fr)
  ord <- order(-maf); keep <- integer(0)
  chr <- bim$chr; pos <- bim$pos / 1e6
  Xi <- X; Xi[is.na(Xi)] <- 0                             # crude imputation for r2 only
  for (j in ord) {
    if (!is.null(r2_max) && r2_max < 1 && length(keep)) {
      near <- keep[chr[keep] == chr[j] & abs(pos[keep] - pos[j]) <= window_mb]
      if (length(near) && max(suppressWarnings(cor(Xi[, j], Xi[, near, drop = FALSE]))^2, na.rm = TRUE) >= r2_max) next
    }
    keep <- c(keep, j); if (length(keep) >= n_max) break
  }
  keep                                                   # ordered: best MAF first
}

## ---- pedigree: trios, sex, generation, Mendelian check -------------------
prepare_pedigree <- function(fam, X, oh_max = 0.01) {
  ids <- fam$id; g <- function(x) ifelse(x %in% ids, x, NA)
  ped <- data.frame(id = ids, sire = g(fam$pat), dam = g(fam$mat), sex = fam$sex,
                    sire_code = ifelse(fam$pat %in% c("0", ""), NA, fam$pat),   # recorded codes, genotyped or not,
                    dam_code = ifelse(fam$mat %in% c("0", ""), NA, fam$mat),    # used to recognise siblings
                    stringsAsFactors = FALSE)
  ## sex: from .fam, else from being recorded as a sire or dam
  ped$sex[ped$sex %in% c("0", "-9", "")] <- NA
  ped$sex[is.na(ped$sex) & ped$id %in% ped$sire] <- "1"
  ped$sex[is.na(ped$sex) & ped$id %in% ped$dam] <- "2"
  ## generation = 1 + max(parent generation); founders 0
  gen <- rep(NA_integer_, nrow(ped)); names(gen) <- ped$id
  for (it in 1:50) {
    for (i in seq_len(nrow(ped))) {
      ps <- c(ped$sire[i], ped$dam[i]); ps <- ps[!is.na(ps)]
      gen[i] <- if (!length(ps)) 0L else if (all(!is.na(gen[ps]))) 1L + max(gen[ps]) else gen[i]
    }
    if (!anyNA(gen)) break
  }
  ped$gen <- gen
  ## Mendelian check on the recorded parent-offspring pairs (opposite homozygotes)
  oh <- function(a, b) { x <- X[a, ]; y <- X[b, ]; ok <- !is.na(x) & !is.na(y); sum(ok & abs(x - y) == 2) / max(1, sum(ok)) }
  ped$oh_sire <- sapply(seq_len(nrow(ped)), function(i) if (is.na(ped$sire[i])) NA else oh(ped$id[i], ped$sire[i]))
  ped$oh_dam  <- sapply(seq_len(nrow(ped)), function(i) if (is.na(ped$dam[i])) NA else oh(ped$id[i], ped$dam[i]))
  ped$sire_ok <- !is.na(ped$sire) & ped$oh_sire <= oh_max
  ped$dam_ok  <- !is.na(ped$dam) & ped$oh_dam <= oh_max
  ped
}

to_alleles <- function(G) list(A1 = ifelse(G == 2, 2L, 1L), A2 = ifelse(G == 0, 1L, 2L))

add_missing <- function(A, rate) {
  if (rate <= 0) return(A)
  m <- matrix(runif(length(A$A1)) < rate, nrow(A$A1)); A$A1[m] <- NA; A$A2[m] <- NA; A
}

## ---- one batch of masked trios --------------------------------------------
## mode "real": offspring and parents are real genotyped trios
## mode "genedrop": offspring drawn from real parent pairs (no genotyped trios)
run_batch <- function(cfg, ped, G, target = "sire", other_typed = TRUE, n_snps = 100,
                      extra_miss = 0, prop_present = 0.8, seed = 1) {
  set.seed(seed)
  G <- G[, seq_len(n_snps), drop = FALSE]; L <- ncol(G)
  A <- add_missing(to_alleles(G), extra_miss); A1 <- A$A1; A2 <- A$A2
  rownames(A1) <- rownames(A2) <- rownames(G)
  fr <- colMeans(G, na.rm = TRUE) / 2; freqs <- lapply(fr, function(p) pmax(c(1 - p, p), 0.001) / sum(pmax(c(1 - p, p), 0.001)))
  mu <- colMeans(is.na(A1))
  males <- ped$id[ped$sex %in% "1"]; females <- ped$id[ped$sex %in% "2"]
  tcol <- if (target == "sire") "sire" else "dam"; ocol <- if (target == "sire") "dam" else "sire"
  tok <- paste0(tcol, "_ok"); ook <- paste0(ocol, "_ok")

  ## ---- error rates from the recorded pedigree (EM) ----
  if (cfg$mode == "real") {
    tri <- ped[ped$sire_ok & ped$dam_ok, ]
    if (nrow(tri) > cfg$em_max_trios) tri <- tri[sample(nrow(tri), cfg$em_max_trios), ]
    O1 <- A1[tri$id, , drop = FALSE]; O2 <- A2[tri$id, , drop = FALSE]
    S1 <- A1[tri$sire, , drop = FALSE]; S2 <- A2[tri$sire, , drop = FALSE]
    D1 <- A1[tri$dam, , drop = FALSE]; D2 <- A2[tri$dam, , drop = FALSE]
  } else {
    sd <- t(replicate(400, c(sample(males, 1), sample(females, 1))))
    kids <- t(sapply(seq_len(400), function(i) gd_kid(sd[i, 1], sd[i, 2], A1, A2, cfg)))
    O1 <- kids[, 1:L]; O2 <- kids[, L + 1:L]
    S1 <- A1[sd[, 1], ]; S2 <- A2[sd[, 1], ]; D1 <- A1[sd[, 2], ]; D2 <- A2[sd[, 2], ]
  }
  emP <- em_pairs(freqs, rbind(O1, O1), rbind(O2, O2), rbind(D1, S1), rbind(D2, S2))
  emT <- em_trios(freqs, O1, O2, D1, D2, S1, S2)
  eps_leg <- legacy_error(O1, O2, D1, D2, S1, S2, min_typed = min(7, L))
  model <- build_model(freqs, emP$eps, emT$eps, mu)

  ## ---- choose offspring ----
  if (cfg$mode == "real") {
    elig <- ped$id[ped[[tok]] & (!other_typed | ped[[ook]])]
    offs <- if (length(elig) > cfg$n_per_batch) sample(elig, cfg$n_per_batch) else elig
  } else offs <- seq_len(cfg$n_per_batch)
  pool_all <- if (target == "sire") males else females
  n_pool_est <- length(pool_all)
  thr <- cervus_threshold(freqs, 0.01, mu, n_pool_est, prop_present, other_typed, nsim = cfg$nsim_cervus)

  P1 <- vector("list", length(offs)); out <- vector("list", length(offs))
  for (k in seq_along(offs)) {
    if (cfg$mode == "real") {
      oid <- offs[k]; tp <- ped[[tcol]][ped$id == oid]; kp <- ped[[ocol]][ped$id == oid]
      o1 <- A1[oid, ]; o2 <- A2[oid, ]; og <- ped$gen[ped$id == oid]
      pool <- setdiff(pool_all, oid)
      if (cfg$use_generation_filter && !is.na(og)) pool <- pool[ped$gen[match(pool, ped$id)] < og]
    } else {
      tp0 <- c(sample(males, 1), sample(females, 1))
      tp <- if (target == "sire") tp0[1] else tp0[2]; kp <- if (target == "sire") tp0[2] else tp0[1]
      kd <- gd_kid(tp0[1], tp0[2], A1, A2, cfg); o1 <- kd[1:L]; o2 <- kd[L + 1:L]
      pool <- pool_all
    }
    present <- runif(1) < prop_present
    if (!present) pool <- setdiff(pool, tp)
    C1 <- A1[pool, , drop = FALSE]; C2 <- A2[pool, , drop = FALSE]
    m1 <- if (other_typed && !is.na(kp)) A1[kp, ] else NULL; m2 <- if (other_typed && !is.na(kp)) A2[kp, ] else NULL
    P1[[k]] <- exact_pass1(model, o1, o2, m1, m2, C1, C2, delta = cfg$delta)
    lg <- legacy_case(freqs, eps_leg, 1 - mu, o1, o2, m1, m2, C1, C2, Nsim = cfg$nsim_pairwise, alpha = 0.01)
    cv <- cervus_delta(cervus_lods(freqs, 0.01, o1, o2, m1, m2, C1, C2))
    out[[k]] <- data.frame(true = tp, present = present, n_pool = length(pool),
      cv_top = pool[cv$top], cv_acc = is.finite(cv$lod1) && cv$lod1 > 0 && cv$delta >= thr,
      cv_score = if (is.finite(cv$lod1) && cv$lod1 > 0) cv$delta else -Inf,
      pw_top = pool[lg$top], pw_acc = lg$accept, pw_score = min(lg$p_back, lg$p_fwd),
      pool_id = I(list(pool)), stringsAsFactors = FALSE)
  }
  d <- do.call(rbind, out)
  fit <- estimate_kin_weights(P1); po <- exact_posteriors(P1, fit)
  d$pe_top <- vapply(seq_len(nrow(d)), function(k) d$pool_id[[k]][po[k, "top"]], "")
  d$pe_score <- po[, "post"]; d$pe_acc <- bfdr_select(po[, "post"], cfg$alpha); d$pool_id <- NULL
  ## relationship of a wrongly assigned animal to the true parent
  rel <- function(a, b) { if (is.na(a) || a == b) return("self")
    pa <- ped[ped$id == a, c("sire_code", "dam_code")]; pb <- ped[ped$id == b, c("sire_code", "dam_code")]
    s <- sum(!is.na(pa$sire_code) & pa$sire_code %in% pb$sire_code, !is.na(pa$dam_code) & pa$dam_code %in% pb$dam_code)
    c("other", "half sib", "full sib")[s + 1] }
  for (m in c("cv", "pw", "pe")) d[[paste0(m, "_rel")]] <- mapply(rel, d[[paste0(m, "_top")]], d$true)
  d$target <- target; d$other_typed <- other_typed; d$n_snps <- n_snps; d$extra_miss <- extra_miss
  d$prop_present <- prop_present; d$seed <- seed; d$cervus_thr <- thr
  d$pi_hat <- unname(min(1, fit$w["PO"] * fit$n_pairs / fit$n_cases)); d$wrong_sire_rate_em <- 1 - emT$pi
  d
}

## offspring drawn from two real parents (+ genotyping error, missing data)
gd_kid <- function(s, d, A1, A2, cfg) {
  L <- ncol(A1)
  pick <- function(id) { a <- A1[id, ]; b <- A2[id, ]; x <- ifelse(runif(L) < 0.5, a, b); x[is.na(a) | is.na(b)] <- NA; x }
  gs <- pick(s); gd <- pick(d)
  gs[is.na(gs)] <- sample(1:2, sum(is.na(gs)), TRUE); gd[is.na(gd)] <- sample(1:2, sum(is.na(gd)), TRUE)
  er <- runif(L) < cfg$genedrop_error; sd <- runif(L) < 0.5
  gs[er & sd] <- 3L - gs[er & sd]; gd[er & !sd] <- 3L - gd[er & !sd]
  o1 <- pmin(gs, gd); o2 <- pmax(gs, gd); ms <- runif(L) < cfg$genedrop_missing; o1[ms] <- NA; o2[ms] <- NA
  c(o1, o2)
}

## ---- scoring --------------------------------------------------------------
METHODS <- c(cv = "CERVUS", pw = "Pairwise", pe = "Pairwise-Exact")
score_batch <- function(d) do.call(rbind, lapply(names(METHODS), function(m) {
  top <- d[[paste0(m, "_top")]]; acc <- d[[paste0(m, "_acc")]]; rel <- d[[paste0(m, "_rel")]]
  ok <- acc & top == d$true; bad <- acc & top != d$true
  data.frame(method = METHODS[[m]],
             right_parent_found = 100 * mean(ok[d$present]),
             wrong_when_present = 100 * mean(bad[d$present]),
             unassigned_when_present = 100 * mean(!acc[d$present]),
             correctly_unassigned_absent = if (any(!d$present)) 100 * mean(!acc[!d$present]) else NA,
             wrong_assignments = 100 * sum(bad) / max(1, sum(acc)),
             wrong_to_full_sib = if (sum(bad)) 100 * sum(bad & rel == "full sib") / sum(bad) else NA_real_,
             top_candidate_correct = 100 * mean(d$pe_top[d$present] == d$true[d$present]))
}))

## power at a fixed false-assignment rate (threshold sweep on each method's score)
power_at_fa <- function(d, fa_levels = c(0.01, 0.02, 0.05)) do.call(rbind, lapply(names(METHODS), function(m) {
  sc <- d[[paste0(m, "_score")]]; ok <- d[[paste0(m, "_top")]] == d$true
  o <- order(sc, decreasing = TRUE); sc <- sc[o]; ok <- ok[o]; pres <- d$present[o]
  fa <- cumsum(!ok) / seq_along(ok); pw <- cumsum(ok & pres) / max(1, sum(d$present))
  fin <- is.finite(sc)
  data.frame(method = METHODS[[m]], fa_level = 100 * fa_levels,
             power = sapply(fa_levels, function(a) { i <- which(fa <= a & fin); if (length(i)) 100 * max(pw[i]) else 0 }))
}))
