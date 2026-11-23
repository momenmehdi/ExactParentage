## =====================================================================
## Comparators
##  (1) Legacy Pairwise (Amiri Roudbar et al. 2025): legacy LOD formula,
##      heuristic error rates, Monte Carlo backward (assignment) and
##      forward (paternity) distributions, accept top candidate if both
##      p >= alpha
##  (2) CERVUS-style: single error rate, LOD1/Delta, population-level
##      simulation of the Delta threshold at 95 % confidence
## =====================================================================

## legacy per-locus LOD (vectorised over o / a; m scalar pair or NA)
lam_legacy <- function(o1, o2, a1, a2, m, p, e) {
  Po <- hwe(o1, o2, p)
  Ta <- Tone(o1, o2, a1, a2, p)
  if (any(is.na(m))) {
    num <- (1 - e)^2 * Ta + e * (1 - e)^2 * Po + e^2 * Po
    den <- ((1 - e)^2 + e * (1 - e)^2 + e^2) * Po
  } else {
    Tm <- Tone(o1, o2, m[1], m[2], p)
    Tma <- Ttwo(o1, o2, m[1], m[2], a1, a2)
    num <- (1 - e)^3 * Tma + e * (1 - e)^2 * (Tm + Ta + Po) +
      e^2 * (1 - e)^3 * Po + e^3 * Po
    den <- (1 - e)^3 * Tm + e * (1 - e)^2 * (Tm + Po) +
      e^2 * (1 - e)^3 * Po + e^3 * Po
  }
  log(num / den)
}

.srt <- function(x, y) list(pmin(x, y), pmax(x, y))
.rall <- function(n, p) sample.int(length(p), n, replace = TRUE, prob = p)
.rall_excl <- function(n, p, excl) {
  q <- p; q[excl] <- 0
  if (sum(q) == 0) q <- p
  sample.int(length(p), n, replace = TRUE, prob = q)
}

legacy_case <- function(freqs, eps, typed, off1, off2, mom1 = NULL, mom2 = NULL,
                        C1, C2, Nsim = 1000, alpha = 0.01) {
  L <- length(freqs); nc <- nrow(C1)
  getm <- function(l) if (is.null(mom1) || is.na(mom1[l])) NA else c(mom1[l], mom2[l])
  lod <- numeric(nc); ncmp <- integer(nc)
  for (l in seq_len(L)) {
    if (is.na(off1[l])) next
    ok <- !is.na(C1[, l])
    lod[ok] <- lod[ok] + lam_legacy(off1[l], off2[l], C1[ok, l], C2[ok, l],
                                    getm(l), freqs[[l]], eps[l])
    ncmp[ok] <- ncmp[ok] + 1L
  }
  if (!any(ncmp > 0)) return(list(top = NA, accept = FALSE))
  lod[ncmp == 0] <- -Inf
  top <- which.max(lod); x <- lod[top]
  ## backward simulation: genotypes of a true parent built from offspring
  back <- numeric(Nsim)
  for (l in seq_len(L)) {
    if (is.na(off1[l])) next
    p <- freqs[[l]]; m <- getm(l)
    oal <- unique(c(off1[l], off2[l]))
    cand <- if (!any(is.na(m))) setdiff(oal, m) else oal
    if (length(cand) == 0) cand <- oal
    a2 <- if (length(cand) == 1) rep(cand, Nsim) else sample(cand, Nsim, TRUE)
    a1 <- .rall(Nsim, p)
    err <- runif(Nsim) < eps[l] / 2
    if (any(err)) a2[err] <- .rall_excl(sum(err), p, oal)
    s <- .srt(a1, a2)
    lam <- lam_legacy(off1[l], off2[l], s[[1]], s[[2]], m, p, eps[l])
    miss <- runif(Nsim) > typed[l]
    lam[miss] <- 0
    back <- back + lam
  }
  ## forward simulation: offspring generated from top candidate (+ mother)
  fwd <- numeric(Nsim)
  for (l in seq_len(L)) {
    if (is.na(off1[l]) || is.na(C1[top, l])) next
    p <- freqs[[l]]; m <- getm(l)
    a <- c(C1[top, l], C2[top, l])
    x1 <- a[sample.int(2, Nsim, TRUE)]
    x2 <- if (!any(is.na(m))) m[sample.int(2, Nsim, TRUE)] else .rall(Nsim, p)
    err <- runif(Nsim) < eps[l] / 2
    if (any(err)) x1[err] <- .rall_excl(sum(err), p, a)
    if (!any(is.na(m))) {
      err2 <- runif(Nsim) < eps[l] / 2
      if (any(err2)) x2[err2] <- .rall_excl(sum(err2), p, m)
    }
    s <- .srt(x1, x2)
    fwd <- fwd + lam_legacy(s[[1]], s[[2]], a[1], a[2], m, p, eps[l])
  }
  p_back <- mean(back <= x); p_fwd <- mean(fwd <= x)
  list(top = top, lod1 = x, p_back = p_back, p_fwd = p_fwd,
       accept = (p_back >= alpha) && (p_fwd >= alpha))
}

## ---------------- CERVUS-style ----------------
## per-candidate LOD with a single error rate (Kalinowski et al. 2007 form)
cervus_lods <- function(freqs, e, off1, off2, mom1, mom2, C1, C2) {
  L <- length(freqs); nc <- nrow(C1); lod <- numeric(nc); ncmp <- integer(nc)
  for (l in seq_len(L)) {
    if (is.na(off1[l])) next
    p <- freqs[[l]]; ok <- !is.na(C1[, l])
    Po <- hwe(off1[l], off2[l], p)
    known <- !is.null(mom1) && !is.na(mom1[l])
    if (known) {
      num <- (1 - e) * Ttwo(off1[l], off2[l], mom1[l], mom2[l], C1[ok, l], C2[ok, l]) + e * Po
      den <- (1 - e) * Tone(off1[l], off2[l], mom1[l], mom2[l], p) + e * Po
    } else {
      num <- (1 - e) * Tone(off1[l], off2[l], C1[ok, l], C2[ok, l], p) + e * Po
      den <- Po
    }
    lod[ok] <- lod[ok] + log(num / den); ncmp[ok] <- ncmp[ok] + 1L
  }
  lod[ncmp == 0] <- -Inf
  lod
}

cervus_delta <- function(lod) {
  o <- order(lod, decreasing = TRUE)
  l1 <- lod[o[1]]; l2 <- if (length(o) > 1) lod[o[2]] else -Inf
  list(top = o[1], lod1 = l1, delta = l1 - l2)
}

## simulate the Delta threshold (CERVUS 'simulation of parentage analysis'),
## vectorised over simulated offspring x candidates
cervus_threshold <- function(freqs, e_assumed, mu, n_cand, prop_sampled,
                             mother_known, nsim = 2000, conf = 0.95) {
  L <- length(freqs); N <- nsim * n_cand
  sampled <- runif(nsim) < prop_sampled
  cid <- rep(seq_len(nsim), each = n_cand)            # simulated case of each candidate
  first <- seq(1, N, by = n_cand)                      # candidate 1 = true sire if sampled
  obsg <- function(a, b, p, e, mu) {                   # add error + missingness
    n <- length(a); er <- runif(n) < e; side <- runif(n) < 0.5
    nw <- .rall(n, p)
    a[er & side] <- nw[er & side]; b[er & !side] <- nw[er & !side]
    s <- .srt(a, b); ms <- runif(n) < mu
    s[[1]][ms] <- NA; s[[2]][ms] <- NA; s
  }
  lod <- numeric(N); ok_any <- rep(FALSE, N)
  for (l in seq_len(L)) {
    p <- freqs[[l]]
    c1 <- .rall(N, p); c2 <- .rall(N, p)
    s1 <- .rall(nsim, p); s2 <- .rall(nsim, p)           # unsampled true sire
    s1[sampled] <- c1[first][sampled]; s2[sampled] <- c2[first][sampled]
    m1 <- .rall(nsim, p); m2 <- .rall(nsim, p)
    pa <- ifelse(runif(nsim) < 0.5, s1, s2); ma <- ifelse(runif(nsim) < 0.5, m1, m2)
    og <- obsg(pmin(pa, ma), pmax(pa, ma), p, e_assumed, mu[l])
    cg <- obsg(c1, c2, p, e_assumed, mu[l])
    mg <- obsg(m1, m2, p, e_assumed, mu[l])
    o1 <- og[[1]][cid]; o2 <- og[[2]][cid]
    use <- !is.na(o1) & !is.na(cg[[1]])
    Po <- hwe(o1[use], o2[use], p)
    if (mother_known) {
      mm1 <- mg[[1]][cid][use]; mm2 <- mg[[2]][cid][use]
      kn <- !is.na(mm1)
      num <- den <- numeric(sum(use))
      num[kn] <- (1 - e_assumed) * Ttwo(o1[use][kn], o2[use][kn], mm1[kn], mm2[kn],
                                        cg[[1]][use][kn], cg[[2]][use][kn]) + e_assumed * Po[kn]
      den[kn] <- (1 - e_assumed) * Tone(o1[use][kn], o2[use][kn], mm1[kn], mm2[kn], p) + e_assumed * Po[kn]
      num[!kn] <- (1 - e_assumed) * Tone(o1[use][!kn], o2[use][!kn], cg[[1]][use][!kn],
                                         cg[[2]][use][!kn], p) + e_assumed * Po[!kn]
      den[!kn] <- Po[!kn]
    } else {
      num <- (1 - e_assumed) * Tone(o1[use], o2[use], cg[[1]][use], cg[[2]][use], p) + e_assumed * Po
      den <- Po
    }
    lod[use] <- lod[use] + log(num / den); ok_any[use] <- TRUE
  }
  lod[!ok_any] <- -Inf
  M <- matrix(lod, nrow = n_cand)                      # columns = simulated cases
  top <- apply(M, 2, which.max)
  srt <- apply(M, 2, function(x) sort(x, decreasing = TRUE)[1:2])
  res <- cbind(srt[1, ], srt[1, ] - srt[2, ], sampled & top == 1)
  ok <- res[, 1] > 0
  cand <- sort(unique(round(res[ok, 2], 2)))
  thr <- Inf
  for (d in cand) {
    sel <- ok & res[, 2] >= d
    if (sum(sel) >= 20 && mean(res[sel, 3]) >= conf) { thr <- d; break }
  }
  thr
}
