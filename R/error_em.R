## =====================================================================
## Locus-specific error-rate estimation
##  (a) EM on recorded parent-offspring pairs (mixture: true link vs
##      unrelated), and on trios (mixture: sire correct vs sire wrong,
##      dam assumed correct)
##  (b) legacy heuristic used in the 2025 Pairwise algorithm
## =====================================================================

.pmat <- function(freqs, X1, X2) {
  sapply(seq_along(freqs), function(l) {
    out <- rep(NA_real_, nrow(X1)); ok <- !is.na(X1[, l])
    out[ok] <- hwe(X1[ok, l], X2[ok, l], freqs[[l]]); out
  })
}

em_pairs <- function(freqs, O1, O2, A1, A2, eps0 = 0.01, pi0 = 0.9,
                     maxit = 1000, tol = 1e-8) {
  L <- length(freqs); np <- nrow(O1)
  obs <- !is.na(O1) & !is.na(A1)
  Po <- matrix(1, np, L); Tm <- matrix(0, np, L)
  for (l in seq_len(L)) {
    ok <- obs[, l]; p <- freqs[[l]]
    Po[ok, l] <- hwe(O1[ok, l], O2[ok, l], p)
    Tm[ok, l] <- Tone(O1[ok, l], O2[ok, l], A1[ok, l], A2[ok, l], p)
  }
  eps <- rep(eps0, L); pi <- pi0
  for (it in seq_len(maxit)) {
    E <- matrix(eps, np, L, byrow = TRUE)
    A <- (1 - E) * Tm + E * Po
    L1 <- rowSums(log(A) * obs); L0 <- rowSums(log(Po) * obs)
    w <- plogis(qlogis(pi) + L1 - L0)
    R <- E * Po / A
    eps_new <- colSums(w * R * obs) / colSums(w * obs)
    eps_new <- pmin(pmax(eps_new, 1e-5), 0.5)
    pi_new <- min(max(mean(w), 1e-4), 1 - 1e-6)
    done <- max(abs(eps_new - eps)) < tol && abs(pi_new - pi) < tol
    eps <- eps_new; pi <- pi_new
    if (done) break
  }
  list(eps = eps, pi = pi, w = w, iter = it)
}

em_trios <- function(freqs, O1, O2, M1, M2, A1, A2, eps0 = 0.01, pi0 = 0.9,
                     maxit = 1000, tol = 1e-8) {
  L <- length(freqs); np <- nrow(O1)
  oo <- !is.na(O1); mo <- !is.na(M1); ao <- !is.na(A1)
  use <- oo & (mo | ao)
  Po <- matrix(1, np, L); TA <- matrix(0, np, L); TB <- matrix(0, np, L)
  ## TA: transmission under "recorded sire correct"; TB: under "sire wrong"
  ## typeA: 1 = both parents typed, 2 = only sire, 3 = only dam
  typ <- matrix(0L, np, L)
  for (l in seq_len(L)) {
    p <- freqs[[l]]
    i1 <- which(use[, l] & mo[, l] & ao[, l])
    i2 <- which(use[, l] & !mo[, l] & ao[, l])
    i3 <- which(use[, l] & mo[, l] & !ao[, l])
    ii <- which(use[, l])
    Po[ii, l] <- hwe(O1[ii, l], O2[ii, l], p)
    TA[i1, l] <- Ttwo(O1[i1, l], O2[i1, l], M1[i1, l], M2[i1, l], A1[i1, l], A2[i1, l])
    TB[i1, l] <- Tone(O1[i1, l], O2[i1, l], M1[i1, l], M2[i1, l], p)
    TA[i2, l] <- Tone(O1[i2, l], O2[i2, l], A1[i2, l], A2[i2, l], p)
    TB[i2, l] <- NA                         # sire wrong & no dam: B = Po
    TA[i3, l] <- Tone(O1[i3, l], O2[i3, l], M1[i3, l], M2[i3, l], p)
    TB[i3, l] <- TA[i3, l]
    typ[i1, l] <- 1L; typ[i2, l] <- 2L; typ[i3, l] <- 3L
  }
  eps <- rep(eps0, L); pi <- pi0
  for (it in seq_len(maxit)) {
    E <- matrix(eps, np, L, byrow = TRUE)
    A <- (1 - E) * TA + E * Po
    B <- ifelse(typ == 2L, Po, (1 - E) * TB + E * Po)
    A[!use] <- 1; B[!use] <- 1
    L1 <- rowSums(log(A)); L0 <- rowSums(log(B))
    w <- plogis(qlogis(pi) + L1 - L0)
    RA <- E * Po / A
    RB <- ifelse(typ == 2L, E, E * Po / B)
    num <- colSums((w * RA + (1 - w) * RB) * use)
    eps_new <- pmin(pmax(num / colSums(use), 1e-5), 0.5)
    pi_new <- min(max(mean(w), 1e-4), 1 - 1e-6)
    done <- max(abs(eps_new - eps)) < tol && abs(pi_new - pi) < tol
    eps <- eps_new; pi <- pi_new
    if (done) break
  }
  list(eps = eps, pi = pi, w = w, iter = it)
}

## Legacy (2025) heuristic: exclusion counting on dam-offspring and
## sire-offspring pairs, keeping pairs compatible at >= 90% of loci
legacy_error <- function(O1, O2, M1, M2, A1, A2, min_typed = 7, floor_e = 0.001) {
  mism <- function(P1, P2) {
    obs <- !is.na(O1) & !is.na(P1)
    share <- (O1 == P1) | (O1 == P2) | (O2 == P1) | (O2 == P2)
    mis <- obs & !share
    keep <- rowSums(obs) >= min_typed &
      (1 - rowSums(mis) / pmax(rowSums(obs), 1)) >= 0.9
    colSums(mis[keep, , drop = FALSE]) / (2 * colSums(obs[keep, , drop = FALSE]))
  }
  e <- mism(M1, M2) + mism(A1, A2)
  if (min(e) < floor_e) e <- e + (floor_e - min(e))
  e
}
