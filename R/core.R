## =====================================================================
## PairwiseExact: core likelihoods and exact case-specific distributions
## Genotypes are coded as integer allele pairs (a1 <= a2), NA = missing.
## =====================================================================

## ---- basic genotype probabilities (vectorised) -----------------------
hwe <- function(x, y, p) {
  hom <- (x == y)
  hom * p[x]^2 + (!hom) * 2 * p[x] * p[y]
}

## T(o | a): offspring genotype given one parent a, other gamete random
Tone <- function(o1, o2, a1, a2, p) {
  hom <- (o1 == o2)
  f <- function(u) hom * (u == o1) * p[o1] +
    (!hom) * ((u == o1) * p[o2] + (u == o2) * p[o1])
  0.5 * (f(a1) + f(a2))
}

## T(o | m, a): Mendelian transmission from two parents
Ttwo <- function(o1, o2, m1, m2, a1, a2) {
  mm <- function(u, v) (pmin(u, v) == o1 & pmax(u, v) == o2)
  (mm(m1, a1) + mm(m1, a2) + mm(m2, a1) + mm(m2, a2)) / 4
}

## ---- genotype enumeration for a locus --------------------------------
enum_geno <- function(k) {
  g <- which(upper.tri(diag(k), diag = TRUE), arr.ind = TRUE)
  a1 <- g[, 1]; a2 <- g[, 2]
  idx <- matrix(NA_integer_, k, k)
  idx[cbind(a1, a2)] <- seq_along(a1)
  idx[cbind(a2, a1)] <- seq_along(a1)
  list(a1 = a1, a2 = a2, idx = idx, n = length(a1))
}

## Build per-locus model objects (frequencies, error, missingness,
## and the full-sib kernel K_FS[t, g] = P(g | t, full sib)).
build_model <- function(freqs, eps_pair, eps_trio = eps_pair, mu) {
  L <- length(freqs)
  lapply(seq_len(L), function(l) {
    p <- freqs[[l]]; k <- length(p)
    G <- enum_geno(k)
    Pg <- hwe(G$a1, G$a2, p)
    ## M1[t, g] = P(g | g shares exactly one random IBD gene with t)
    M1 <- t(sapply(seq_len(G$n), function(t)
      Tone(G$a1, G$a2, G$a1[t], G$a2[t], p)))
    if (G$n == 1) M1 <- matrix(M1, 1, 1)
    KFS <- 0.25 * matrix(Pg, G$n, G$n, byrow = TRUE) + 0.5 * M1 + 0.25 * diag(G$n)
    list(k = k, p = p, G = G, Pg = Pg, KFS = KFS,
         eps = eps_pair[l], eps3 = eps_trio[l], mu = mu[l])
  })
}

## ---- per-locus case quantities ---------------------------------------
## o = c(o1, o2) (offspring, observed), m = c(m1, m2) or NA (known parent)
## Returns integer LOD scores r[g] (grid delta) for every candidate
## genotype g, the numerator likelihood (for the true-parent posterior)
locus_case <- function(Lm, o, m, delta, eps_override = NULL) {
  G <- Lm$G; p <- Lm$p
  known <- !any(is.na(m))
  eps <- if (!is.null(eps_override)) eps_override else if (known) Lm$eps3 else Lm$eps
  Po <- hwe(o[1], o[2], p)
  if (known) {
    num <- (1 - eps) * Ttwo(o[1], o[2], m[1], m[2], G$a1, G$a2) + eps * Po
    den <- (1 - eps) * Tone(o[1], o[2], m[1], m[2], p) + eps * Po
  } else {
    num <- (1 - eps) * Tone(o[1], o[2], G$a1, G$a2, p) + eps * Po
    den <- Po
  }
  lam <- log(num / den)
  list(r = as.integer(round(lam / delta)), lam = lam, num = num)
}

## ---- exact distribution of a sum of independent discrete scores -----
## Distribution object: integer offset + probability vector on grid
dist_add <- function(d, r, w, mu = 0, trim = 1e-16) {
  if (mu > 0) { r <- c(r, 0L); w <- c(w * (1 - mu), mu) }
  agg <- rowsum(w, r)
  rv <- as.integer(rownames(agg)); wv <- as.numeric(agg)
  lo <- min(rv); hi <- max(rv); n <- length(d$p)
  out <- numeric(n + hi - lo)
  for (j in seq_along(rv)) {
    s <- rv[j] - lo
    ii <- (s + 1):(s + n)
    out[ii] <- out[ii] + wv[j] * d$p
  }
  off <- d$off + lo
  ## trim negligible tails (keeps vectors short; affects p < trim only)
  cs <- cumsum(out); rc <- rev(cumsum(rev(out)))
  a <- which(cs > trim)[1]; b <- max(which(rc > trim))
  list(off = off + a - 1L, p = out[a:b])
}
dist_tail_ge <- function(d, x) {   # P(S >= x), x on the integer grid
  i <- x - d$off + 1L
  if (i <= 1L) return(1)
  if (i > length(d$p)) return(0)
  min(1, max(0, sum(d$p[i:length(d$p)])))
}
dist_mean <- function(d, delta) sum((d$off + seq_along(d$p) - 1L) * d$p) * delta

## genotype index of individual(s) at locus l
gidx <- function(Lm, g1, g2) {
  out <- rep(NA_integer_, length(g1))
  ok <- !is.na(g1) & !is.na(g2)
  out[ok] <- Lm$G$idx[cbind(g1[ok], g2[ok])]
  out
}
