## =====================================================================
## Exact, relatedness-aware case-specific parentage assignment
##
## Pass 1 (per offspring): per-locus LOD scores for every candidate genotype,
##   the candidates' LODs, and the exact LOD distribution of a candidate in
##   each relatedness class R (IBD-sharing k0, k1, k2 with the offspring):
##     U   (1, 0, 0)       unrelated
##     C8  (7/8, 1/8, 0)   e.g. half-cousin
##     C4  (3/4, 1/4, 0)   e.g. cousin, half-uncle
##     H2  (1/2, 1/2, 0)   e.g. uncle, half-sib, grandparent
##     FS  (1/4, 1/2, 1/4) full sib of the offspring (optional)
##     PO  the parent (alternative hypothesis)
##   When the dam is known, the shared gene's side matters: a paternal
##   relative (suffix p) shares the offspring's paternal gene, a maternal
##   relative (suffix m) its maternal gene, so each class is split in two.
## Pass 2 (all offspring): mixture EM for the class weights over every
##   candidate LOD -> population-calibrated null + pi-hat.
## Pass 3: posterior that the top candidate is the parent; Bayesian FDR.
## =====================================================================

KIN <- list(U = c(1, 0, 0), C8 = c(7/8, 1/8, 0), C4 = c(3/4, 1/4, 0),
            H2 = c(1/2, 1/2, 0), FS = c(1/4, 1/2, 1/4))
## class name -> (k, side)
class_spec <- function(classes, dam_known) {
  out <- list()
  for (R in classes) {
    k <- KIN[[R]]
    if (!dam_known || R %in% c("U", "FS")) out[[R]] <- list(k = k, side = "any")
    else { out[[paste0(R, "p")]] <- list(k = k, side = "pat")
           out[[paste0(R, "m")]] <- list(k = k, side = "mat") }
  }
  out
}
default_null <- function(dam_known) names(class_spec(c("U", "C8", "C4", "H2"), dam_known))

## posterior that each allele of o = {x, y} is the paternal one, given dam m
pat_post <- function(o, m, p, eps) {
  if (any(is.na(m)) || o[1] == o[2]) return(c(0.5, 0.5))
  tm <- function(u) 0.5 * (m[1] == u) + 0.5 * (m[2] == u)
  w <- c(p[o[1]] * tm(o[2]), p[o[2]] * tm(o[1]))
  w <- (1 - eps) * w + eps * p[o] * p[rev(o)]          # error: either order
  w / sum(w)
}

exact_pass1 <- function(model, off1, off2, mom1 = NULL, mom2 = NULL, C1, C2,
                        delta = 0.01, eps_override = NULL,
                        classes = c("U", "C8", "C4", "H2")) {
  L <- length(model); nc <- nrow(C1)
  dam_known <- !is.null(mom1)
  spec <- class_spec(classes, dam_known)
  lod <- integer(nc); ncmp <- integer(nc)
  D <- c(lapply(spec, function(z) list(off = 0L, p = 1)), PO = list(list(off = 0L, p = 1)))
  for (l in seq_len(L)) {
    if (is.na(off1[l])) next
    Lm <- model[[l]]; G <- Lm$G; o <- c(off1[l], off2[l]); p <- Lm$p
    m <- if (is.null(mom1) || is.na(mom1[l])) NA else c(mom1[l], mom2[l])
    eo <- if (is.null(eps_override)) NULL else eps_override[l]
    lc <- locus_case(Lm, o, m, delta, eps_override = eo)
    gi <- gidx(Lm, C1[, l], C2[, l]); ok <- !is.na(gi)
    lod[ok] <- lod[ok] + lc$r[gi[ok]]; ncmp[ok] <- ncmp[ok] + 1L
    known <- !any(is.na(m))
    eps <- if (!is.null(eo)) eo else if (known) Lm$eps3 else Lm$eps
    eta <- eps / if (known) 3 else 2                     # per-genotype error of the candidate
    f1 <- Tone(G$a1, G$a2, o[1], o[1], p)                # g carries a copy of o[1]
    f2 <- Tone(G$a1, G$a2, o[2], o[2], p)                # g carries a copy of o[2]
    pp <- pat_post(o, m, p, eps)                         # P(o[1] paternal), P(o[2] paternal)
    I2 <- as.numeric(G$a1 == o[1] & G$a2 == o[2])
    for (R in names(spec)) {
      k <- spec[[R]]$k
      sh <- switch(spec[[R]]$side, any = 0.5 * (f1 + f2),
                   pat = pp[1] * f1 + pp[2] * f2, mat = pp[2] * f1 + pp[1] * f2)
      w <- k[1] * Lm$Pg + k[2] * sh + k[3] * I2
      w <- (1 - eta) * w / sum(w) + eta * Lm$Pg           # candidate's own genotype error
      D[[R]] <- dist_add(D[[R]], lc$r, w, mu = Lm$mu)
    }
    wT <- Lm$Pg * lc$num; wT <- wT / sum(wT)
    wT <- (1 - eta) * wT + eta * Lm$Pg
    D$PO <- dist_add(D$PO, lc$r, wT, mu = Lm$mu)
  }
  list(lod = lod, ncmp = ncmp, D = D, null = names(spec))
}

## binned pmf of every class at the candidates' observed LODs
.class_dens <- function(p, cls, bin) {
  v <- p$ncmp > 0
  b <- floor(p$lod[v] / bin)
  f <- sapply(cls, function(R) {
    d <- p$D[[R]]
    g <- floor((d$off + seq_along(d$p) - 1L) / bin)
    pm <- rowsum(d$p, g)
    x <- pm[match(b, as.integer(rownames(pm)))]
    x[is.na(x)] <- 0; x
  })
  if (is.null(dim(f))) f <- matrix(f, nrow = sum(v), dimnames = list(NULL, cls))
  f
}

## EM for the relatedness-class weights, using every candidate LOD of every
## case (no candidate is excluded; the parent class PO absorbs the parents)
## the null classes are those computed in pass 1 (default U, C8, C4, H2;
## add "FS" there for overlapping generations)
estimate_kin_weights <- function(P1, cls = c(P1[[1]]$null, "PO"), bin = 10L,
                                 maxit = 2000, tol = 1e-10) {
  Fm <- do.call(rbind, lapply(P1, .class_dens, cls = cls, bin = bin)) + 1e-300
  w <- rep(1 / length(cls), length(cls))
  for (it in seq_len(maxit)) {
    num <- sweep(Fm, 2, w, "*"); z <- num / rowSums(num)
    wn <- colMeans(z)
    if (max(abs(wn - w)) < tol) { w <- wn; break }
    w <- wn
  }
  list(w = setNames(w, cls), n_pairs = nrow(Fm), n_cases = length(P1), bin = bin)
}

## posterior probability that the top-LOD candidate is the parent
##   P(j | data) = (pi/n) LR_j / ((1 - pi) + (pi/n) sum_k LR_k),
##   LR_j = f_PO(LOD_j) / f_null(LOD_j), f_null = sum_R w_R f_R (R != PO)
exact_posteriors <- function(P1, fit, pi = NULL) {
  w <- fit$w; nullc <- setdiff(names(w), "PO")
  wn <- w[nullc] / sum(w[nullc])
  if (is.null(pi)) pi <- min(1 - 1e-6, w["PO"] * fit$n_pairs / fit$n_cases)
  t(sapply(P1, function(p) {
    v <- which(p$ncmp > 0); n <- length(v)
    if (!n) return(c(top = NA, post = 0, lod1 = NA))
    f <- .class_dens(p, c(nullc, "PO"), fit$bin)
    fN <- as.vector(f[, nullc, drop = FALSE] %*% wn) + 1e-300
    LR <- (f[, "PO"] + 1e-300) / fN
    j <- which.max(p$lod[v])
    post <- (pi / n) * LR[j] / ((1 - pi) + (pi / n) * sum(LR))
    c(top = v[j], post = unname(post), lod1 = p$lod[v[j]])
  }))
}

## Bayesian FDR: assign the largest set of cases whose mean (1 - post) <= q
bfdr_select <- function(post, q = 0.05) {
  o <- order(post, decreasing = TRUE)
  cm <- cumsum(1 - post[o]) / seq_along(o)
  k <- max(c(0, which(cm <= q)))
  sel <- rep(FALSE, length(post)); if (k > 0) sel[o[1:k]] <- TRUE
  sel
}
