## =====================================================================
## Simulation of a hierarchically mated breeding population
##  G0 founders -> G1 -> G2 (reference generation with recorded,
##  partly wrong pedigree) -> G3 (offspring to be assigned)
##  Each generation: n_sire sires x dams_per_sire dams x offs_per_dam
## =====================================================================

make_panel <- function(type = c("STR", "SNP"), L, kmin = 6, kmax = 12) {
  type <- match.arg(type)
  lapply(seq_len(L), function(l) {
    if (type == "SNP") { q <- runif(1, 0.05, 0.5); return(c(q, 1 - q)) }
    k <- sample(kmin:kmax, 1)
    p <- rgamma(k, shape = 1.5); p <- p / sum(p)
    p <- pmax(p, 0.01); p / sum(p)
  })
}

.found <- function(n, freqs) {
  L <- length(freqs)
  G1 <- G2 <- matrix(0L, n, L)
  for (l in seq_len(L)) {
    a <- .rall(n, freqs[[l]]); b <- .rall(n, freqs[[l]])
    G1[, l] <- pmin(a, b); G2[, l] <- pmax(a, b)
  }
  list(G1 = G1, G2 = G2)
}

.mate <- function(sires, dams, n_off, X1, X2) {
  ## X1/X2: genotype matrices indexed by individual id
  L <- ncol(X1); n <- length(sires)
  pick <- function(id) {
    s <- matrix(runif(length(id) * L) < 0.5, length(id), L)
    ifelse(s, X1[id, , drop = FALSE], X2[id, , drop = FALSE])
  }
  a <- pick(sires); b <- pick(dams)
  list(G1 = pmin(a, b), G2 = pmax(a, b))
}

simulate_population <- function(freqs, n_found = 400, n_sire = 50,
                                 dams_per_sire = 2, offs_per_dam = 4,
                                 offs_final = 2) {
  ped <- data.frame(id = seq_len(n_found), sire = NA_integer_, dam = NA_integer_,
                    sex = rep(c("M", "F"), length.out = n_found), gen = 0L)
  g <- .found(n_found, freqs); X1 <- g$G1; X2 <- g$G2
  for (gen in 1:3) {
    prev <- ped[ped$gen == gen - 1, ]
    sires <- sample(prev$id[prev$sex == "M"], n_sire)
    dams <- sample(prev$id[prev$sex == "F"], n_sire * dams_per_sire)
    nod <- if (gen == 3) offs_final else offs_per_dam
    dam_v <- rep(dams, each = nod)
    sire_v <- rep(rep(sires, each = dams_per_sire), each = nod)
    kids <- .mate(sire_v, dam_v, 1, X1, X2)
    ids <- max(ped$id) + seq_along(dam_v)
    ped <- rbind(ped, data.frame(id = ids, sire = sire_v, dam = dam_v,
                                 sex = sample(c("M", "F"), length(ids), TRUE), gen = gen))
    X1 <- rbind(X1, kids$G1); X2 <- rbind(X2, kids$G2)
  }
  list(ped = ped, T1 = X1, T2 = X2)   # true genotypes, row = id
}

## observed genotypes: per-genotype error rate eps_true[l] (one allele
## replaced by a different allele drawn from the frequencies) and
## missing rate mu_true[l]
observe <- function(T1, T2, freqs, eps_true, mu_true) {
  O1 <- T1; O2 <- T2; n <- nrow(T1)
  for (l in seq_along(freqs)) {
    p <- freqs[[l]]
    er <- which(runif(n) < eps_true[l])
    for (i in er) {
      if (runif(1) < 0.5) O1[i, l] <- .rall_excl(1, p, O1[i, l])
      else O2[i, l] <- .rall_excl(1, p, O2[i, l])
    }
    s <- .srt(O1[, l], O2[, l]); O1[, l] <- s[[1]]; O2[, l] <- s[[2]]
    ms <- runif(n) < mu_true[l]
    O1[ms, l] <- NA; O2[ms, l] <- NA
  }
  list(O1 = O1, O2 = O2)
}

est_freqs <- function(O1, O2, kvec, floor_p = 1e-3) {
  lapply(seq_along(kvec), function(l) {
    a <- c(O1[, l], O2[, l]); a <- a[!is.na(a)]
    p <- tabulate(a, nbins = kvec[l]) / length(a)
    p <- pmax(p, floor_p); p / sum(p)
  })
}
