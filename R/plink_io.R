## =====================================================================
## PLINK binary reader (.bed/.bim/.fam) in base R, read in SNP chunks so
## that only SNPs passing the MAF / missingness filter are kept in memory.
## Uses the genio package instead when it is installed and use_genio = TRUE.
## Genotypes are returned as animals x SNPs, coded 0/1/2 (copies of allele
## A1 of the .bim file), NA = missing.
## =====================================================================

read_bim <- function(prefix) {
  b <- read.table(paste0(prefix, ".bim"), header = FALSE, colClasses = "character")
  names(b) <- c("chr", "id", "cm", "pos", "alt", "ref")
  b$pos <- as.numeric(b$pos); b
}
read_fam <- function(prefix) {
  f <- read.table(paste0(prefix, ".fam"), header = FALSE, colClasses = "character")
  names(f) <- c("fam", "id", "pat", "mat", "sex", "pheno"); f
}

## decode one block of SNP-major .bed bytes into an n x m matrix (A1 dosage)
.decode_block <- function(raw_bytes, n, m) {
  bps <- ceiling(n / 4)
  v <- as.integer(raw_bytes)
  M <- matrix(v, nrow = bps, ncol = m)
  out <- matrix(NA_integer_, n, m)
  lut <- c(2L, NA_integer_, 1L, 0L)              # 00 hom A1, 01 missing, 10 het, 11 hom A2
  for (k in 0:3) {
    idx <- seq(k + 1, n, by = 4)
    if (!length(idx)) next
    codes <- bitwAnd(bitwShiftR(M[seq_along(idx), , drop = FALSE], 2L * k), 3L)
    out[idx, ] <- lut[codes + 1L]
  }
  out
}

read_plink_filtered <- function(prefix, maf_min = 0.4, maf_max = 0.5, max_miss = 0.1,
                                autosomes_only = TRUE, chunk = 2000, use_genio = TRUE) {
  bim <- read_bim(prefix); fam <- read_fam(prefix)
  n <- nrow(fam); p <- nrow(bim)
  keep_chr <- if (autosomes_only) suppressWarnings(!is.na(as.integer(bim$chr)) & as.integer(bim$chr) %in% 1:99) else rep(TRUE, p)
  if (use_genio && requireNamespace("genio", quietly = TRUE)) {
    message("reading with genio ...")
    d <- genio::read_plink(prefix, verbose = FALSE)
    X <- t(d$X)                                   # animals x SNPs
    ## genio counts the reference allele; direction does not matter for MAF or parentage
  } else {
    message("reading .bed in chunks (base R) ...")
    con <- file(paste0(prefix, ".bed"), "rb"); on.exit(close(con))
    magic <- readBin(con, "raw", 3)
    if (!identical(magic, as.raw(c(0x6c, 0x1b, 0x01)))) stop("not a SNP-major PLINK .bed file")
    bps <- ceiling(n / 4); keepX <- list(); keepIdx <- integer(0)
    for (s in seq(1, p, by = chunk)) {
      m <- min(chunk, p - s + 1)
      blk <- .decode_block(readBin(con, "raw", bps * m), n, m)
      called <- colSums(!is.na(blk)); fr <- colSums(blk, na.rm = TRUE) / (2 * pmax(called, 1))
      maf <- pmin(fr, 1 - fr); miss <- 1 - called / n
      ok <- which(keep_chr[s:(s + m - 1)] & called > 0 & maf >= maf_min & maf <= maf_max & miss <= max_miss)
      if (length(ok)) { keepX[[length(keepX) + 1]] <- blk[, ok, drop = FALSE]; keepIdx <- c(keepIdx, s - 1 + ok) }
    }
    X <- do.call(cbind, keepX); bim <- bim[keepIdx, ]
    rownames(X) <- fam$id; colnames(X) <- bim$id
    return(list(X = X, bim = bim, fam = fam, n_snps_total = p))
  }
  called <- colSums(!is.na(X)); fr <- colSums(X, na.rm = TRUE) / (2 * pmax(called, 1))
  maf <- pmin(fr, 1 - fr); miss <- 1 - called / n
  ok <- which(keep_chr & called > 0 & maf >= maf_min & maf <= maf_max & miss <= max_miss)
  X <- X[, ok, drop = FALSE]; rownames(X) <- fam$id; colnames(X) <- bim$id[ok]
  list(X = X, bim = bim[ok, ], fam = fam, n_snps_total = p)
}

## writer, used only to build the self-test data set
write_plink <- function(prefix, X, bim, fam) {
  n <- nrow(X); bps <- ceiling(n / 4)
  write.table(bim, paste0(prefix, ".bim"), quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")
  write.table(fam, paste0(prefix, ".fam"), quote = FALSE, row.names = FALSE, col.names = FALSE, sep = " ")
  con <- file(paste0(prefix, ".bed"), "wb"); on.exit(close(con))
  writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con)
  code <- function(g) ifelse(is.na(g), 1L, ifelse(g == 2, 0L, ifelse(g == 1, 2L, 3L)))
  for (j in seq_len(ncol(X))) {
    cj <- code(X[, j]); cj <- c(cj, rep(0L, bps * 4 - n))
    M <- matrix(cj, nrow = 4)
    writeBin(as.raw(M[1, ] + 4L * M[2, ] + 16L * M[3, ] + 64L * M[4, ]), con)
  }
}
