#!/usr/bin/env Rscript
# ==============================================================================
# test_gemmavar.R
#
# Smoke / sanity tests for GEMMAvar (run_modified_gemma) against default GEMMA
# (run_default_gemma), using the "mouse100" example data shipped with the
# `gemma2` R package.
#
# Usage:
#   Rscript test_gemmavar.R [options]
#
# Options (all optional):
#   --core      <file>   Path to the core functions file   (default: gemmavar.R)
#   --data_dir  <dir>    Directory with mouse100.* files   (default: gemma2 extdata)
#   --pheno_col <int>    Phenotype column to analyse       (default: 1)
#   --n_snps    <int>    Number of random SNPs to scan     (default: 200)
#   --all                Scan every SNP passing the MAF filter
#   --n_check   <int>    SNPs used in the equivalence tests (default: 20)
#   --shrink    <num>    lambda_shrink for the scan        (default: 0.2)
#   --maf       <num>    Minor allele frequency cutoff     (default: 0.05)
#   --cores     <int>    Cores for the scan (Unix only)    (default: 1)
#   --seed      <int>    RNG seed                          (default: 42)
#   --out       <dir>    Output directory                  (default: gemmavar_test_output)
#   --no_center          Do not centre the kinship matrix
# ==============================================================================

suppressPackageStartupMessages({
  library(parallel)  # pygemma() uses makeCluster()/parLapply() when nproc > 1
})

# ------------------------------------------------------------------------------
# 0. Command-line parsing
# ------------------------------------------------------------------------------
parse_args <- function(argv) {
  opts <- list(core = NULL, data_dir = NULL, pheno_col = 1L, n_snps = 200L,
               all = FALSE, n_check = 20L, shrink = 0.2, maf = 0.05,
               cores = 1L, seed = 42L, out = "gemmavar_test_output",
               center = TRUE)
  i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    nxt <- function() { i <<- i + 1; argv[i] }
    switch(a,
      "--core"      = opts$core      <- nxt(),
      "--data_dir"  = opts$data_dir  <- nxt(),
      "--pheno_col" = opts$pheno_col <- as.integer(nxt()),
      "--n_snps"    = opts$n_snps    <- as.integer(nxt()),
      "--all"       = opts$all       <- TRUE,
      "--n_check"   = opts$n_check   <- as.integer(nxt()),
      "--shrink"    = opts$shrink    <- as.numeric(nxt()),
      "--maf"       = opts$maf       <- as.numeric(nxt()),
      "--cores"     = opts$cores     <- as.integer(nxt()),
      "--seed"      = opts$seed      <- as.integer(nxt()),
      "--out"       = opts$out       <- nxt(),
      "--no_center" = opts$center    <- FALSE,
      stop("Unknown argument: ", a)
    )
    i <- i + 1
  }
  opts
}
opts <- parse_args(commandArgs(trailingOnly = TRUE))
set.seed(opts$seed)
dir.create(opts$out, showWarnings = FALSE, recursive = TRUE)

# Locate the directory containing this script (for the default core file path)
script_dir <- {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1) dirname(normalizePath(f)) else getwd()
}
if (is.null(opts$core)) opts$core <- file.path(script_dir, "gemmavar.R")
if (!file.exists(opts$core)) {
  stop("Core file not found: ", opts$core,
       "\n  Save the core functions as 'gemmavar.R' or pass --core <file>.")
}

# Windows cannot fork
if (.Platform$OS.type == "windows" && opts$cores > 1) {
  message("mclapply is not supported on Windows; using --cores 1")
  opts$cores <- 1L
}

# ------------------------------------------------------------------------------
# 1. Source GEMMAvar core functions
# ------------------------------------------------------------------------------
source(opts$core)
stopifnot(exists("pygemma"), exists("run_default_gemma"), exists("run_modified_gemma"))

# ------------------------------------------------------------------------------
# 2. Small test harness
# ------------------------------------------------------------------------------
n_pass <- 0L
n_fail <- 0L
check <- function(name, cond, detail = "") {
  ok <- isTRUE(cond)
  cat(sprintf("  [%s] %s%s\n", if (ok) "PASS" else "FAIL", name,
              if (nzchar(detail)) paste0("  (", detail, ")") else ""))
  if (ok) n_pass <<- n_pass + 1L else n_fail <<- n_fail + 1L
  invisible(ok)
}
section <- function(txt) cat("\n", strrep("=", 70), "\n", txt, "\n",
                             strrep("=", 70), "\n", sep = "")
neglog10 <- function(p) -log10(pmax(p, .Machine$double.xmin))
lambda_gc <- function(p) {
  p <- p[is.finite(p) & p > 0 & p <= 1]
  median(qchisq(p, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1)
}
center_kinship_local <- function(K) {
  n <- nrow(K)
  H <- diag(n) - matrix(1 / n, n, n)
  H %*% K %*% H
}
# Apply fn to each index; returns a numeric vector (NA on failure)
scan_snps <- function(idx, fn) {
  res <- mclapply(idx, fn, mc.cores = opts$cores)
  vapply(res, function(r) if (is.numeric(r) && length(r) == 1) r else NA_real_,
         numeric(1))
}

# ------------------------------------------------------------------------------
# 3. Load mouse100 data
# ------------------------------------------------------------------------------
section("1. Loading mouse100 data")

data_dir <- opts$data_dir
if (is.null(data_dir)) {
  if (!requireNamespace("gemma2", quietly = TRUE)) {
    stop("Package 'gemma2' is not installed and --data_dir was not given.\n",
         "  Install it (remotes::install_github('fboehm/gemma2')) or supply --data_dir mouseModelTest.")
  }
  data_dir <- system.file("extdata", package = "gemma2")
}
f_geno  <- file.path(data_dir, "mouse100.geno.txt")
f_pheno <- file.path(data_dir, "mouse100.pheno.txt")
f_kin   <- file.path(data_dir, "mouse100.cXX.txt")
for (f in c(f_geno, f_pheno, f_kin)) {
  if (!file.exists(f)) stop("Missing data file: ", f)
}

# Genotypes: SNPs x samples; first 3 columns are SNP id + two alleles
geno_raw <- read.csv(f_geno, header = FALSE, stringsAsFactors = FALSE)
snp_ids  <- geno_raw[[1]]
g        <- as.matrix(geno_raw[, -(1:3)])
storage.mode(g) <- "double"
rownames(g) <- snp_ids

# Phenotypes (tab-delimited, no header) and kinship (tab-delimited, trailing tab)
pheno_raw <- read.delim(f_pheno, header = FALSE)
kin_raw   <- read.delim(f_kin, header = FALSE)
K <- as.matrix(kin_raw[, 1:ncol(g)])

y <- as.numeric(pheno_raw[[opts$pheno_col]])

cat(sprintf("  Raw genotypes : %d SNPs x %d samples\n", nrow(g), ncol(g)))
cat(sprintf("  Phenotype col : %d  (n = %d, NAs = %d)\n",
            opts$pheno_col, length(y), sum(is.na(y))))
cat(sprintf("  Kinship       : %d x %d\n", nrow(K), ncol(K)))

check("genotype columns match phenotype length", ncol(g) == length(y))
check("kinship is square and matches samples",
      nrow(K) == ncol(K) && nrow(K) == length(y))

# Drop samples with missing phenotype
keep_s <- !is.na(y)
if (!all(keep_s)) {
  cat(sprintf("  Dropping %d samples with missing phenotype\n", sum(!keep_s)))
  y <- y[keep_s]; g <- g[, keep_s, drop = FALSE]; K <- K[keep_s, keep_s]
}
n <- length(y)

# ------------------------------------------------------------------------------
# 4. SNP QC: impute missing, MAF filter, drop monomorphic
# ------------------------------------------------------------------------------
section("2. SNP quality control")

row_means <- rowMeans(g, na.rm = TRUE)
na_idx <- which(is.na(g), arr.ind = TRUE)
if (nrow(na_idx) > 0) g[na_idx] <- row_means[na_idx[, 1]]

freq <- rowMeans(g) / 2
maf  <- pmin(freq, 1 - freq)
keep_snp <- maf >= opts$maf & apply(g, 1, sd) > 0
g <- g[keep_snp, , drop = FALSE]
cat(sprintf("  SNPs kept after MAF >= %.2f: %d of %d\n",
            opts$maf, nrow(g), length(keep_snp)))
check("at least one SNP survives QC", nrow(g) > 0)

X <- t(g)                       # samples x SNPs
colnames(X) <- rownames(g)

if (opts$center) {
  K <- center_kinship_local(K)
  cat("  Kinship matrix centred\n")
}
check("kinship is symmetric",
      isTRUE(all.equal(K, t(K), tolerance = 1e-8, check.attributes = FALSE)))

# Choose SNPs to scan / check
m_total  <- ncol(X)
scan_idx <- if (opts$all) seq_len(m_total) else
  sort(sample.int(m_total, min(opts$n_snps, m_total)))
check_idx <- sort(sample(scan_idx, min(opts$n_check, length(scan_idx))))

# ------------------------------------------------------------------------------
# 5. Simulated per-sample phenotype variances
#    (mouse100 has no replicate-level variances, so we simulate heteroscedastic
#     noise levels purely to exercise the GEMMAvar weighting code path.)
# ------------------------------------------------------------------------------
s2 <- var(y) * exp(rnorm(n, mean = 0, sd = 0.5))
cat(sprintf("\n  Simulated phenotype variances: range %.3g - %.3g\n",
            min(s2), max(s2)))

# ------------------------------------------------------------------------------
# 6. Test A: single-SNP smoke test
# ------------------------------------------------------------------------------
section("3. Single-SNP smoke test")

x1 <- X[, check_idx[1], drop = FALSE]
p_def <- run_default_gemma(y, x1, K)
p_mod <- run_modified_gemma(y, x1, K, phenotype_variance = s2,
                            lambda_shrink = opts$shrink)
cat(sprintf("  SNP %s: p(default) = %.4g, p(modified) = %.4g\n",
            colnames(X)[check_idx[1]], p_def, p_mod))
check("run_default_gemma returns a valid p-value",
      is.finite(p_def) && p_def >= 0 && p_def <= 1)
check("run_modified_gemma returns a valid p-value",
      is.finite(p_mod) && p_mod >= 0 && p_mod <= 1)

# ------------------------------------------------------------------------------
# 7. Test B: equivalence checks
#    Whitening by a CONSTANT variance only rescales Y, X, W and K, so the Wald
#    p-value should match default GEMMA (up to optimiser tolerance).
#       (i)  phenotype_variance = NULL  -> constant sample variance
#       (ii) lambda_shrink = 1          -> all variances shrunk to their
#                                          geometric mean (constant)
# ------------------------------------------------------------------------------
section("4. Equivalence with default GEMMA (constant weights)")

tol_nlp <- 0.10   # tolerance on -log10(p)
p_def_chk <- scan_snps(check_idx, function(j)
  run_default_gemma(y, X[, j, drop = FALSE], K))
p_null <- scan_snps(check_idx, function(j)
  run_modified_gemma(y, X[, j, drop = FALSE], K, phenotype_variance = NULL))
p_shr1 <- scan_snps(check_idx, function(j)
  run_modified_gemma(y, X[, j, drop = FALSE], K, phenotype_variance = s2,
                     lambda_shrink = 1))

d_null <- max(abs(neglog10(p_def_chk) - neglog10(p_null)), na.rm = TRUE)
d_shr1 <- max(abs(neglog10(p_def_chk) - neglog10(p_shr1)), na.rm = TRUE)
check("variance = NULL reproduces default GEMMA", d_null < tol_nlp,
      sprintf("max |delta -log10 p| = %.3g over %d SNPs", d_null, length(check_idx)))
check("lambda_shrink = 1 reproduces default GEMMA", d_shr1 < tol_nlp,
      sprintf("max |delta -log10 p| = %.3g over %d SNPs", d_shr1, length(check_idx)))

# ------------------------------------------------------------------------------
# 8. Test C: association scan, default vs. GEMMAvar
# ------------------------------------------------------------------------------
section(sprintf("5. Association scan over %d SNPs (lambda_shrink = %.2f)",
                length(scan_idx), opts$shrink))

t0 <- Sys.time()
p_default <- scan_snps(scan_idx, function(j)
  run_default_gemma(y, X[, j, drop = FALSE], K))
t_def <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

t0 <- Sys.time()
p_gemmavar <- scan_snps(scan_idx, function(j)
  run_modified_gemma(y, X[, j, drop = FALSE], K, phenotype_variance = s2,
                     lambda_shrink = opts$shrink))
t_mod <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

res <- data.frame(
  SNP        = colnames(X)[scan_idx],
  p_default  = p_default,
  p_gemmavar = p_gemmavar,
  stringsAsFactors = FALSE
)
out_csv <- file.path(opts$out, "mouse100_scan_results.csv")
write.csv(res, out_csv, row.names = FALSE)

na_def <- mean(is.na(p_default))
na_mod <- mean(is.na(p_gemmavar))
ok_both <- is.finite(p_default) & is.finite(p_gemmavar)
rho <- if (sum(ok_both) > 2)
  cor(neglog10(p_default[ok_both]), neglog10(p_gemmavar[ok_both]),
      method = "spearman") else NA_real_

cat(sprintf("  Runtime       : default %.1fs, GEMMAvar %.1fs\n", t_def, t_mod))
cat(sprintf("  Failed SNPs   : default %.1f%%, GEMMAvar %.1f%%\n",
            100 * na_def, 100 * na_mod))
cat(sprintf("  Genomic infl. : default %.3f, GEMMAvar %.3f\n",
            lambda_gc(p_default), lambda_gc(p_gemmavar)))
cat(sprintf("  Spearman rho of -log10(p), default vs GEMMAvar: %.3f\n", rho))

check("default scan: < 5% SNPs failed", na_def < 0.05)
check("GEMMAvar scan: < 5% SNPs failed", na_mod < 0.05)
check("all p-values in [0, 1]",
      all(p_default[is.finite(p_default)] >= 0 & p_default[is.finite(p_default)] <= 1) &&
      all(p_gemmavar[is.finite(p_gemmavar)] >= 0 & p_gemmavar[is.finite(p_gemmavar)] <= 1))
check("default and GEMMAvar results are positively correlated",
      is.finite(rho) && rho > 0.5, sprintf("rho = %.3f", rho))

cat("\n  Top 5 SNPs (GEMMAvar):\n")
top <- head(res[order(res$p_gemmavar), ], 5)
print(top, row.names = FALSE, digits = 4)

# ------------------------------------------------------------------------------
# 9. QQ plot
# ------------------------------------------------------------------------------
qq_png <- file.path(opts$out, "mouse100_qq.png")
png(qq_png, width = 900, height = 900, res = 150)
qq_pts <- function(p) {
  p <- sort(p[is.finite(p) & p > 0])
  list(exp = -log10(ppoints(length(p))), obs = -log10(p))
}
q1 <- qq_pts(p_default); q2 <- qq_pts(p_gemmavar)
lim <- max(q1$exp, q1$obs, q2$exp, q2$obs)
plot(q1$exp, q1$obs, pch = 16, cex = 0.6, col = "grey40",
     xlim = c(0, lim), ylim = c(0, lim),
     xlab = expression(Expected ~ -log[10](p)),
     ylab = expression(Observed ~ -log[10](p)),
     main = "mouse100: QQ plot")
points(q2$exp, q2$obs, pch = 16, cex = 0.6, col = "firebrick")
abline(0, 1, lty = 2)
legend("topleft", c("Default GEMMA", "GEMMAvar"),
       col = c("grey40", "firebrick"), pch = 16, bty = "n")
invisible(dev.off())

# ------------------------------------------------------------------------------
# 10. Summary
# ------------------------------------------------------------------------------
section("Summary")
cat(sprintf("  Passed: %d   Failed: %d\n", n_pass, n_fail))
cat(sprintf("  Results : %s\n  QQ plot : %s\n", out_csv, qq_png))
if (n_fail > 0) {
  cat("\n  SOME TESTS FAILED\n")
  quit(status = 1)
}
cat("\n  ALL TESTS PASSED\n")
