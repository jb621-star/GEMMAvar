# GEMMAvar

GEMMAvar is an R implementation of a GEMMA-style univariate linear mixed model (REML, Wald test) that **weights each sample by its phenotype variance**. Per-sample variances are (optionally) shrunk toward their geometric mean, the phenotype, genotype, covariates and kinship matrix are whitened by the resulting weights, and the standard LMM is then fit on the whitened data.

The repository contains:

| File | Purpose |
|---|---|
| `gemmavar.R` | Core functions: REML likelihood, lambda optimisation, `pygemma()`, `run_default_gemma()`, `run_modified_gemma()` |
| `mouseModelTest/mouseTest_gemmavar.R` | End-to-end test script using the `mouse100` example data |
| `README.md` | This file |

> `run_default_gemma()` is standard GEMMA-style LMM association. `run_modified_gemma()` is **GEMMAvar**.

---

## 1. Requirements

- R >= 4.1
- Base packages only for the core: `stats`, `parallel`
- Optional: [`pbapply`](https://cran.r-project.org/package=pbapply) for progress bars in `pygemma(verbose > 0)`
- For the test script's example data: [`gemma2`](https://github.com/fboehm/gemma2) (provides `mouse100.*` files in `extdata/`), **or** a local copy of those files

```r
install.packages(c("remotes", "pbapply"))
remotes::install_github("fboehm/gemma2")
```

## 2. Installation

```bash
git clone https://github.com/<your-username>/GEMMAvar.git
cd GEMMAvar
```

No package build is required; load the functions with `source()`:

```r
source("gemmavar.R")
```

---

## 3. Quick start

```r
source("gemmavar.R")

# y   : numeric vector of phenotypes, length n
# x   : n x 1 matrix, genotype of ONE SNP
# K   : n x n kinship matrix
# s2  : numeric vector of per-sample phenotype variances, length n

# Standard LMM (default GEMMA-style)
p_default <- run_default_gemma(phenotype = y, snp_genotype = x, kinship = K)

# GEMMAvar (variance-weighted)
p_gemmavar <- run_modified_gemma(
  phenotype          = y,
  snp_genotype       = x,
  kinship            = K,
  phenotype_variance = s2,
  lambda_shrink      = 0.2
)
```

Both return a single Wald-test p-value.

### Scanning many SNPs

```r
res <- pygemma(Y = y, X = X, W = matrix(1, length(y), 1), K = K,
               snps = colnames(X), nproc = 4)
head(res)   # beta, se_beta, tau, lambda, F_wald, p_wald, SNP
```

`pygemma()` performs one eigendecomposition of `K` and then tests every column of `X`. This is much faster than calling `run_default_gemma()` per SNP. To use the GEMMAvar weighting with `pygemma()`, whiten the inputs the same way `run_modified_gemma()` does (see Section 6).

---

## 4. Function reference

### `run_default_gemma(phenotype, snp_genotype, kinship, covariates = NULL)`

| Argument | Description |
|---|---|
| `phenotype` | Numeric vector, length *n* |
| `snp_genotype` | *n* x 1 matrix (a single SNP) |
| `kinship` | *n* x *n* kinship matrix |
| `covariates` | *n* x *c* matrix; intercept-only if `NULL` |

Returns the Wald p-value (`NA` on failure).

### `run_modified_gemma(phenotype, snp_genotype, kinship, phenotype_variance, lambda_shrink = 0, covariates = NULL)` (GEMMAvar)

| Argument | Description |
|---|---|
| `phenotype`, `snp_genotype`, `kinship`, `covariates` | As above. `phenotype` must be passed so it can be left-multiplied by the weight matrix (a plain numeric vector works) |
| `phenotype_variance` | Numeric vector of per-sample variances, length *n*. If `NULL`, the sample variance of `phenotype` is used for every sample (all weights equal) |
| `lambda_shrink` | Shrinkage in `[0, 1]`. Variances are shrunk on the log scale toward their mean: `log s2_shr = (1 - lambda) * log s2 + lambda * mean(log s2)`. `0` = no shrinkage; `1` = all samples get equal weight |

Weights are `w = 1 / sqrt(s2_shr)`; `K`, `Y`, `X` and `W` are each multiplied by `diag(w)` (on both sides for `K`) before fitting.

> Note: the roxygen text in the source mentions a default of `0.2`, but the function signature default is `0`. Pass `lambda_shrink` explicitly.

### `pygemma(Y, X, W, K, Z = NULL, snps = NULL, verbose = 0, disable_checks = TRUE, grid = FALSE, eigen = TRUE, nproc = 1)`

Core multi-SNP routine. `Y` is *n* x 1, `X` is *n* x *m*, `W` is *n* x *c* (include an intercept column), `K` is *n* x *n*. Returns a data frame with `beta`, `se_beta`, `tau`, `lambda`, `F_wald`, `p_wald` (and `SNP` if `snps` is supplied).

---

## 5. Running the test script

`test_gemmavar.R` loads the `mouse100` example data, applies a MAF filter, simulates per-sample variances, and runs four groups of checks:

1. **Data checks** - dimensions of genotypes, phenotype and kinship agree.
2. **Smoke test** - one SNP through both `run_default_gemma()` and `run_modified_gemma()` returns valid p-values.
3. **Equivalence tests** - with constant weights (`phenotype_variance = NULL`, or `lambda_shrink = 1`), GEMMAvar must reproduce default GEMMA p-values (tolerance 0.1 on `-log10 p`).
4. **Association scan** - default vs GEMMAvar over a random SNP subset (or all SNPs): failure rate, genomic inflation factor, rank correlation, top hits, and a QQ plot.

Because `mouse100` has no replicate-level variances, the test **simulates** heteroscedastic per-sample variances (`var(y) * exp(N(0, 0.5^2))`). The results are for exercising the code, not for biological interpretation.

### Run it

```bash
# default: 200 random SNPs, phenotype column 1, uses gemma2's bundled data
Rscript test_gemmavar.R

# scan all SNPs on 4 cores (Linux/macOS)
Rscript test_gemmavar.R --all --cores 4

# use local data files instead of the gemma2 package
Rscript test_gemmavar.R --data_dir path/to/extdata

# different phenotype, stronger shrinkage, custom output folder
Rscript test_gemmavar.R --pheno_col 6 --shrink 0.5 --out results_pheno6
```

### Options

| Option | Default | Description |
|---|---|---|
| `--core <file>` | `gemmavar.R` next to the script | Core functions file |
| `--data_dir <dir>` | `gemma2` `extdata` | Folder containing `mouse100.geno.txt`, `mouse100.pheno.txt`, `mouse100.cXX.txt` |
| `--pheno_col <int>` | `1` | Phenotype column to analyse |
| `--n_snps <int>` | `200` | Random SNPs to scan |
| `--all` | off | Scan all SNPs that pass QC |
| `--n_check <int>` | `20` | SNPs used in the equivalence tests |
| `--shrink <num>` | `0.2` | `lambda_shrink` used in the scan |
| `--maf <num>` | `0.05` | MAF cutoff |
| `--cores <int>` | `1` | Cores for the scan (`mclapply`; Unix only) |
| `--seed <int>` | `42` | RNG seed |
| `--out <dir>` | `gemmavar_test_output` | Output directory |
| `--no_center` | off | Skip centring the kinship matrix |

### Outputs

- Console report of PASS/FAIL checks and a summary
- `<out>/mouse100_scan_results.csv` - per-SNP p-values (`SNP`, `p_default`, `p_gemmavar`)
- `<out>/mouse100_qq.png` - QQ plot comparing both methods

The script exits with status `1` if any check fails, so it can be used in CI.

### Running interactively

```r
source("gemmavar.R")
# ... then follow the steps in test_gemmavar.R
```

### Expected data layout

| File | Format |
|---|---|
| `mouse100.geno.txt` | CSV, no header. Columns 1-3: SNP id and two alleles; columns 4+: genotype dosages (SNPs x samples) |
| `mouse100.pheno.txt` | Tab-delimited, no header, one row per sample |
| `mouse100.cXX.txt` | Tab-delimited, no header, *n* x *n* kinship (a trailing empty column is dropped) |

---

## 6. Using your own data

1. **Align samples.** Rows of `y`, rows of `X` (samples x SNPs), and both dimensions of `K` must be in the same sample order.
2. **Impute / filter SNPs.** The test script shows mean imputation and MAF filtering; monomorphic SNPs will fail (returned as `NA`).
3. **Provide per-sample variances** (`phenotype_variance`), for example the squared standard error of each sample's phenotype estimate. Values must be strictly positive.
4. **Pick `lambda_shrink`.** Use `0` to trust the variances fully, values near `1` to approach standard GEMMA.
5. **Covariates.** Pass an *n* x *c* matrix via `covariates`. An intercept is added automatically for the unweighted model; in `run_modified_gemma()` the whitened covariates are used as given, so include an explicit intercept column if you supply covariates.

To use GEMMAvar weighting across many SNPs at once:

```r
source("gemmavar.R")

w   <- 1 / sqrt(exp((1 - shrink) * log(s2) + shrink * mean(log(s2))))
Ww  <- diag(w)

res <- pygemma(Y = Ww %*% y,
               X = Ww %*% X,
               W = Ww %*% matrix(1, length(y), 1),
               K = Ww %*% K %*% Ww,
               snps = colnames(X))
```

---

## 7. Known limitations

These affect the current code and are worth knowing before relying on it:

- **`grid = TRUE` does not currently work.** `likelihood_derivative1_lambda()` builds `P_diag` from non-conformable matrices, so the grid path errors (swallowed by `tryCatch`, giving `NA`). The derivative expression itself should also be re-derived. Use the default `grid = FALSE`.
- **Lambda optimisation** uses `optimize()` over `[1e-5, 1e5]` on a linear scale with `tol = 1e-4`; small p-value differences between mathematically equivalent models are expected (hence the tolerance in the equivalence tests). Optimising over `log(lambda)` would be more robust.
- **`eigen = FALSE`** is not supported correctly (the non-eigen branch assigns the matrix `K` to `eigenVals`).
- `likelihood_derivative2_lambda()` uses a finite-difference approximation.
- `run_modified_gemma()` evaluates `pygemma()` per SNP and re-computes the eigendecomposition each call; use the batch approach above for genome-wide scans.

---

## 8. Citation

If you use GEMMAvar, please cite:

```
<Your citation / preprint here>
```

GEMMAvar builds on the ideas of GEMMA:
Zhou X, Stephens M. *Genome-wide efficient mixed-model analysis for association studies.* Nature Genetics 44, 821-824 (2012).

## 9. License

<Add your license here, e.g. MIT.>

## 10. Contact

Open an issue on GitHub, or contact <your name / email>.
