# ondacausal

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24753907.svg)](https://doi.org/10.5281/zenodo.24753907)

Causal Wave (OC-SAR) event studies under spatially filtered parallel trends (SFPT).

The OC-SAR is a dynamic space-time spatial Durbin panel whose impulse response is the event study:

y_t = ρ W y_t + τ y_{t−1} + η W y_{t−1} + Σ_{g,k} (δ_{g,k} D_{g,k,t} + γ_{g,k} W D_{g,k,t}) + leads + μ_i + α_t + ε_t

It returns the effect on treated units k periods after adoption (ATT_k), the spillovers on untreated neighbours (S1_k, S2_k), placebo leads with a joint test, and a unit-by-period map of causal effects with bootstrap standard errors.

## Install

```r
# from GitHub
# install.packages("remotes")
remotes::install_github("ikaroberto/ondacausal")

# or from a source file
install.packages("ondacausal_0.3.1.tar.gz", repos = NULL, type = "source")
```

## Citation

If you use the package, please cite:

Oliveira, I. R. M. de (2026). The Causal Wave Model: Event Studies under Spatially Filtered Parallel Trends. SSRN working paper, Abstract ID 7738059. <https://doi.org/10.2139/ssrn.7738059>

Software: Oliveira, I. R. M. de (2026). ondacausal: Causal Wave Event Studies with Spatial Spillovers. R package version 0.3.1. Zenodo. <https://doi.org/10.5281/zenodo.24753907>

In R: `citation("ondacausal")`.

## Example

```r
library(ondacausal)
sim <- ocsar_simulate(side = 15, TT = 14)                 # staggered DGP on a grid
fit <- ocsar(sim$data, id = "id", time = "time", y = "y", cohort = "cohort",
             weights = sim$weights, k = -3:6, B = 99)
fit                       # rho, tau, eta (bias-corrected), event study, averages, placebo test
plot(fit)                 # event study: ATT and ring-1 spillover
head(ocsar_map(fit, 12))  # causal effect map for period 12
```

## Default specification (v0.3)

```r
fit <- ocsar(dat, "id", "time", "y", "cohort", W, units = ids,   # k = NULL: every pre-treatment year is a lead
             surface = 3, coords = xy,                         # cubic regional surface x period
             cluster = cl, B = 199)
ocsar_choose_w(dat, "id", "time", "y", "cohort",                # choose W by likelihood under the final specification
               list(knn8 = W8, knn16 = W16), surface = 3, coords = xy)
```

| Problem | Tool |
|---|---|
| Old pre-trends absorbed by the fixed effects | `k = NULL` (default): all available leads, so the placebo test covers the whole pre-period |
| Non-causal regional shock where the treated concentrate (not detected by the leads) | `surface = 1..3` with `coords` (smooth polynomial surface × period) or `regions` (region × period dummies, for shocks abrupt at borders); builders `ocsar_surface_controls()`, `ocsar_region_controls()` |
| W preferred by the data | `ocsar_choose_w()`: likelihood/AIC ranking of candidate matrices (fits with `B = 0`) |

## What v0.2 adds

| Problem | Tool |
|---|---|
| Placebo test with the right size | `fit$placebo`: joint Wald of the leads with bootstrap covariance and Hotelling T² critical value; residuals rescaled by degrees of freedom (`df_correct = TRUE`) |
| Weak differential trends the placebo cannot detect | `ocsar(..., sensitivity = seq(-a, a, by = s))` and `ocsar_sensitivity(fit)`: effect for each trend λ, breakdown λ, pre-treatment estimate of λ and a robust interval |
| Linear trends by cohort | `ocsar(..., trend = TRUE)` |
| Dependence on W | `ocsar_weights_coords()` (knn, distance band, exponential decay), `ocsar_select_w()` and `ocsar_average()` (Akaike weights; the between-model dispersion enters the standard error) |
| Unknown W | `ocsar_mix_w()`: convex combination of candidate matrices estimated by profile likelihood (Debarsy and LeSage, 2018); adopt it only if the profile clearly rejects the a-priori W |
| Is the OC-SAR structure right? | `ocsar_compare_did()` (comparison with a distant-control DiD that does not depend on W) and `ocsar_rho_test()` (LR test of one ρ per region against a common ρ) |
| Noisy end of the event window | `ocsar(..., pool_after = k0)` (impulses equal from k0 on; the long run comes from the propagation) and `ocsar_lr_test()`; `balance_e` for a balanced window |

With real data, build `weights` with `ocsar_weights_coords()` from centroids, or from any symmetric adjacency passed to `ocsar_weights()`, in the same order as `units`. Pass a vector of spatial clusters (for example `kmeans` on centroids) in `cluster` for the wild cluster bootstrap.

## Status

Version 0.3.1 (November 2026; see NEWS.md). `surface = 0` and `k = -4:6` reproduce 0.2.x. Nuisance controls (for example group-by-year dummies) enter through `controls`. Since 0.2.1 the fitted object also returns the structural `residuals`, which are used in the cluster-bootstrap audit. Not yet included: own versus received decomposition and channel decomposition.