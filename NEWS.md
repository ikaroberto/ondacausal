# ondacausal 0.3.1

* `ocsar()` now returns `theta_dev`, the centred bootstrap replications of theta (a p x B
  matrix): replication `b` is `theta + theta_dev[, b]`. Point estimates, standard errors and
  every other output are unchanged.
* New `ocsar_map_draws()`: rebuilds the unit-by-period map of causal effects for each bootstrap
  replication (the same replications behind `se_map`). It gives a bootstrap distribution to any
  summary of the map, such as the stability of local (LISA) clusters of the causal effect or
  percentile intervals for spillovers by distance. With `fun`, each replication is summarised
  on the fly instead of storing the full array.
# ondacausal 0.3.0

* `ocsar()` gains `surface` (with `coords`): a polynomial surface (degree 1 to 3) in the
  standardised coordinates, interacted with period dummies, against smooth non-causal regional
  shocks. `surface = 0` (default) reproduces 0.2.x exactly.
* `ocsar()` gains `regions`: region-by-period dummies, the alternative to `surface` when regional
  shocks are abrupt at administrative borders.
* New exported builders `ocsar_surface_controls()` and `ocsar_region_controls()` (the same
  matrices, for use in `controls`).
* New `ocsar_choose_w()`: ranks candidate spatial weight matrices by likelihood (fits with
  `B = 0`) under the final specification.
* **Default change:** `k = NULL` now uses every available pre-treatment period as a placebo lead
  (down to `k = -10`) and up to six post-treatment periods. The 0.2.x default was `k = -4:6`;
  pass it explicitly to reproduce old results.
* Motivation (Monte Carlo on the geometry of 5,561 Brazilian municipalities): a smooth regional
  shock where the treated concentrate inflates the ATT by about 33% and is detected by the lead
  test in only 3% of replications; the cubic surface reduces the bias to about 7% and costs
  nothing (bias about 1%) when there is no regional shock.

# ondacausal 0.2.1

* Previous release.
