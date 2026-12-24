# CAMDE protocol

This file states the rules CAMDE applies: the terms, the inputs of case one, the processing pipelines, the baseline methods, the scoring and the agreement measures. Rules are fixed before results are scored. A rule changes only by a logged decision. A change made after results had been seen is labelled **post hoc**, and the results under the former rule are kept.

For each rule the source is given, and so is the part that is CAMDE's own choice rather than established practice.

## 1. Terms

- **Project, case, round.** Project: CAMDE (tasks, metrics, tolerances, scoring code). Case: one named test ground (case one is CAMDE-Itakpe). Round: one cycle of submissions and scores.
- **Depth below sensor** and **depth below ground** are different quantities, and every depth states which one it is. The sensor is 80 m above ground, so depth below sensor = depth below ground + 80 m.
- **True top**: depth below ground to the top of the source outline, as defined for each model in [itakpe.md](itakpe.md).
- **Control pipeline**: the exact field with exact derivatives. For M4: the exact field on the grid, with grid derivatives.
- **Realistic pipeline**: survey lines, block median to 125 m cells, minimum-curvature gridding, finite-difference horizontal derivatives and FFT vertical derivative. No measurement noise has been added yet, so every current result is **noise-free**; noise is added before the paper (decided 22 Dec 2026).

## 2. Case one inputs

- **Geomagnetic field**: IGRF-14 (Beggan et al. 2026) at the Itakpe deposit (7.618° N, 6.318° E), epoch 2025.0, 0 km above the WGS84 ellipsoid: total field 33,277.2 nT, inclination −10.436° (positive down), declination −0.521° (positive east of true north). Computed with ppigrf 2.2.0 by `reference_field()` in `src/camde/core.py`; recorded by `src/camde/itakpe/metadata.py` in `cases/itakpe/camde_itakpe_metadata.json`.
- **Survey**: flight lines at 135°, 500 m apart; tie lines at 45°, 5,000 m apart; 80 m above ground; one sample every 7 m along line (Nigerian Geological Survey Agency specification). The sources, and a discrepancy between them over the tie-line spacing, are recorded in the metadata file.

## 3. Processing

| Setting | Value | Source |
| --- | --- | --- |
| Grid cell | 125 m, one quarter of the line spacing | Established practice: one quarter to one fifth of the line spacing (Foss 2025, p. 46), one third to one fifth (Tawey et al. 2020, p. 15) |
| Gridding | Minimum curvature (Briggs 1974), solved directly as one sparse system; curvature weight 1e-2; cubic-convolution data operator (Keys 1981) | Method established; weight chosen by 5-fold spatial cross-validation with the one-standard-error rule (post hoc, see section 7) |
| Grid extent | 10 km each way from the centre for M1, 14 km for the other models | CAMDE's own |
| Horizontal derivatives | Finite differences on the grid | As implemented in Harmonica 0.7.0 |
| Vertical derivative | FFT, on a padded grid | As implemented in Harmonica 0.7.0 |

## 4. Baseline methods (frozen)

### Euler deconvolution

Code: `windowed_euler` in `src/camde/baselines.py`.

- Windows of 20 cells (2.5 km), moved by half a window (50% overlap). A window is used when its centre lies inside the scoring area (section 5). The overlap is CAMDE's own; its effect is measured by the sensitivity study (`scripts/analyses/sensitivity_window_cell.py`).
- CAMDE's own least-squares solver for every structural index (Reid et al. 1990). A window whose system has rank below 4 gives no solution.
- A solution is accepted if the standard deviation of its depth divided by its depth below ground is below 0.15 (strictly), and it lies below the sensor, below ground and inside its window.
- No gradient cutoff (removed post hoc, see section 7).

### Source parameter imaging (SPI)

Code: `spi_solutions` in `src/camde/baselines.py`.

- Depth from the peak of the local wavenumber, k_max = (N + 1)/h (Thurston and Smith 1997 for the contact and the thin sheet; in this general form Salem and Smith 2005 and Salem et al. 2014, eq. 2), for the contact (h = 1/k), thin sheet (2/k) and horizontal cylinder (3/k) (Smith et al. 1998). On grids the local wavenumber is the total horizontal derivative of the tilt (Verduzco et al. 2004), computed here by the chain rule from second derivatives.
- Solution rule after the USGS LOCDEP procedure (Phillips 1997, described by Casto 2001): the crest is the maximum of its 5 × 5 window; the narrowest cross-section through the crest is taken as perpendicular to the strike (Roest et al. 1992, p. 120); the depth d (below sensor) is a least-squares fit of k = n d / ((h − h0)² + d²) to the 5 nodes across strike.
- A solution is accepted if the standard error of d is at most 15% of d (below sensor), d is above 0, and the fitted crest offset |h0| is at most two node steps (250 m along a grid axis, 354 m diagonally, at 125 m cells).
- The 15% threshold is the one Casto (2001, p. 71) used with LOCDEP. The 5-node fit, the offset h0 with its test, and the curves for n = 2 and 3 are CAMDE's own: Casto (2001) gives the contact curve k = d / (h² + d²), and the Phillips (1997) report only a short description of the program.
- Region: the scoring area, with no gradient cutoff.

## 5. Scoring (rule v2, post hoc)

The rule is one module, `src/camde/scoring.py`, which every scoring script calls. Scoring rule v2 was written after the first M2 run, so it is labelled post hoc. It is used for the models with discrete sources; M4, a continuous basement, is scored as described in [itakpe.md](itakpe.md).

- A source's **zone** is every point within the source's true top (measured horizontally from its outline) that lies inside the source's Voronoi cell (the points nearer its centre than any other centre). This nearest-centre rule holds for every model (decided 22 Dec 2026). The bodies are defined in `src/camde/itakpe/sources.py`: the outline is the top face of each prism, turned by the strike for M5, and for M3 it is the fault trace, a line through the centre of the map.
- **Euler estimate** for a source: the median depth of the accepted solutions in its zone.
- **SPI estimate** for a source: the fitted depth of the strongest accepted crest (largest local wavenumber at the crest) in its zone.
- **Any other method** (`camde score`): the median depth of its solutions in the zone or, if it ranks its solutions by strength, the depth of the strongest. These are the Euler and SPI rules above, so every method is marked as the baselines are. Every solution counts as submitted, including one above the ground.
- **Scoring area**: solutions within 7.5 km of the centre, east and north, for M1, and within 11 km for the other models. Solutions outside it, by their own position, are left out; `camde score` reports their number.
- A source with nothing in its zone is **missed** and has no depth. Solutions outside every zone are **spurious**; their count and median depth are reported.
- Depths in the outputs are below ground unless the key says `below_sensor`. The exceptions are the exact two-dimensional checks (`euler_si0_validation.json`, `spi_validation.json` and part A of `spi_rule_validation.json`): their sensor is at zero height, so their depths are below the sensor.

## 6. Agreement measures (decided 17 Dec 2026; not yet implemented)

These rules were set before any agreement result was computed.

- **Scale.** Every agreement measure uses the natural logarithm of depth below sensor. Reason: the field of an ideal source has no length scale of its own (Euler's homogeneity relation: Thompson 1982; Reid et al. 1990). CAMDE concludes from this that depth errors that come from the shape of an anomaly grow in proportion to the distance from the sensor; that step is our reasoning, and it holds only as far as the source is close to ideal (FitzGerald et al. 2004, p. 463). The proportionality breaks down at the survey's own lengths (125 m cells, 500 m line spacing, 2.5 km windows), which is why those are reported alongside; once noise is added, its fixed level in nT is a further limit of this kind.
- **Limits of agreement** between two methods: the mean difference of log depths ± 1.96 standard deviations (Bland and Altman 2007), back-transformed to a ratio interval and to metres (Euser et al. 2008).
  - One depth per method per evaluation point.
  - A pair is formed only where both methods return a depth; each method's miss rate is reported with the limits.
  - Limits for a task are pooled over all models of the suite that contain sources of that task.
  - Percentile limits (Gerke 2020, sample-quantile estimator) are reported as a pre-set sensitivity check where a pool has at least 40 pairs, never in place of the main limits.
- **Accuracy tolerance.** A depth meets the tolerance when it is within 15% of the true depth, both measured below ground. The tolerance is one constant, `TOLERANCE` in `src/camde/scoring.py`, so the sensitivity of any conclusion to it can be tested.
- **Agreement margin.** Two depths agree when they are within a factor of 1.15 of each other. Like every agreement measure it uses depths below the sensor, so it matches the accuracy tolerance in size (15%) but not in datum: at a true top of 1,000 m below ground, 15% is 150 m from the ground and 162 m from the sensor. The margin is fixed in advance, is not derived from the data, and will be one constant in the scoring code as well.
- **Agreement-accuracy divergence (AAD).** Among the points where two methods agree, the share where both are outside the accuracy tolerance, reported with the number of agreeing points. (An earlier definition, agreement within the pair's own 95% limits, passed about 95% of points by construction and was withdrawn before use.)
- **Error correlation.** Because the truth is known, the log difference of two methods splits into their two errors: d = e_A − e_B. Its variance is σ_A² + σ_B² − 2 cov(e_A, e_B) and its mean is b_A − b_B. Methods that share an input, such as the same gridded derivatives, can agree while both are wrong when their errors are positively correlated. CAMDE reports the error correlation of each pair of methods and the rate at which agreement occurs while both are wrong. Outside exploration geophysics, triple collocation estimates errors without truth by assuming they are uncorrelated (Stoffelen 1998), and extended collocation estimates some error cross-correlations (Gruber et al. 2016). CAMDE measures them directly against truth. The error correlation is exploratory until the suite holds more sources: with 17, the 95% interval around a correlation of zero runs from about −0.48 to +0.48 (decided 22 Dec 2026).

## 7. Changelog

CAMDE was developed in a private repository until version 0.1.0. The dates and the order of events below come from its history, which is not public, so a reader has to take them on trust. "Pre-registered" means fixed in writing in that repository before the run; nothing was filed with a public registry. From version 0.1.0 on, every change is public.

| Date | Change | Status |
| --- | --- | --- |
| 15 Dec 2026 | Gridding changed from cubic gridding to minimum curvature (section 3). The curvature weight 1e-2 was chosen blind by 5-fold spatial cross-validation and the one-standard-error rule (adopted after truth errors had been seen; recorded as such). An earlier finding that Euler and SPI agreed on M1 came from cubic gridding and is withdrawn. Cubic-gridding results: `cases/itakpe/archive/cubic_gridding/`. | Post hoc |
| Before M3 was scored | SPI solution rule (section 4) frozen for M3 onward. | Set before scoring M3 to M5 |
| 16 Dec 2026 | Scoring rule v2 (section 5), written after the first M2 run, and the SPI solution rule applied to M1 and M2 by rescoring. Stored first-pass results kept: `cases/itakpe/archive/earlier_scoring_rules/`. | Post hoc |
| 16 Dec 2026 | Sensitivity study of the gradient cutoff, the window step (20, 5 and 1 cells) and the grid cell (167 m and 100 m), script committed (in the private repository) before any configuration was run. | Set before the first run |
| 17 Dec 2026 | Gradient cutoff removed from Euler and SPI (windows and SPI nodes below 2% of the map maximum gradient had been skipped). It changed no per-source estimate under the rules in force in M1, M2, M3 or M5; in M4 the maximum it was measured against was an FFT artefact at the grid corner. Results under the former cutoff: `cases/itakpe/archive/frozen_cutoff_2pct/`. | Post hoc |
| 17 Dec 2026 | Geomagnetic reference epoch read from the case metadata; survey specification recorded with its sources. | No result changed |
| 17 Dec 2026 | Agreement measures decided (section 6). | Set before any agreement result |
| 17 Dec 2026 | Sensitivity study rerun with its base set to the rules in force after the cutoff removal (the pre-registration sets the base to the frozen rules). The 16 Dec run, the record behind the cutoff decision, is kept in `cases/itakpe/archive/frozen_cutoff_2pct/`. Outputs left stale by the cutoff removal regenerated, and their earlier versions archived. | Follows from the post hoc cutoff removal |
| 22 Dec 2026 | Repository reorganised into the present layout, and the internal notes removed from the text stored in results. Names, paths, text and file fingerprints change; no numerical result does. | No result changed |
| 23 Dec 2026 | Limits set for comparing results between computers (`scripts/compare_results.py`): distances 1 mm, percentages 0.0001 percentage points, everything else one part in a million, counts equal. Perfectly symmetrical cases on exact data (control pipeline of M1 and M3, exact two-dimensional checks) have ties that rounding decides: there a count may differ and a depth may appear or vanish, but two depths must agree. One pre-registered sensitivity flag rests on such a tie: criterion b for the one-cell window step, tripped by a single M3 solution (1,139 m below ground, control pipeline) that vanishes on an imitated older processor. | Set before the first run on a second computer |
| 23 Dec 2026 | First run on a second computer (Windows, at GitHub). Every depth in the scores and every result of the realistic pipeline agrees within the limits. The symmetrical cases differ in 187 values, as declared above: in the scores, only the number of accepted SPI solutions (M3, control pipeline; for example 39 against 33 on the NW-SE strike, same depths); in the sensitivity study with the one-cell window step (M3, N-S strike, control pipeline), the solution at 1,139 m below ground vanishes and two appear, at 1,704 m and 3,719 m below ground (true top 1,000 m). Criterion b there is therefore decided by rounding and supports no conclusion. (The Windows output itself is not stored in the repository.) The only other differences are four error figures of the old cubic gridding on M2, replaced on 15 Dec; its triangles depend on rounding, so it is now listed and not counted. | Post hoc (the exception for the old gridding) |
| 23 Dec 2026 | The scoring rule moved into one module, `src/camde/scoring.py`; until now seven scripts held a copy. The M5 scorer changes from the nearest outline to the nearest centre. `score_m1_euler.py` reported a median of every accepted solution; it now reports the benchmark's estimate (M1, structural index 1, 2.5 km window, realistic pipeline: 814 m below ground; the earlier figure, 1,206 m, is kept as a record). No other score changes. | Correction |
| 23 Dec 2026 | The `camde` command added: `camde survey` writes the surveys as CSV files and `camde score` marks the depths of any method by the rule above. Given only those files, both baseline methods get their stored scores (`scripts/validation/validate_score_command.py`: 107 depths and 84 M4 errors). Limits set before the first run, which failed on 3 of the M4 errors because positions were written to 1 mm; the files now carry every digit that CAMDE's own scripts use. The depth that the 15% tolerance is measured from, below ground, is now stated. | No result changed |
| 23 Dec 2026 | Corrections before release, after two separate checks: one recalculated every published number with its own code, the other compared every reference with its source. A clean rerun confirmed every stored result, and the independent scorer confirmed the scores of the realistic pipeline (107 depths and 161 M4 values). SPI solutions whose fitted position lies outside the scoring area are now left out, as section 5 says (only the grid node had been tested): no body's depth changes. One count does (M3 NE-SW, realistic pipeline, horizontal cylinder: 45 to 44), and on M4's control pipeline one SPI crest is dropped at 0 degrees and one at 6 degrees, which moves the median errors of the three SPI models by 0.2 to 3.0 percentage points. The realistic results of M4 are unchanged. The sensitivity study gave the change in metres of the record with the largest change in percent as the largest change in metres; it now gives the largest. Its flag criterion (b) for the one-cell window step on M3 (control pipeline) is marked as decided by rounding. `m2_scores.json` holds `null` where it held `NaN`. The strike rule was described the wrong way round (the code was right). The sources of the grid cell, the survey values and the basin depths are named, and two references corrected. The datum of every percentage, ratio and margin is stated. | Correction; no body's depth changed |
| 23 Dec 2026 | One set of results. M1 and M2 were scored by four scripts that carried earlier rules beside the rules in force, and two charts (`m1_spi.png` and `m2_scores.png`) showed depths that are not the scores. Each model now has one script and one result file (`score_m1.py` and `m1_scores.json`, `score_m2.py` and `m2_scores.json`), under the rules in force only; the results under the earlier rules are in `cases/itakpe/archive/earlier_scoring_rules/`. Every body's depth is the same as before. The counts of spurious Euler solutions on M1 and M2 now leave out solutions that lie outside the scoring area, as section 5 says and as M3 to M5 already did: 2 of the 24 M1 settings and 4 of the 30 M2 settings change, by one or two solutions each. | Correction; no body's depth changed |

## References

Every source is listed, with what it is used for, in [references.md](references.md).
