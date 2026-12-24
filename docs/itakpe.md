# Case one: CAMDE-Itakpe

How models M1 to M5 of case one are built, checked and scored, and their results. Every result is noise-free: no measurement noise has been added yet, and the results will change when it is (see the status section of the [README](../README.md#status)). The rules and their dated changes are in [protocol.md](protocol.md); the sources are in [references.md](references.md). Commands run from the repository root after installation (see the [README](../README.md)); `python scripts/run_all.py` runs every step below in dependency order.

| Model | What it tests | Status |
|---|---|---|
| M1 to M5 | Isolated prism, interference, faulted step, dipping basement, thin versus thick | Built; noise-free |
| M6 to M8 | Remanence, intra-sedimentary layer, composite | Not built |

## Geomagnetic field and survey

Geomagnetic field: IGRF-14 (Beggan et al. 2026) at epoch 2025.0 at the Itakpe mine, Kogi State (7.618 N, 6.318 E):
F = 33,277 nT, inclination -10.44 degrees, declination -0.52 degrees, evaluated at 0 km above the
WGS84 ellipsoid (`reference_field()` in `src/camde/core.py`; `cases/itakpe/camde_itakpe_metadata.json`, key
`geomagnetic_reference.field`). All five truth files store these values.

Survey: the aeromagnetic survey specification of the Nigerian Geological Survey Agency (NGSA). Flight lines at 135 degrees, 500 m apart; tie lines
at 45 degrees, 5,000 m apart; 80 m terrain clearance; one sample every 7 m. Each value and its
sources are in `cases/itakpe/camde_itakpe_metadata.json` (key `survey_specification`). The tie spacing is
disputed: the NGSA document gives 5,000 m and Jimoh et al. 2021 (p. 110) restate it, while Tawey et al. 2020 (p. 15)
state 2,000 m. CAMDE keeps 5,000 m and records the discrepancy. The NGSA document (read on 23 Dec 2026) states all
six values. It covers one survey, dated 07/12/06 to 31/05/07, and does not name the area, so it is not known to
describe the flights over Itakpe.

## True top, per model

Unless a line says otherwise, every depth in this file is **below ground**, and every percentage error and every ratio of depths is worked out from depths below ground. The exact two-dimensional tests of the SPI routine place the sensor at zero height, so their depths are below the sensor.

The true top is a depth below ground (the sensor is 80 m above ground). Each value is stored in the model's truth file in `cases/itakpe/data/`.

| Model | True top | Truth file key |
|---|---|---|
| M1 | Top of the prism, 1,200 m | `m1_truth.json`, `depth_to_top_below_ground_m` |
| M2 | Top of each prism: A 1,200 m, B 2,400 m | `m2_truth.json`, `configurations[i].A` and `.B`, `depth_to_top_below_ground_m` |
| M3 | Top of the step (the upthrown basement), 1,000 m | `m3_truth.json`, `basement_depth_upthrown_m` and `scoring_truth` |
| M4 | Local true top: the basement top (a staircase of 1 km columns) at the horizontal position of each solution, 3,000 m at the centre | `m4_truth.json`, `top_depth_at_centre_m`; `true_top()` in `src/camde/itakpe/m4.py` |
| M5 | Top of the band and of the block, both 1,000 m | `m5_truth.json`, `depth_to_top_m` |

## Code and outputs

- `src/camde/core.py`: field, survey geometry and forward modelling shared by every model
- `src/camde/itakpe/metadata.py`: writes `cases/itakpe/camde_itakpe_metadata.json`: geomagnetic reference, survey specification with sources and discrepancies, truth-file hashes
- `src/camde/itakpe/m1.py`: builds M1, writes `cases/itakpe/data/m1_survey.csv`, `cases/itakpe/data/m1_truth.json`, `cases/itakpe/data/m1_anomaly.png`
- `scripts/validation/verify_m1.py`: independent check of M1 in plain NumPy, writes `cases/itakpe/validation/m1_verification.png`
- `scripts/baselines/score_m1.py`: both baseline methods on M1, writes `cases/itakpe/baselines/m1_scores.json`, `m1_euler.png` and `m1_spi.png`
- `scripts/baselines/score_m2.py` to `score_m5.py`: the same for M2 to M5, one script, one result file and one chart per model
- `src/camde/baselines.py`: shared baseline routines (Euler deconvolution and SPI), used by every model and every validation test
- `src/camde/scoring.py`: the scoring rule: which body a depth belongs to, and the depth a method gives each body. Every scoring script calls it
- `src/camde/itakpe/sources.py`: the bodies of M1, M2, M3 and M5 (outline, centre, true top), as the scoring rule needs them
- `src/camde/itakpe/surveys.py`: the fifteen surveys a method is scored on, written as CSV files by `camde survey`
- `src/camde/submissions.py`: reads the depths of any method and scores them (`camde score`)
- `scripts/validation/validate_score_command.py`: checks that `camde score` gives both baseline methods their stored scores
- `scripts/validation/validate_euler.py`: validates the Euler routine on a dipole (SI 3) and a semi-infinite pipe (SI 2), writes `cases/itakpe/validation/euler_validation.png`

Outputs follow the code: the model generators write to `cases/itakpe/data/`, the scripts in `scripts/baselines/` to `cases/itakpe/baselines/`, the checks in `scripts/validation/` to `cases/itakpe/validation/` and the sensitivity study in `scripts/analyses/` to `cases/itakpe/analyses/`. Simulated survey data (`cases/itakpe/data/*_survey.csv` and `*_survey.npz`) are regenerated, not stored in the repository. Results kept for comparison (the former 2% gradient cutoff, cubic gridding, the earlier scoring rules) are in `cases/itakpe/archive/` and are never rewritten (two of them, the `m2_scores.json` of the cutoff and of the cubic gridding, hold `NaN`, which strict JSON readers refuse; Python reads them).

## Run it

Inside the repository, after installation:

```
python -m camde.itakpe.m1
python scripts/validation/verify_m1.py
python scripts/baselines/score_m1.py
python scripts/validation/validate_euler.py
```

`python -m camde.itakpe.m1` should print, among other lines:

```
Field: F=33277.2 nT  I=-10.44  D=-0.52
Value at the sample nearest the prism centre: -29.38 nT
```

`scripts/validation/verify_m1.py` should end with an order column rising towards 2:

```
  32x32x120     122,880     31.2 m   0.00010 nT    0.0003%    1.98
```

## Verification method

The prism is split into ever-finer cells, each treated as a point dipole using the textbook dipole
formula written independently in NumPy. The summed field is compared with Harmonica's closed-form
prism. A cell-centred sum is a midpoint rule, so if both implementations are right the error must fall
at second order: halving the cell size cuts it by about four. Measured orders: 1.67, 1.93, 1.98.

## First baseline result: standard Euler on M1

True depth to top 1,200 m; true centroid 3,100 m. Euler applied to the total-field anomaly
without reduction to the pole, structural index 1 to 3, window swept from 1.75 to 4.5 km.

| Structural index | Median depth across windows | Error vs true top | Stable? |
|---|---|---|---|
| SI 1, dyke or sill edge | 633 to 913 m | -47% to -24% | No (falls as the window grows) |
| SI 2, vertical pipe | 1,291 to 1,391 m | +8% to +16% | Yes |
| SI 3, sphere or compact body | 1,915 to 2,024 m | +60% to +69% | Yes |

The control (exact field and derivatives) and the realistic pipeline (gridded from flight
lines) agree to within about 10 m for SI 2 and 3, so those errors belong to Euler itself,
not to data processing. Ranges span both pipelines (minimum-curvature gridding). Scored under rule v2 (post hoc;
`cases/itakpe/baselines/m1_scores.json`): only solutions within one true depth of the body
count. Under the earlier rule, which took every solution, and the former 2% gradient cutoff, the SI 1 median at the 2.5 km window (1,216 m, control pipeline)
was pulled up by 8 to 10 solutions far from the body (`cases/itakpe/archive/frozen_cutoff_2pct/`); SI 2 and SI 3 are
unchanged. Harmonica 0.7.0 does not support SI 0; from M3 on, SI 0 runs in our own solver.

## Validation of the Euler routine

Euler's equation holds exactly for a point dipole (SI 3, depth to centre) and a semi-infinite
vertical pipe (SI 2, depth to top). The routine recovers both at every window size: 2,000.0 m for a
2,000 m dipole, 1,200.1 m for a 1,200 m pipe. The M1 bias is therefore a property of the finite prism.

## Second baseline: SPI on M1

Source Parameter Imaging (Thurston & Smith 1997): depth from the peak of the local wavenumber,
k_max = (N+1)/h (Salem & Smith 2005), for three source models: contact (h = 1/k), thin sheet (2/k)
and horizontal cylinder (3/k) (Smith et al. 1998). On grids the local wavenumber is the total
horizontal derivative of the tilt (Verduzco et al. 2004), computed by the chain rule from second
derivatives, because differencing the tilt itself gives false drops where it folds. M1 and M2 were first
scored by peak picking (Blakely & Simpson 1986, level 4; results in `cases/itakpe/archive/earlier_scoring_rules/`);
since 16 Dec 2026 they use the frozen SPI solution rule described below.

Validation (`scripts/validation/validate_spi.py`): 12 exact 2D cases (contact, thin sheet, cylinder; I = -10.44 and 90 deg;
north-south and east-west strike). Worst depth error 0.25%, every peak at 0 m offset. A north-south contact
at the Itakpe inclination needs a test body extending 5,000 km each way: its far edges bias it as 1/size.

M1, true top 1,200 m, frozen SPI rule: fitted depth of the strongest accepted crest (depth below ground;
`cases/itakpe/baselines/m1_scores.json`):

| Input | Contact | Thin sheet | Horizontal cylinder |
|---|---|---|---|
| Control, raw TMI | 429 m | 1,001 m | 1,562 m |
| Control, perfect RTP | 904 m | 1,931 m | 2,949 m |
| Realistic, raw TMI | 418 m | 1,011 m | 1,601 m |
| Realistic, FFT RTP | 901 m | 1,921 m | 2,982 m |

Raw TMI gives about half the depth of perfectly reduced data (904 against 429 m, a ratio of 2.11, for the contact model, control).

Euler vs SPI under the same source assumption (realistic, frozen rules): SI 1 vs thin sheet
814 vs 1,011 m; SI 2 vs cylinder 1,370 vs 1,601 m. The methods disagree by 16 to 19% of the true top. (An
earlier claim that they agreed came from cubic gridding and is withdrawn.)

Run: `python scripts/validation/validate_spi.py` then `python scripts/baselines/score_m1.py` (a few seconds).

## M2: source interference

Two prisms with overlapping anomalies. A is the M1 prism (top 1,200 m); B is A scaled by 2 (top 2,400 m),
so both anomalies have nearly the same strength (B is 6 to 8% stronger). Centre separation swept as d/z = 2, 3, 4, 6, 10 (the
parameter follows Melo et al. 2013; the values are ours). Every source is also run alone: interference = together minus alone.

Verification (`scripts/validation/verify_m2.py`): dipole-sum orders 1.74, 1.94, 1.99; stored A + B equals a two-prism call
to 2e-14 nT.

Scoring (`scripts/baselines/score_m2.py`): rule v1 (nearer-centre cells) was fixed before the run and failed; rule v2
(zone within one true depth of the outline, plus missed sources and spurious solutions) was written after
it and is labelled as such. Results under v2 (post hoc) and the frozen SPI rule (`cases/itakpe/baselines/m2_scores.json`;
the results under v1 are in `cases/itakpe/archive/earlier_scoring_rules/`):
- interference: median 166 m at d/z <= 4 (control and realistic pooled; 164 m realistic alone), 4 m at d/z = 10
- at d/z <= 4 the shallow source is pulled deeper, toward the deep one, in 35 of 35 cases (both pipelines; 17 of 17 realistic), and the deep source is never pulled shallower (0 of 32; 0 of 17 realistic). Over all five separations the counts are 51 of 59 and 2 of 56
- SPI misses the deep source at d/z = 2 with exact data; the realistic pipeline reports 1,040 m there (contact)
- SPI cylinder model misses source A (with B present) and B alone at d/z = 3 on realistic data: their crests fail
  the crest-offset window test of the frozen rule
- spurious Euler depths: SI 2 and 3 only at wide separations; SI 1 at every separation
- source A: Euler SI 2 and SPI cylinder agree most closely (164 m apart) at d/z = 4, where Euler is 28% and
  SPI 41% too deep. (The earlier 51 m agreement at d/z = 2 came from SPI peak picking and is withdrawn.)

Run: `python -m camde.itakpe.m2`, `python scripts/validation/verify_m2.py`, `python scripts/baselines/score_m2.py` (about 2 minutes),
then `python scripts/validation/validate_spi_rule.py`.

## Gridding: minimum curvature (15 Dec 2026)

Every realistic pipeline now grids with minimum curvature (`src/camde/gridding.py`): the Briggs (1974) functional,
solved directly as one sparse system, with a Keys (1981) cubic-convolution data operator. The curvature
weight 1e-2 was chosen blind by 5-fold spatial cross-validation and the one-standard-error rule (adopted
after truth errors had been seen; recorded as such). Against the exact field (`scripts/validation/validate_gridding.py`),
maximum error falls about 40% in the field and 60 to 75% in the vertical derivative compared with the old cubic
gridding. Results that changed: M1 realistic Euler SI 1 (852 m -> 1,206 m at 2.5 km by the rule of that time, which gave
1,216 m on exact data; under rule v2, from the rescoring of 16 Dec 2026, 814 m against 815 m); SPI noise peaks on M1 (502 -> 51); M2 estimates
(median change 56 m). The earlier M1 Euler-SPI agreement is withdrawn. All cubic-gridding outputs are kept in
`cases/itakpe/archive/cubic_gridding/`.

## SPI solution rule, frozen for M3 onward

The rule in force is stated in [protocol.md](protocol.md), section 4. This section records how it was chosen and tested.

Which SPI peaks count as solutions (`spi_solutions` in `src/camde/baselines.py`; tested in
`scripts/validation/validate_spi_rule.py`). The USGS LOCDEP procedure (Phillips 1997, described by Casto 2001, USGS
Open-File Report 01-505): crest = maximum of its 5 x 5 window; the narrowest cross-section is taken
as perpendicular to the strike (Roest et al. 1992, p. 120);
depth = least-squares fit of k = n d / ((h - h0)^2 + d^2) to the 5 nodes across strike; accept if the standard error
of d is at most 15% of d, d is above 0, and the fitted crest offset |h0| is at most two node steps (250 m along a
grid axis, 354 m diagonally, at 125 m cells). The 15% threshold is the one Casto (2001, p. 71) used with LOCDEP.
The 5-node fit, the offset h0 with its test and the curves for n = 2 and 3 are CAMDE's own: Casto (2001) gives the
contact curve k = d / (h^2 + d^2), and the Phillips (1997) report only a short description of the program (p. 27). On M2 the |h0| test causes two misses (rescoring of
16 Dec 2026). Tests (made with the former 2% gradient cutoff, except the exact 2D cases, which never used one): exact
2D cases within 0.02%; M1 realistic solutions 51 -> 4 (contact model); M2 spurious 0 or 1 (thin-sheet model;
1 to 3 for the contact model).
Not caught: at M2 d/z = 2 a gridding artefact stands in for the invisible deep source and passes the test.
Also fixed: the local wavenumber now takes its limit value where the horizontal gradient vanishes.

## M3: faulted basement step

Vertical fault, basement 1,000 m (upthrown) and 3,500 m (downthrown): design values inside the published ranges for
the Bida and Anambra basins (0.41 to 1.85 km for shallow sources, Onyema et al. 2025; 1.83 to 4.62 km for deeper ones,
Tsepav & Mallam 2017). The anomaly comes only from the block between the two levels: a finite-depth contact, for which SPI's
contact model is expected to return 750 m (Salem et al. 2014, eq. 5). Four strikes: N-S vs E-W (field along vs
across strike) and NW-SE vs NE-SW (same field angle; NW-SE is the Bida trend, Jimoh et al. 2021, p. 110, parallel to NGSA flight lines).
Run: `python -m camde.itakpe.m3`, `python scripts/validation/verify_m3.py`, `python scripts/validation/validate_euler_si0.py`,
`python scripts/baselines/score_m3.py`.

Euler now runs on our own least-squares solver for every SI (identical to Harmonica to 3e-8 m; adds SI 0 in
the offset form of Reid et al. 1990; exactly singular windows give no solution).

Results (realistic; truth 1,000 m): SPI contact 729-817 m (exact data 718-732 m, theory 750 m); Euler SI 0
826-956 m; Euler SI 1 (Oasis default) 1,624-1,672 m. On exact data standard Euler accepts no solution inside the
fault zone (along-strike position undetermined on a 2D source; Mushayandebvu et al. 2004); in the
stored run one SI 0 window outside the zone is accepted at 5,427 m and scored as spurious, but this depends on the
processor: the case is exactly two-dimensional, so rounding decides it, and on another processor no window was accepted. Euler SI 1 and SPI thin sheet agree
within 14-78 m while both are 59-67% too deep. On the fault parallel to the flight lines, survey
and gridding shift SPI's contact model by +99 m from its value on exact data; the other two models move by +9 and +10 m.

## M4: dipping basement

Random-block basement (a simplified form of the Spector & Grant 1970 ensemble: 1,600 columns of 1 km, Gaussian susceptibility contrast,
mean 0, s.d. 0.01 SI, seed 20261215) with a top dipping east at 0, 2, 4 and 6 degrees (3,000 m at the centre),
same blocks at every dip. Run: `python -m camde.itakpe.m4` (about 7 minutes), `python scripts/validation/verify_m4.py`,
`python scripts/baselines/score_m4.py`.
Results (realistic, errors against the local true top, depths below ground; `cases/itakpe/baselines/m4_scores.json`,
keys results["6.0|realistic"] and so on): against 0 degrees, Euler's median bias changes by at most
5.6 percentage points at any dip and SI. SPI accepts 18 to 64 solutions per source model and dip. Its contact model
stays 61 to 63% shallow at every dip; the other two move more: from 0 to 6 degrees the thin sheet goes from -16.0% to
-27.2% (11.2 points) and the horizontal cylinder from +24.6% to +5.7% (18.9 points). At 6 degrees the deep half of the basement (local true top deeper than
3,000 m below ground) holds 23 to 41% of Euler solutions and 29 to 35% of SPI solutions. Under the former 2% gradient
cutoff SPI kept only 4 to 10 solutions at 4 and 6 degrees, all over the shallow (western) half at 6 degrees, and its
dip 6 median errors ranged from -16% (contact) to +111% (cylinder); those results are in
`cases/itakpe/archive/frozen_cutoff_2pct/` (cutoff removed 17 Dec 2026).
The spectral centroid, M4's target, is not built yet.

### How M4 is scored

M4 has no discrete source, so the zones of scoring rule v2 (post hoc) do not apply. `scripts/baselines/score_m4.py` scores it as follows; the rules were fixed before the first run, except where marked.

- Pipelines: control = the exact field on the 125 m grid, with derivatives by the same grid operators as the realistic pipeline (finite differences across, FFT upward), so it removes survey sampling and gridding error only; realistic = survey lines, block median, minimum curvature.
- Methods: Euler SI 0 to 3 with the frozen windows and acceptance; SPI with the frozen solution rule, the fitted depth of every accepted crest (depth below sensor minus 80 m, so depth below ground). Region: within 11 km of the origin (|e|, |n| <= 11 km), with no gradient cutoff.
- Every solution is scored against the local true top at its own position (`true_top()` in `src/camde/itakpe/m4.py`), as relative error = (estimate - truth) / truth.
- Per method, pipeline and dip: number of solutions (`n`), median relative error (the bias, `median_rel_err`), median absolute relative error (`median_abs_rel_err`) and share within +/-15% (`within_15pct`).
- Dip effect: median relative error at each dip minus that at 0 degrees, in percentage points.
- Agreement against accuracy: for Euler SI 0 with SPI contact and Euler SI 1 with SPI thin sheet, the difference of their median relative errors beside each one's median relative error.
- Added after the first run, as a description and not a pre-set metric: the share of solutions over the deeper half of the basement (local true top deeper than the 3,000 m centre value, `share_over_deep_half`) and the deepest local true top at which any solution was found (`deepest_truth_m`).

Stored in `cases/itakpe/baselines/m4_scores.json`, key `results["<dip>|<pipeline>"]["<method>"]`.

## Processing settings

The settings in force are stated in [protocol.md](protocol.md), sections 3 and 4. This section records the reasons and the sensitivity study.

Grid cell 125 m, a quarter of the 500 m line spacing: established practice (one quarter to one fifth of the
line spacing, Foss 2025, p. 46; one third to one fifth, Tawey et al. 2020, p. 15). Euler window 20 cells (2.5 km) with 50% overlap: the overlap is CAMDE's own. Sensitivity study
(rules fixed in writing before the run of 16 Dec 2026, `python scripts/analyses/sensitivity_window_cell.py`,
`cases/itakpe/analyses/sensitivity_window_cell.json`): window steps of 20, 5 and 1 cells and grid
cells of 167 m and 100 m change per-source estimates by a median of 0.8 to 5.1% of the true top per model (key
main_effects, realistic pipeline; M4 in percentage points of its median error). Single estimates move more, up
to 61% of the true top (M5, grid cell) and 16 points (M4, grid cell; key largest_abs_delta_pct_of_true_top). The
61% move rests on few solutions (2 accepted in the zone, rising to 3), as does M2's largest window-step move (12
falling to 2, window step 20 cells); M4's rests on 18 rising to 24 (key largest_at). These
figures leave out estimates that appear or vanish: 21 in the realistic pipeline, 13 of them on M2 with another grid cell
(key status_changes). The sensitivity study was
rerun on 17 Dec 2026 with its base set to the rules in force after the cutoff removal: every configuration now
runs without the gradient cutoff except the three levels of the cutoff itself (1%, 2% and 5%), which keep its effect measured. The
earlier run, in which the window-step and grid-cell configurations still used the 2% cutoff, is kept in
`cases/itakpe/archive/frozen_cutoff_2pct/`. The gradient cutoff (windows and SPI
nodes below 2% of the map maximum gradient were skipped) was removed post hoc on 17 Dec 2026 by logged decision:
it changed no per-source estimate under the rules in force in M1, M2, M3 or M5, and in M4 the maximum it was
measured against was an FFT artefact at the grid corner. Results under the former cutoff:
`cases/itakpe/archive/frozen_cutoff_2pct/`.

## M5: thin sheet beside thick block

A 50 m magnetite band (0.5 SI, after Clark & Schmidt 1994; the width is ours) and a 6 km block
(0.05 SI), both tops 1,000 m, NE-SW strike across the flight lines. Run: `python -m camde.itakpe.m5`,
`python scripts/validation/verify_m5.py`, `python scripts/baselines/score_m5.py`. Results (realistic): correct index within 8-13% on
each body; band with SI 0 -67%; block with SI 1 (Oasis default) +93%; no single index serves both.
