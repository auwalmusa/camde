# M1 and M2 under the earlier scoring rules

These are the files that four scripts wrote until 23 Dec 2026, copied unchanged. They are kept because the rules changed after results had been seen (post hoc), and the earlier results are part of that record. **They are not the scores of CAMDE.** The scores are in `cases/itakpe/baselines/m1_scores.json` and `m2_scores.json`.

The earlier rules:

- **Euler on M1**: the median of every accepted solution on the map, near the body or not. It gave 1,206 m below ground where the rule in force gives 814 m (structural index 1, 2.5 km window, realistic pipeline).
- **SPI on M1 and M2**: the depth from the strongest peak of the local wavenumber (Blakely and Simpson 1986, level 4), without the fit across the crest and its three tests.
- **Rule v1 on M2**: every solution counts for the body whose centre is nearer, however far away it is.

| File | What it holds |
| --- | --- |
| `m1_euler_results.json` | Euler on M1: `median_depth_m`, the earlier rule; `estimate_m`, the rule in force |
| `m1_spi_results.json`, `m1_spi_log.txt`, `m1_spi.png` | SPI on M1, the earlier rule |
| `m1_scores_v2.json` | M1 under the rules in force (`v2`, `new`), each beside the earlier result (`old_rule`) |
| `m2_scores.json`, `m2_scores_log.txt`, `m2_scores.png` | M2 under rules v1 and v2, SPI by the earlier peak picking |
| `m2_spi_rescored.json` | SPI on M2 under the rules in force, each beside the earlier result |
| `rescore_m1_m2.log` | The run that produced the two files of the rules in force |

Some counts of spurious Euler solutions in these files are higher by one or two than in today's files, because the earlier scripts kept solutions that lie outside the scoring area. `docs/protocol.md`, section 7, records every change.
