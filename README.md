<p>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/banner_dark.svg">
    <img src="assets/banner_light.svg" width="880" alt="CAMDE: Critical Assessment of Magnetic Depth Estimation. By Auwal Musa, PhD.">
  </picture>
</p>

[![Version 0.1.0](https://img.shields.io/badge/version-0.1.0-1f5fd0)](#status) [![DOI: 10.5281/zenodo.25596147](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25596147-1f5fd0)](https://doi.org/10.5281/zenodo.25596147) [![Tests](https://github.com/auwalmusa/camde/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/auwalmusa/camde/actions/workflows/tests.yml) [![Python 3.13](https://img.shields.io/badge/python-3.13-1f5fd0)](#installation) [![Code: BSD 3-Clause](https://img.shields.io/badge/code-BSD_3--Clause-57606a)](LICENSE) [![Data: CC BY 4.0](https://img.shields.io/badge/data-CC_BY_4.0-57606a)](LICENSE-DATA)

---

CAMDE is an open benchmark for methods that estimate how deep magnetic rocks are buried, from aeromagnetic surveys. On real ground, the true depth is rarely known without drilling. In CAMDE, every survey is simulated over bodies whose depths are known, so any method can be checked against the right answer, on the same data and by the same rules.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/overview_dark.png">
    <img src="assets/overview_light.png" width="800" alt="One simulated survey over a buried body, and the depths given by six settings of two methods">
  </picture>
</p>
<p align="center"><sub>One survey, one buried body, six common settings of two methods. Only one comes within 15% of the true depth.<br>Model M1, noise-free, scoring rule v2 (post hoc). Source: <code>cases/itakpe/baselines/m1_scores.json</code>.</sub></p>

## Installation

CAMDE needs Python 3.13. To install it from the GitHub repository, run
```
git clone https://github.com/auwalmusa/camde.git
cd camde
python -m venv .venv
source .venv/bin/activate               # Windows: .venv\Scripts\activate
pip install -r requirements-lock.txt    # the exact versions behind the stored results
pip install -e .                        # adds the camde command
```

## Example

These commands simulate one survey, estimate the depth of the body under it with Euler deconvolution, and score the answer:
```
camde survey M1
python examples/euler.py
camde score my_method
```
The last one prints
```
CAMDE-Itakpe: 1 of 15 surveys scored. Depths are below ground.
A depth passes when it is within 15% of the true top.

survey    body      true top  your depth    error          solutions
M1        prism      1,200 m     1,370 m     +14%    pass          8

Your depth is the median of the solutions in the body's zone: M1.

Not submitted: M2_r2, M2_r3, M2_r4, M2_r6, M2_r10, M3_N-S, M3_NE-SW, M3_E-W, M3_NW-SE, M4_dip0, M4_dip2, M4_dip4, M4_dip6, M5.

Saved in my_method/scores.json. Provisional: the surveys have no measurement noise yet.
```
To test your own method, replace two lines in [`examples/euler.py`](examples/euler.py), or use any other software: a survey is a CSV file, and so is an answer (see [Using the benchmark](#using-the-benchmark)). Two of the libraries, Harmonica and xrft, print warnings about their own code; they do not affect the result.

## Models

The first case, **CAMDE-Itakpe**, uses the Earth's magnetic field at the Itakpe iron-ore deposit in Kogi State, Nigeria. The field there is almost horizontal (inclination −10.44°, IGRF-14, epoch 2025.0).

| Model | Surveys | What it tests | True top, below ground |
| --- | --- | --- | --- |
| M1 | `M1` | A single isolated body | 1,200 m |
| M2 | `M2_r2` `M2_r3` `M2_r4` `M2_r6` `M2_r10` | Two bodies whose anomalies overlap, at five distances | 1,200 m and 2,400 m |
| M3 | `M3_N-S` `M3_NE-SW` `M3_E-W` `M3_NW-SE` | A fault in the basement, in four directions | 1,000 m |
| M4 | `M4_dip0` `M4_dip2` `M4_dip4` `M4_dip6` | A basement surface sloping by 0 to 6 degrees | 3,000 m at the centre |
| M5 | `M5` | A thin sheet beside a thick block | 1,000 m for both |
| M6 | planned | Rocks with remanent magnetisation | |
| M7 | planned | A magnetic layer inside the sediments | |
| M8 | planned | Everything combined | |

How each model is built and checked is described in [docs/itakpe.md](docs/itakpe.md).

## Using the benchmark

### Surveys

`camde survey` lists the fifteen surveys, `camde survey M3_N-S` writes one, and `camde survey all` writes them all. They can also be downloaded ready-made, with their true depths, from [Zenodo](https://doi.org/10.5281/zenodo.25596147). Each is a CSV file, with positions in metres and the anomaly in nanotesla:
```
line_id,is_tie,easting_m,northing_m,height_m,tfa_nT
1000,0,9798.990,10000.000,80.000,0.091647
1000,0,9803.940,9995.050,80.000,0.091403
```

### Your depths

Put one CSV file per survey in a folder, named after the survey (`M1.csv`, `M3_N-S.csv`), with one row per solution. You can submit some surveys or all of them. The columns can be in any order, and others are ignored:

| Column | Meaning |
| --- | --- |
| `easting_m`, `northing_m` | Position |
| `depth_below_ground_m` or `depth_below_sensor_m` | Depth, positive downwards. Use exactly one: the two differ by 80 m, so the name must say which it is |
| `strength` | Optional, for a method that ranks its solutions. Larger is stronger |

`camde score` finds the solutions that belong to each body and takes their median depth, or the strongest one if you give a `strength`. It prints the scores and saves them in `scores.json`.

### Scores

A depth passes when it is within 15% of the true depth, both below ground. A body for which a method finds nothing counts as missed, and solutions that belong to no body are counted separately. The rules, where each one comes from, and every change with its date are in [docs/protocol.md](docs/protocol.md).

Two baseline methods are scored so far: Euler deconvolution and source parameter imaging (SPI).

### True answers

Every model comes with its truth. The sensor flies 80 m above the ground, so each file says what its depths are measured from:
```
{
  "model": "M1",
  "depth_frame": "every depth is below ground unless the key says below_sensor",
  "depth_to_top_below_ground_m": 1200.0,
  "depth_to_top_below_sensor_m": 1280.0,
  "susceptibility_SI": 0.05
}
```

### Outputs

Run every model, check and score with one command. It takes about 40 minutes on two processor cores:
```
python scripts/run_all.py
python scripts/compare_results.py    # does your computer give the stored results?
```

```
cases/itakpe/
├── data/          surveys and true answers
├── baselines/     depths and scores of the two baseline methods
├── validation/    checks against exact answers
├── analyses/      sensitivity to the processing settings
└── archive/       earlier results, kept for comparison
```

## Status

Version 0.1.0 is the first public release. It holds five of the eight planned models and two baseline methods.

- **No measurement noise yet.** Real surveys are noisier, so these scores are probably kinder than real ground would be. The next release adds noise to every survey, and the scores will change. Quote the version with any score.
- **How the results were checked.** A second scoring program, written separately from the rules in [docs/protocol.md](docs/protocol.md), gave the same scores for the realistic surveys. A full run on a Windows computer gave every body the same score as the Linux computer that made the stored results. The checks of each model against exact answers are in `cases/itakpe/validation/`.
- **Not peer reviewed.** The scoring rule was written after the first results of model M2 had been seen, and is marked "post hoc" wherever it is used. Results under earlier rules are kept in `cases/itakpe/archive/`.

Questions, corrections, and the scores of other methods are welcome: please [open an issue](https://github.com/auwalmusa/camde/issues).

## Citation

A paper is in preparation. Until then, please cite the software:
```
@software{musa_camde,
  author  = {Musa, Auwal M.},
  title   = {{CAMDE}: Critical Assessment of Magnetic Depth Estimation},
  year    = {2026},
  version = {0.1.0},
  doi     = {10.5281/zenodo.25596147},
  url     = {https://github.com/auwalmusa/camde}
}
```

## Acknowledgements

CAMDE is built on open-source software, above all [Harmonica](https://github.com/fatiando/harmonica) and [Verde](https://github.com/fatiando/verde), and was developed with the help of an AI system. See [ACKNOWLEDGEMENTS](ACKNOWLEDGEMENTS) for details, and [docs/references.md](docs/references.md) for the sources behind the methods.

## License

The code is released under the [BSD 3-Clause licence](LICENSE). The data and results in `cases/` are released under [CC BY 4.0](LICENSE-DATA).
