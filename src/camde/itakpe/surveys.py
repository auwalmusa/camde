"""The fifteen surveys of CAMDE-Itakpe that a method is scored on, and the truth behind each one.

M1, M2, M3 and M5 have separate bodies, defined in camde.itakpe.sources. M4 is a continuous basement surface: each
solution is compared with the depth of the surface below it.
"""
import csv
import shutil
import subprocess
import sys
from functools import partial
from pathlib import Path
from typing import Callable, NamedTuple

import numpy as np

from camde.itakpe import m2, m3, m4, sources
from camde.itakpe.paths import DATA


class Survey(NamedTuple):
    model: str                              # the module in camde.itakpe that builds it
    about: str
    fields: tuple[str, ...]                 # the anomalies in the model's archive that add up to this survey
    area_m: float                           # solutions count while |easting| and |northing| stay within this
    bodies: Callable | None = None          # () -> {name: camde.scoring.Source}
    surface: Callable | None = None         # (easting, northing) -> true depth below ground, m
    centre_depth_m: float | None = None     # a dipping surface: its depth at the centre, where the deeper half begins


SURVEYS = {"M1": Survey("m1", "one isolated body", ("tfa_nT",), 7_500.0, sources.m1)}
for _r in m2.RATIOS:
    SURVEYS[f"M2_r{_r}"] = Survey("m2", f"two bodies {_r * m2.Z_A / 1000:g} km apart", (f"tfa_A_r{_r}", f"tfa_B_r{_r}"),
                                  11_000.0, partial(sources.m2_pair, _r))
for _name, _azimuth in m3.STRIKES.items():
    SURVEYS[f"M3_{_name}"] = Survey("m3", f"a fault step striking {_name}", (f"tfa_{_name}",), 11_000.0,
                                    partial(sources.m3_step, _azimuth))
for _dip in m4.DIPS:
    SURVEYS[f"M4_dip{_dip:.0f}"] = Survey("m4", f"a basement surface dipping {_dip:.0f} degrees", (f"tfa_dip{_dip:.0f}",),
                                          11_000.0, surface=partial(m4.true_top, dip=_dip),
                                          centre_depth_m=m4.Z_CENTRE if _dip else None)
SURVEYS["M5"] = Survey("m5", "a thin sheet beside a thick block", ("tfa_band", "tfa_block"), 11_000.0, sources.m5_bodies)


def write(name, folder):
    """Write one survey as a CSV file, building its model first if that has not been done. Returns the path.

    A method gets exactly the data CAMDE's own scripts use: M1 is the same file, stored to 1 mm and 0.000001 nT, and the
    others are written with every digit. Rounding their positions to 1 mm was enough to change one accepted SPI solution
    on M4 (found on 23 Dec 2026).
    """
    survey = SURVEYS[name]
    archive = Path(DATA, f"{survey.model}_survey.{'csv' if name == 'M1' else 'npz'}")
    if not archive.exists():
        print(f"Building model {survey.model.upper()} first (M4 takes several minutes, the others under one).", flush=True)
        subprocess.run([sys.executable, "-m", f"camde.itakpe.{survey.model}"], check=True, stdout=subprocess.DEVNULL)
    path = Path(folder, f"{name}.csv")
    path.parent.mkdir(parents=True, exist_ok=True)
    if name == "M1":
        shutil.copyfile(archive, path)
        return path
    with np.load(archive) as d:
        columns = [d["line_id"], (d["is_tie"] == "tie").astype(int), d["easting_m"], d["northing_m"], d["height_m"],
                   sum(d[field] for field in survey.fields)]
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["line_id", "is_tie", "easting_m", "northing_m", "height_m", "tfa_nT"])
        writer.writerows(zip(*(column.tolist() for column in columns)))
    return path
