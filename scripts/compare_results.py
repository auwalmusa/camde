"""Compare the results of a fresh run with the stored ones, and stop with an error if they do not agree.

Run from the repository root, after scripts/run_all.py, in a git checkout:

    python scripts/compare_results.py

Every number in every JSON result is compared with the version in the last commit. The limits were set on
23 Dec 2026, before CAMDE had run on a second computer:
  distances (keys ending in _m)      1 mm
  percentages (keys ending in _pct)  0.0001 percentage points, which is 1 mm in a depth of 1 km
  everything else                    one part in a million, or 1e-9 where the value is almost zero
Counts and accepted or missed depths must be equal. Run times, dates, versions and file fingerprints are not
results and are left out. Figures and logs are not compared: they show the same numbers.

Perfectly symmetrical cases on exact data (the control pipeline of M1 and M3, and the exact two-dimensional checks)
have ties that rounding decides, and rounding differs between processors. There, a count may differ and a depth may
appear or vanish, but where both computers give a depth it must agree. Such differences are listed, not hidden.
Found on 22 and 23 Dec 2026 by imitating an older processor; every result of the realistic pipeline was the same.

Added after the first Windows run (23 Dec 2026, post hoc): the errors of the old cubic gridding are listed, not
counted. It was replaced on 15 Dec 2026 and is kept for comparison only. It joins neighbouring points into triangles,
and rounding decides which: moving every survey point by about 0.001 mm changed its M2 map by 0.15 to 0.47 nT in 14
trials, against less than 0.0000001 nT inside the scoring area for the minimum-curvature gridding in use.
"""
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CASE = "cases/itakpe"
NOT_A_RESULT = re.compile(r"(^run_utc$|_s$|^runtime|sha256|^bytes$|^software$|^versions?$|^python$|^platform$|^created)")
RECOUNTS = {"flags", "flagged_records"}                     # sensitivity study: recounts of records compared one by one
TIE_FILES = re.compile(r"/(m[13]_|spi_rule_validation|euler_si0_validation)")
TIE_KEYS = re.compile(r"control|^A_exact_2D$|^exact_contacts$")
OLD_GRIDDING = "cubic (old)"
UNIT = re.compile(r"_(m|pct|nT|A)$")
UNDEFINED_POSITIONS = {"at_easting_m", "at_northing_m", "median_along_strike_offset_m"}    # along a two-dimensional body


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, check=True).stdout.decode("utf-8")


def has_ties(file, path, item):
    """Is this part of a result one of the perfectly symmetrical cases on exact data?"""
    key = path[-1] if path else ""
    if isinstance(item, dict):
        if item.get("model") in ("M1", "M3") and item.get("pipeline") == "control":
            return True
        if str(item.get("record", "")).startswith(("M1|control", "M3|control")):
            return True
    if TIE_FILES.search(file) or path[:2] in (("models", "M1"), ("models", "M3")):
        return bool(TIE_KEYS.search(key))
    return path[:1] == ("main_effects",) and path[2:3] in (("M1",), ("M3",)) and key in ("all", "control")


def pairs(file, old, new, path=(), ties=False):
    """Every (path, old value, new value, whether ties decide it) in two results of the same structure."""
    ties = ties or has_ties(file, path, old)
    if isinstance(old, dict) and isinstance(new, dict):
        for key in [*old, *(k for k in new if k not in old)]:
            if key not in RECOUNTS and not NOT_A_RESULT.search(key) and not re.search(r"\.(py|json|csv|npz)$", key):
                yield from pairs(file, old.get(key, "(absent)"), new.get(key, "(absent)"), (*path, key), ties)
    elif isinstance(old, list) and isinstance(new, list) and len(old) == len(new):
        for i, (a, b) in enumerate(zip(old, new)):
            yield from pairs(file, a, b, (*path, str(i)), ties)
    else:
        yield path, old, new, ties


def same(path, a, b):
    if isinstance(a, bool) or isinstance(b, bool) or not all(isinstance(v, (int, float)) for v in (a, b)):
        return a == b
    if a == b or (a != a and b != b):                       # equal, or both NaN
        return True
    if isinstance(a, int) and isinstance(b, int):           # a count
        return False
    unit = next((k for k in reversed(path) if UNIT.search(k)), "")       # the unit may stand above a named entry
    if unit.endswith("_pct"):
        return abs(a - b) <= 1e-4
    if unit.endswith("_m") and not unit.endswith("_per_m"):
        return abs(a - b) <= 1e-3
    return abs(a - b) <= max(1e-9, 1e-6 * max(abs(a), abs(b)))


def allowed_by_ties(path, a, b):
    """A count, or a depth that appears or vanishes. Two different depths, or a missing part, are never allowed."""
    if "(absent)" in (a, b) or isinstance(a, (dict, list)) or isinstance(b, (dict, list)):
        return False
    return path[-1] in UNDEFINED_POSITIONS or not (isinstance(a, float) and isinstance(b, float))


def main():
    files = [f for f in git("ls-files", CASE).split() if f.endswith(".json") and "/archive/" not in f]
    total, tied, old_gridding, different = 0, [], [], []
    for f in files:
        old, new = json.loads(git("show", f"HEAD:{f}")), json.loads((ROOT / f).read_text(encoding="utf-8"))
        for path, a, b, ties in pairs(f, old, new):
            total += 1
            if not same(path, a, b):
                where = f"{f[len(CASE) + 1:]}  {'/'.join(path)}"
                group = tied if ties and allowed_by_ties(path, a, b) else old_gridding if OLD_GRIDDING in path else different
                group.append(f"{where}: {a} -> {b}")
    print(f"{len(files)} result files, {total:,} values compared")
    print(f"\nTies on exact data, decided by rounding: {len(tied)}", *tied, sep="\n  ")
    print(f"\nOld cubic gridding, replaced and kept for comparison only: {len(old_gridding)}", *old_gridding, sep="\n  ")
    print(f"\nDifferent: {len(different)}", *different[:200], sep="\n  ")
    if different:
        sys.exit(f"\nThe results do NOT agree: {len(different)} values differ beyond the limits.")
    print("\nThe results agree.")


if __name__ == "__main__":
    main()
