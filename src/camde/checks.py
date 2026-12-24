"""Pass or fail for the check scripts (verify_*.py and validate_*.py).

Each check script ends with finish([...]), one entry per criterion. If any criterion fails, or if there are
none, the script exits with status 1, so a wrong result can no longer look like a finished run. The report
goes to standard error, so the logs captured from standard output do not change.

The limits were set on 22 Dec 2026, after the results had been seen:
  ORDER      a cell-centred dipole sum is a midpoint rule, so its error falls at order 2 (theory)
  DEPTH_PCT  largest depth error on a case with an exact answer; CAMDE's own choice, 15 times tighter than
             the benchmark's 15% accuracy tolerance
  SAME_NT    two calculations of the same field; they may differ by floating-point rounding only
  SAME_M     two solvers on the same window; 1 mm, well above rounding (about 1e-6 m, which varies between
             machines) and well below the 1 m shift that a 0.01% error in the structural index causes
A comparison with NaN is False, so a NaN result fails.
"""
import math
import sys

ORDER = (1.8, 2.2)
DEPTH_PCT = 1.0
SAME_NT = 1e-9
SAME_M = 1e-3


def between(name, value, low, high):
    return name, bool(low <= value <= high), f"{value:.4g}, allowed {low:g} to {high:g}"


def at_most(name, value, limit, unit):
    return name, bool(value <= limit), f"{value:.3g} {unit}, allowed at most {limit:g} {unit}"


def second_order(name, errors):
    """Order of convergence over the last refinement, which halves the cell size."""
    return between(f"{name}: order of convergence", math.log2(errors[-2] / errors[-1]), *ORDER)


def finish(criteria):
    """Print PASS or FAIL for each (name, passed, detail) and exit with status 1 unless all pass."""
    for name, passed, detail in criteria:
        print(f"{'PASS' if passed else 'FAIL'}  {name}: {detail}", file=sys.stderr)
    if not criteria:
        print("FAIL  no criterion was tested", file=sys.stderr)
    if not criteria or not all(passed for _, passed, _ in criteria):
        sys.exit(1)
