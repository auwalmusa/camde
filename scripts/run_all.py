"""Reproduce case one, CAMDE-Itakpe, from a clean checkout: models, checks, scores and the sensitivity study.

Run from the repository root, on Windows, Mac or Linux:

    python scripts/run_all.py

Every result is written under cases/itakpe/. The steps run in dependency order and stop at the first one that
fails. Every model is scored before the check of the camde command and the sensitivity study, which read the scores.
Text printed by a step goes to the log file named beside it.
"""
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
D, B, V = "cases/itakpe/data", "cases/itakpe/baselines", "cases/itakpe/validation"

STEPS = [  # (command, log file or None)
    ("-m camde.itakpe.m1", None),
    ("scripts/validation/verify_m1.py", None),
    ("scripts/baselines/score_m1.py", f"{B}/m1_scores_log.txt"),
    ("scripts/validation/validate_euler.py", None),
    ("scripts/validation/validate_spi.py", None),
    ("-m camde.itakpe.m2", f"{D}/m2_log.txt"),
    ("scripts/validation/verify_m2.py", f"{V}/m2_verification_log.txt"),
    ("scripts/baselines/score_m2.py", f"{B}/m2_scores_log.txt"),
    ("scripts/validation/validate_gridding.py", f"{V}/gridding_validation_log.txt"),
    ("scripts/validation/validate_spi_rule.py", f"{V}/spi_rule_validation_log.txt"),
    ("-m camde.itakpe.m3", f"{D}/m3_log.txt"),
    ("scripts/validation/verify_m3.py", f"{V}/m3_verification_log.txt"),
    ("scripts/validation/validate_euler_si0.py", f"{V}/euler_si0_validation_log.txt"),
    ("scripts/baselines/score_m3.py", f"{B}/m3_scores_log.txt"),
    ("-m camde.itakpe.m4", f"{D}/m4_log.txt"),
    ("scripts/validation/verify_m4.py", f"{V}/m4_verification_log.txt"),
    ("scripts/baselines/score_m4.py", f"{B}/m4_scores_log.txt"),
    ("-m camde.itakpe.m5", f"{D}/m5_log.txt"),
    ("scripts/validation/verify_m5.py", f"{V}/m5_verification_log.txt"),
    ("scripts/baselines/score_m5.py", f"{B}/m5_scores_log.txt"),
    ("scripts/validation/validate_score_command.py", f"{V}/score_command_validation_log.txt"),
    ("scripts/analyses/sensitivity_window_cell.py", None),
    ("-m camde.itakpe.metadata", None),
]


def main():
    env = {**os.environ, "PYTHONUTF8": "1", "MPLBACKEND": "Agg"}
    for folder in (D, B, V, "cases/itakpe/analyses"):
        (ROOT / folder).mkdir(parents=True, exist_ok=True)
    start = time.time()
    for i, (command, log) in enumerate(STEPS, 1):
        t = time.time()
        print(f"[{i}/{len(STEPS)}] {command}", flush=True)
        r = subprocess.run([sys.executable, *command.split()], cwd=ROOT, env=env, stdout=subprocess.PIPE)
        if log:
            (ROOT / log).write_bytes(r.stdout.replace(b"\r\n", b"\n"))
        if r.returncode:
            sys.exit(f"Stopped: step {i} failed (exit status {r.returncode}). Its error message is above.")
        print(f"        done in {time.time() - t:.0f} s", flush=True)
    print(f"All {len(STEPS)} steps done in {(time.time() - start) / 60:.0f} minutes.")


if __name__ == "__main__":
    main()
