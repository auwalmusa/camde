"""Output folders of case one, CAMDE-Itakpe, relative to the repository root.

Every script runs from the repository root (for example python scripts/baselines/score_m2.py or
python -m camde.itakpe.m1), so these relative paths name the same folders from every script.
"""
CASE = "cases/itakpe"            # case metadata (camde_itakpe_metadata.json)
DATA = f"{CASE}/data"            # generators M1 to M5: survey data (git-ignored), truth, grids, figures, logs
BASELINES = f"{CASE}/baselines"  # scripts/baselines/: the baseline methods scored on each model
VALIDATION = f"{CASE}/validation"  # scripts/validation/: checks of the models, the gridding and the baseline methods
ANALYSES = f"{CASE}/analyses"    # scripts/analyses/: sensitivity to the processing settings
ARCHIVE = f"{CASE}/archive"      # earlier results kept for comparison; never rewritten
