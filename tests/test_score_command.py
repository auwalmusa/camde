"""The camde command against cases worked out by hand, wrong files, and the README's example as printed.

M1 is one body, 1 km wide and centred at (0, 0), with its true top 1,200 m below ground. The sensor is 80 m up.
"""
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

from camde import submissions
from camde.__main__ import main

ROOT = Path(__file__).resolve().parents[1]
GROUND = "easting_m,northing_m,depth_below_ground_m\n"
M1 = GROUND + "0,0,1300\n100,0,1100\n0,1600,1500\n0,5000,9000\n9000,0,500\n"


@pytest.fixture(autouse=True)
def in_the_repository(monkeypatch):
    monkeypatch.chdir(ROOT)


def score(folder, **files):
    for name, text in files.items():
        (folder / f"{name}.csv").write_text(text)
    return submissions.score_folder(folder)["surveys"]


def test_one_body_by_hand(tmp_path):
    result = score(tmp_path, M1=M1)["M1"]
    body = result["bodies"]["prism"]
    assert body["estimate_m"] == 1300.0 and body["solutions_in_zone"] == 3         # median of 1300, 1100 and 1500
    assert body["error_m"] == 100.0 and body["within_15pct"]
    assert (result["spurious"], result["spurious_median_m"]) == (1, 9000.0)        # 4,500 m from the body
    assert result["outside_scoring_area"] == 1                                     # 9 km east; the area ends at 7.5 km


def test_depth_below_the_sensor_is_80_m_more(tmp_path):
    text = "depth_below_sensor_m,northing_m,easting_m,remark\n1380,0,0,a\n1180,0,100,b\n1580,1600,0,c\n"
    assert score(tmp_path, M1=text)["M1"]["bodies"]["prism"]["estimate_m"] == 1300.0


def test_a_method_that_ranks_its_solutions(tmp_path):
    text = "easting_m,northing_m,depth_below_ground_m,strength\n0,0,1300,2\n100,0,1000,7\n0,0,1500,1\n0,5000,900,99\n"
    result = score(tmp_path, M1=text)["M1"]
    assert result["bodies"]["prism"]["estimate_m"] == 1000.0 and result["estimate_rule"] == submissions.STRONGEST


@pytest.mark.parametrize("depth, passes", [(1380, True), (1381, False), (1020, True), (1019, False)])
def test_the_pass_mark_is_15_percent_of_the_true_top(tmp_path, depth, passes):
    assert score(tmp_path, M1=f"{GROUND}0,0,{depth}\n")["M1"]["bodies"]["prism"]["within_15pct"] is passes


def test_no_solutions_is_a_miss_not_an_error(tmp_path):
    body = score(tmp_path, M1=GROUND)["M1"]["bodies"]["prism"]
    assert body["missed"] and body["estimate_m"] is None and not body["within_15pct"]


def test_a_solution_above_the_ground_counts(tmp_path):
    result = score(tmp_path, M1=GROUND + "0,0,-50\n0,0,1200\n0,0,1300\n")["M1"]
    assert result["bodies"]["prism"]["estimate_m"] == 1200.0 and result["above_ground"] == 1


def test_a_surface_by_hand(tmp_path):
    surface = score(tmp_path, M4_dip0=GROUND + "0,0,3300\n5000,0,2400\n")["M4_dip0"]["surface"]   # +10% and -20%
    assert surface["n"] == 2 and surface["within_15pct"] == 0.5
    assert surface["median_rel_err"] == pytest.approx(-0.05) and surface["median_abs_rel_err"] == pytest.approx(0.15)


@pytest.mark.parametrize("name, text, message", [
    ("M1", "easting_m,northing_m,depth_m\n0,0,1200\n", "measured from"),
    ("M1", "easting_m,northing_m,depth_below_ground_m,depth_below_sensor_m\n0,0,1200,1280\n", "exactly one depth"),
    ("M1", "x,y,depth_below_ground_m\n0,0,1200\n", "no column named easting_m or northing_m"),
    ("M1", GROUND + "0,0,1200\n0,0,*\n", "line 3"),
    ("M1", GROUND + "0,0\n", "line 2"),
    ("M1", GROUND + "0,0,nan\n", "line 2"),
    ("M1", GROUND + "0,0,-1200\n", "elevations"),
    ("M1", "", "no column named"),
    ("M2_r5", GROUND, "not the name of a survey"),
])
def test_a_wrong_file_stops_with_the_reason_and_saves_nothing(tmp_path, name, text, message):
    (tmp_path / f"{name}.csv").write_text(text)
    with pytest.raises(SystemExit) as stop:
        main(["score", str(tmp_path)])
    assert f"{name}.csv" in str(stop.value) and message in str(stop.value)
    assert not (tmp_path / "scores.json").exists()


def test_two_files_for_one_survey_stop(tmp_path):
    (tmp_path / "M1.csv").write_text(M1)
    (tmp_path / "m1.CSV").write_text(GROUND)
    if len(list(tmp_path.iterdir())) == 1:
        pytest.skip("this file system does not tell M1.csv from m1.CSV")
    with pytest.raises(SystemExit) as stop:
        main(["score", str(tmp_path)])
    assert "same survey as M1.csv" in str(stop.value)


@pytest.mark.parametrize("make", [False, True])
def test_a_missing_or_empty_folder_stops(tmp_path, make):
    folder = tmp_path / "my_method"
    if make:
        folder.mkdir()
    with pytest.raises(SystemExit):
        main(["score", str(folder)])


def test_the_report_and_the_saved_scores(tmp_path, capsys):
    (tmp_path / "m1.CSV").write_text(M1)                                            # the name in any case
    (tmp_path / "M3_E-W.csv").write_text(GROUND)
    main(["score", str(tmp_path)])
    text = capsys.readouterr().out
    assert "2 of 15 surveys scored" in text and "missed" in text and "Not submitted: M2_r2" in text
    assert "belong to no body: M1 1." in text and "edge of the map, left out: M1 1." in text
    saved = json.loads((tmp_path / "scores.json").read_text())
    assert saved["surveys"]["M1"]["bodies"]["prism"]["estimate_m"] == 1300.0 and len(saved["not_submitted"]) == 13


def test_the_readme_example_as_printed(tmp_path):
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    example = readme[readme.index("## Example"):readme.index("## Models")]
    commands, expected = re.findall(r"```\n(.*?)```", example, flags=re.S)
    (tmp_path / "cases/itakpe/data").mkdir(parents=True)
    env = {**os.environ, "PYTHONPATH": str(ROOT / "src"), "MPLBACKEND": "Agg", "PYTHONUTF8": "1"}
    for line in commands.splitlines():
        program, *words = line.split()
        command = ["-m", "camde", *words] if program == "camde" else [str(ROOT / words[0])]
        run = subprocess.run([sys.executable, *command], cwd=tmp_path, env=env, capture_output=True, text=True)
        assert run.returncode == 0, run.stderr
    assert run.stdout.strip() == expected.strip() and "1,370 m" in expected
