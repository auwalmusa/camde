"""CAMDE-Itakpe metadata: geomagnetic reference, survey specification and truth-file check.

Writes cases/itakpe/camde_itakpe_metadata.json. Reads camde.core (REFERENCE, SURVEY, reference_field) and the five
truth files cases/itakpe/data/m1_truth.json to cases/itakpe/data/m5_truth.json. It imports and runs no model script,
and changes no model output. Every number in the output is provisional until independently checked.

Run, from the repository root:  python -m camde.itakpe.metadata
"""
import hashlib
import json
import platform
from importlib.metadata import version
from pathlib import Path

import numpy as np
import ppigrf.ppigrf as ppigrf_module

from camde import core
from camde.itakpe.paths import CASE, DATA

OUT = Path(CASE) / "camde_itakpe_metadata.json"           # paths relative to the repository root
TRUTH_FILES = [f"{DATA}/m{i}_truth.json" for i in range(1, 6)]
TOLERANCE = 1e-9                     # largest allowed |stored - recomputed|, nT for F, degrees for I and D
# Information-only epoch: midpoint of the 2005 to 2009 NGSA programme (2005.0 to 2010.0), Jimoh et al. 2021
# p. 110; not the Itakpe block's flying date, which neither paper gives.
ACQUISITION_EPOCH = 2007.5
SAMPLING_S = 0.1                     # magnetometer sampling interval, s (Jimoh et al. 2021 p. 110)
SPEED_KMH = (250.0, 290.0)           # aircraft speed, km/h (Jimoh et al. 2021 p. 110)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def field_dict(total, inclination, declination):
    return {"total_nT": float(total), "inclination_deg": float(inclination),
            "declination_deg": float(declination)}


# ---- References: facts checked against the full texts, copied here ----------------
NGSA = "NGSA_specification"
JIMOH = "Jimoh_et_al_2021"
TAWEY = "Tawey_et_al_2020"
NGSA_NOTE = ("Read on 23 Dec 2026. The document covers one survey, dated 07/12/06 to 31/05/07, and does not name the "
             "area surveyed.")
JIMOH_NOTE = ("Jimoh et al. 2021 p. 110 gives its survey values as based on information provided by the NGSA: "
              "it restates the NGSA values and is not an independent source.")
references = {
    NGSA: {"citation": "NGSA, Aeromagnetic Survey Specification document",
           "url": "https://ngsa.gov.ng/wp-content/uploads/2019/10/Aeromagnetic-Survey-Specification-Document.pdf",
           "note": NGSA_NOTE},
    JIMOH: {"citation": "Jimoh, N. L., Udensi, E. E., Adetona, A. A. & Ejepu, J. S. (2021). "
                        "Nigerian Journal of Physics 30(2): 108-116.",
            "page_used": "p. 110",
            "note": JIMOH_NOTE},
    TAWEY: {"citation": "Tawey, M. D. et al. (2020). Journal of Geography, Environment and Earth Science "
                        "International 24(5): 11-29.",
            "doi": "10.9734/JGEESI/2020/v24i530223",
            "page_used": "p. 15"},
}


def src(key, page, states, consistent, note=None):
    entry = {"source": key, "page": page, "states": states, "consistent_with_camde_value": consistent}
    return entry if note is None else {**entry, "note": note}


def ngsa(states):
    return src(NGSA, None, states, True)


# ---- Geomagnetic reference ---------------------------------------------------------------------
epoch = core.REFERENCE["epoch"]
F, INC, DEC = core.reference_field()
F_ACQ, INC_ACQ, DEC_ACQ = core.reference_field(ACQUISITION_EPOCH)
coeff_file = Path(ppigrf_module.shc_fn)

geomagnetic_reference = {
    "site": core.REFERENCE["site"],
    "latitude_deg": core.REFERENCE["latitude_deg"],
    "longitude_deg": core.REFERENCE["longitude_deg"],
    "coordinates_note": "Passed to ppigrf as geodetic latitude and longitude (degrees, north and east positive).",
    "height_km": 0.0,
    "height_note": "Height above the WGS84 ellipsoid (ppigrf convention), taken as ground level at the site.",
    "igrf_model": core.REFERENCE["igrf_model"],
    "epoch_decimal_year": epoch,
    "epoch_iso": core.epoch_to_datetime(epoch).isoformat(),
    "evaluation": "camde.core.reference_field(): ppigrf.igrf at the epoch date, coefficients "
                  "interpolated linearly in time",
    "ppigrf_version": version("ppigrf"),
    "coefficient_file": coeff_file.name,
    "coefficient_file_sha256": sha256(coeff_file),
    "field": field_dict(F, INC, DEC),
    "sign_convention": "Inclination positive downward; declination positive east of geographic north.",
    "height_convention_note": ("The field is evaluated at 0 km above the WGS84 ellipsoid as a modelling "
                               "convention; at the 80 m sensor height F would be about 1.54 nT lower "
                               "(computed 17 Dec 2026)."),
}

field_at_acquisition_epoch = {
    "information_only": True,
    "note": ("Information only: CAMDE uses epoch 2025.0 for every model. Epoch 2007.5 is the midpoint of the "
             "2005 to 2009 NGSA programme (2005.0 to 2010.0), Jimoh et al. 2021 p. 110; not the Itakpe block's "
             "flying date, which neither paper gives. It shows how far the field at the site has moved since "
             "the national surveys."),
    "epoch_decimal_year": ACQUISITION_EPOCH,
    "epoch_iso": core.epoch_to_datetime(ACQUISITION_EPOCH).isoformat(),
    "field": field_dict(F_ACQ, INC_ACQ, DEC_ACQ),
    "camde_2025_minus_acquisition_epoch": field_dict(F - F_ACQ, INC - INC_ACQ, DEC - DEC_ACQ),
}

# ---- Survey specification ----------------------------------------------------------------------
s = core.SURVEY
speed_ms = [v / 3.6 for v in SPEED_KMH]
derived_interval_m = [v * SAMPLING_S for v in speed_ms]
parameters = {
    "line_spacing_m": {
        "value": s["line_spacing_m"], "unit": "m", "meaning": "flight-line spacing",
        "sources": [ngsa("flight line spacing 500 metres"), src(JIMOH, "p. 110", "flight spacing 500 m", True, JIMOH_NOTE),
                    src(TAWEY, "p. 15", "flight lines 500 m apart", True)]},
    "line_azimuth_deg": {
        "value": s["line_azimuth_deg"], "unit": "degrees clockwise from north",
        "meaning": "flight-line direction (NW-SE)",
        "sources": [ngsa("flight line trend 135 degrees"), src(JIMOH, "p. 110", "flight lines NW-SE (135 degrees)", True,
                                            JIMOH_NOTE),
                    src(TAWEY, "p. 15", "flight lines NW-SE", True)]},
    "tie_spacing_m": {
        "value": s["tie_spacing_m"], "unit": "m", "meaning": "tie-line spacing",
        "sources": [ngsa("tie line spacing 5000 metres"), src(JIMOH, "p. 110", "tie lines 5 km apart", True, JIMOH_NOTE),
                    src(TAWEY, "p. 15", "tie lines 2,000 m apart", False)],
        "note": "Sources disagree: see discrepancies."},
    "tie_azimuth_deg": {
        "value": s["tie_azimuth_deg"], "unit": "degrees clockwise from north",
        "meaning": "tie-line direction (NE-SW)",
        "sources": [ngsa("tie line trend 45 degrees"), src(JIMOH, "p. 110", "tie lines NE-SW (45 degrees)", True, JIMOH_NOTE),
                    src(TAWEY, "p. 15", "tie lines NE-SW", True)]},
    "terrain_clearance_m": {
        "value": s["terrain_clearance_m"], "unit": "m",
        "meaning": "sensor height above ground (mean terrain clearance)",
        "sources": [ngsa("sensor mean terrain clearance 80 metres"), src(JIMOH, "p. 110", "sensor mean terrain clearance 80 m", True,
                                            JIMOH_NOTE),
                    src(TAWEY, "p. 15", "terrain clearance 80 m", True)]},
    "sample_interval_m": {
        "value": s["sample_interval_m"], "unit": "m", "meaning": "along-line distance between samples",
        "sources": [ngsa("magnetic data recorded every 0.1 seconds or less, about 7 m"),
                    src(JIMOH, "p. 110", "magnetometer sampling 0.1 s; aircraft speed 250 to 290 km/h", True,
                        JIMOH_NOTE),
                    src(TAWEY, "p. 15", "recording interval 0.1 s (about 7.5 m)", True,
                        "Not equal to 7 m; 7 m and 7.5 m both lie in the 6.9 to 8.1 m range derived below.")],
        "derivation": {
            "sampling_interval_s": SAMPLING_S, "aircraft_speed_km_per_h": list(SPEED_KMH),
            "distance_per_sample_m": derived_interval_m,
            "note": "0.1 s at 250 to 290 km/h is 6.9 to 8.1 m per sample; 7 m lies in that range.",
            "camde_value_in_range": bool(derived_interval_m[0] <= s["sample_interval_m"]
                                         <= derived_interval_m[1])}},
}
assert set(parameters) == set(s), "every SURVEY parameter must be recorded, and nothing else"

acquisition_context = {
    "used_by_camde_models": False,
    "note": "Stated by the sources for the national surveys; recorded for context only.",
    "items": [
        {"item": "contractor and years", "value": "Fugro, 2005 to 2009", "source": JIMOH, "page": "p. 110"},
        {"item": "contractor and year", "value": "Fugro, 2009", "source": TAWEY, "page": "p. 15"},
        {"item": "aircraft speed", "value_km_per_h": list(SPEED_KMH), "source": JIMOH, "page": "p. 110"},
        {"item": "magnetometer sampling interval", "value_s": SAMPLING_S, "source": JIMOH, "page": "p. 110"},
        {"item": "distributed grid cell size", "value_m": 50.0, "source": JIMOH, "page": "p. 110"},
    ],
}

discrepancies = [{
    "parameter": "tie_spacing_m",
    "values": [
        {"source": NGSA, "page": None, "value_m": 5000.0, "note": NGSA_NOTE},
        {"source": JIMOH, "page": "p. 110", "value_m": 5000.0, "note": JIMOH_NOTE},
        {"source": TAWEY, "page": "p. 15", "value_m": 2000.0},
    ],
    "camde_value_m": s["tie_spacing_m"],
    "note": ("Jimoh et al. 2021 restates the NGSA values (p. 110: based on information provided by the NGSA), "
             "so the 5 km figure rests on one primary source (NGSA), contradicted by Tawey et al. 2020 p. 15 "
             "(2,000 m)."),
    "action": "Recorded only. CAMDE uses 5,000 m; the model is not changed.",
}]

coverage_note = ("Neither paper's study sheets cover Itakpe (Jimoh et al. 2021: sheets 163 to 165 and 184 to 186; "
                 "Tawey et al. 2020: sheets 144, 145, 165, 166, 186, 187, 207 and 208; sheet numbers as read on "
                 "17 Dec 2026), so their values describe the national programme, not the "
                 "Itakpe block.")

# ---- Truth files: hash and stored field against reference_field() ------------------------------
recomputed = field_dict(F, INC, DEC)
truth_files, max_f, max_angle = [], 0.0, 0.0
for rel in TRUTH_FILES:
    path = Path(rel)
    stored = json.loads(path.read_text())["field"]
    diff = {k: abs(float(stored[k]) - recomputed[k]) for k in recomputed}
    max_f = max(max_f, diff["total_nT"])
    max_angle = max(max_angle, diff["inclination_deg"], diff["declination_deg"])
    other = {k: stored[k] == core.REFERENCE[k] for k in core.REFERENCE if k in stored}
    truth_files.append({
        "file": rel, "sha256": sha256(path), "bytes": path.stat().st_size,
        "stored_field": {k: stored[k] for k in recomputed},
        "abs_difference": {"total_nT": diff["total_nT"], "inclination_deg": diff["inclination_deg"],
                           "declination_deg": diff["declination_deg"]},
        "stored_reference_keys_equal_REFERENCE": other,
    })

truth_file_check = {
    "compared_with": "camde.core.reference_field() at epoch 2025.0",
    "max_abs_difference_total_nT": max_f,
    "max_abs_difference_angle_deg": max_angle,
    "tolerance": {"total_nT": TOLERANCE, "angle_deg": TOLERANCE},
    "all_within_tolerance": bool(max_f < TOLERANCE and max_angle < TOLERANCE),
    "all_stored_reference_keys_equal": all(all(t["stored_reference_keys_equal_REFERENCE"].values())
                                           for t in truth_files),
}

metadata = {
    "project": "CAMDE",
    "case": "CAMDE-Itakpe",
    "written_by": "src/camde/itakpe/metadata.py",
    "status": "Provisional until independently checked.",
    "coordinate_convention": {
        "system": "local Cartesian, metres: easting, northing, up",
        "ground_m": 0.0,
        "ground_note": "Flat ground at up = 0 m.",
        "sensor_height_above_ground_m": s["terrain_clearance_m"],
        "depth": ("Depths are positive downward. Depth below ground is measured from the ground (up = 0 m); "
                  "depth below sensor is measured from the sensor (up = 80 m), so depth below sensor = "
                  "depth below ground + 80 m."),
        "truth_file_depth_keys": ("Keys ending _below_ground_m or _below_sensor_m say which. Depth keys "
                                  "without that suffix are below ground: m3 basement_depth_upthrown_m and "
                                  "basement_depth_downthrown_m (src/camde/itakpe/m3.py docstring), m4 top_depth_at_centre_m "
                                  "and bottom_depth_m (src/camde/itakpe/m4.py docstring and prism geometry), m5 depth_to_top_m "
                                  "and depth_to_bottom_m (src/camde/itakpe/m5.py docstring and prism geometry)."),
    },
    "geomagnetic_reference": geomagnetic_reference,
    "field_at_acquisition_epoch_information_only": field_at_acquisition_epoch,
    "survey_specification": {
        "values_from": "camde.core.SURVEY",
        "coverage_note": coverage_note,
        "parameters": parameters,
        "discrepancies": discrepancies,
        "acquisition_context": acquisition_context,
    },
    "references": references,
    "truth_files": truth_files,
    "truth_file_check": truth_file_check,
    "software": {"python": platform.python_version(), "numpy": np.__version__, "ppigrf": version("ppigrf")},
}

OUT.write_text(json.dumps(metadata, indent=2) + "\n")

print(f"Wrote {OUT}")
for label, d in ((f"{epoch} ({geomagnetic_reference['epoch_iso']})", geomagnetic_reference["field"]),
                 (f"{ACQUISITION_EPOCH} (information only)", field_at_acquisition_epoch["field"])):
    print(f"Field at {label}: F {d['total_nT']!r} nT, I {d['inclination_deg']!r} deg, "
          f"D {d['declination_deg']!r} deg")
print(f"Truth files: largest |difference| {max_f!r} nT, {max_angle!r} deg; "
      f"within {TOLERANCE}: {truth_file_check['all_within_tolerance']}")
