"""Estimate depths on model M1 with Euler deconvolution, and save them in the form that "camde score" reads.

    camde survey M1            writes surveys/M1.csv
    python examples/euler.py   writes my_method/M1.csv
    camde score my_method      compares the depths with the truth

To test your own method, replace the two lines under "Estimate the depths".
"""
import os

import numpy as np
import verde as vd

from camde import baselines, gridding

# The survey: easting, northing and magnetic anomaly along the flight lines
survey = np.loadtxt("surveys/M1.csv", delimiter=",", skiprows=1)
easting, northing, anomaly = survey[:, 2], survey[:, 3], survey[:, 5]

# Put it on a grid of 125 m cells
e, n = vd.grid_coordinates((-10_000, 10_000, -10_000, 10_000), spacing=125)
fields = gridding.realistic_fields(gridding.grid_survey(easting, northing, anomaly, e, n))

# Estimate the depths: structural index 2, windows of 2.5 km that overlap by half
solutions = baselines.windowed_euler(fields, e, n, np.full_like(e, 80.0), si=2,
                                     window=20, step=10, spacing=125, inner=7_500)

# Save one row per solution, in a file named after the survey
os.makedirs("my_method", exist_ok=True)
np.savetxt("my_method/M1.csv", solutions, delimiter=",", comments="",
           header="easting_m,northing_m,depth_below_ground_m")
