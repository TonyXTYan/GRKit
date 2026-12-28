#!/usr/bin/env python3
"""The detectors' own software on the same questions as crates/grkit-waves: writes oracle/waves_reference.csv.

    python3 -m pip install lalsuite numpy && python3 oracle/waves_reference.py

It is not needed for the tests, which read the file. Rows: kind, name, then numbers.
  place      detector, corner x y z (m), arm 1 x y z, arm 2 x y z
  gmst       GPS time, Julian date, Greenwich mean sidereal time (rad, 0 to 2 pi)
  response   detector, right ascension, declination, psi, gmst (rad), F+, Fx, delay from the middle of the Earth (s)
  noise      curve, frequency (Hz), sqrt(S) (1/sqrt(Hz))
"""
import csv
import math
import pathlib
import random

import lal
import lalsimulation as ls

NAMES = {"Hanford": "H1", "Livingston": "L1", "Virgo": "V1", "KAGRA": "K1"}
rows = []
found = {name: lal.cached_detector_by_prefix[p] for name, p in NAMES.items()}
for name, d in found.items():
    f = d.frDetector
    lat, lon = f.vertexLatitudeRadians, f.vertexLongitudeRadians
    east = (-math.sin(lon), math.cos(lon), 0.0)
    north = (-math.sin(lat) * math.cos(lon), -math.sin(lat) * math.sin(lon), math.cos(lat))
    up = (math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat))
    arms = []
    for az, alt in ((f.xArmAzimuthRadians, f.xArmAltitudeRadians), (f.yArmAzimuthRadians, f.yArmAltitudeRadians)):
        arms += [math.cos(alt) * (math.sin(az) * e + math.cos(az) * n) + math.sin(alt) * u for e, n, u in zip(east, north, up)]
    rows.append(["place", name, *map(float, d.location), *arms])
for gps in (1126259462.0, 1186741861.5, 0.0, 1000000000.25):
    day = lal.ConvertCivilTimeToJD(lal.GPSToUTC(int(gps))) + gps % 1 / 86400
    rows.append(["gmst", "-", gps, day, lal.GreenwichMeanSiderealTime(gps) % (2 * math.pi)])
random.seed(5)
for name, d in found.items():
    for _ in range(12):
        ra, dec, psi, gmst = random.uniform(0, 6.283), math.asin(random.uniform(-1, 1)), random.uniform(0, 3.14), random.uniform(0, 6.283)
        p, c = lal.ComputeDetAMResponse(d.response, ra, dec, psi, gmst)
        # the delay by the software's own formula, at a time whose sidereal time is gmst: turn the right ascension instead
        gps = lal.LIGOTimeGPS(1126259462)
        ra2 = ra - gmst + lal.GreenwichMeanSiderealTime(gps)
        rows.append(["response", name, ra, dec, psi, gmst, p, c, lal.TimeDelayFromEarthCenter(d.location, ra2, dec, gps)])
for name, curve in (("Ligo", ls.SimNoisePSDaLIGOZeroDetHighPower), ("Virgo", ls.SimNoisePSDAdvVirgo), ("Kagra", ls.SimNoisePSDKAGRA)):
    for f in (10.0, 20.0, 35.0, 60.0, 100.0, 200.0, 400.0, 700.0, 1000.0, 2000.0):
        rows.append(["noise", name, f, math.sqrt(curve(f))])
out = pathlib.Path(__file__).with_name("waves_reference.csv")
with out.open("w", newline="") as file:
    csv.writer(file, lineterminator="\n").writerows([[v if isinstance(v, str) else repr(float(v)) for v in r] for r in rows])
print(len(rows), "rows, lalsuite", lal.__version__)
