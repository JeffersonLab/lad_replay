#!/usr/bin/env python3
"""Cross-check the pulse-integral and amplitude ridge fits of the reference period (lad_edep_fit.py output) bar by bar.

The ratio c_int/c_amp is a pulse-shape property and close to its plane median for every good fit. A bar whose int fit
deviates by more than --tol from the plane median ratio, while its amp fit agrees with the plane, gets the int constant
c_amp * median(c_int/c_amp) instead (g replaced, method "amp*ratio"). Writes a copy of the int csv.

usage: lad_edep_intamp_check.py fit_int.csv fit_amp.csv out_int.csv [--period p5_22698] [--tol 0.2] [--planes 000,100,200]
"""
import argparse
import csv

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("fit_int")
ap.add_argument("fit_amp")
ap.add_argument("out")
ap.add_argument("--period", default="p5_22698")
ap.add_argument("--tol", type=float, default=0.2)
ap.add_argument("--planes", default="000,100,200", help="planes whose ridge fits are used (back planes come from the Delta-t fit)")
a = ap.parse_args()
I = list(csv.DictReader(open(a.fit_int)))
A = {(r["period"], r["plane"], r["paddle"]): r for r in csv.DictReader(open(a.fit_amp))}
f = lambda x: float(x) if x not in ("", "nan", None) else np.nan
for pl in a.planes.split(","):
    rows = [r for r in I if r["period"] == a.period and r["plane"] == pl]
    rat = {r["paddle"]: f(A[(a.period, pl, r["paddle"])]["g"]) / f(r["g"]) for r in rows}   # c_int / c_amp
    med = np.nanmedian(list(rat.values()))
    for r in rows:
        x = rat[r["paddle"]] / med
        if np.isfinite(x) and abs(x - 1) > a.tol:
            ga = f(A[(a.period, pl, r["paddle"])]["g"])
            gnew = ga / med                                   # c_int = c_amp * med  ->  g_int = g_amp / med
            print(f"{pl}-{r['paddle']}: c_int/c_amp {x:.2f} x plane median; int constant {1 / f(r['g']):.3f} -> {1 / gnew:.3f}")
            r["g"], r["method"] = f"{gnew:.6g}", "amp*ratio"
            for k in ("MeV_per_unit", "MeV_per_unit_final", "g_final"):
                if k in r:
                    r[k] = f"{1 / gnew:.6g}" if k.startswith("MeV") else f"{gnew:.6g}"
with open(a.out, "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(I[0].keys()))
    w.writeheader()
    w.writerows(I)
