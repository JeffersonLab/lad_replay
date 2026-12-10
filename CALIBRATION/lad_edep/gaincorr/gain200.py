"""Plane-200 gain per run (no front-back partner, so no pair measurement), rough: G200[run, paddle] on the run list of
out/edep_sum/bars_perrun.npz, normalized like G_bar (23701+ = 1 in 22698+).

22698+: G200 = Sh(run)^k_b. Sh = median over the 44 pair-measured bars of G_bar (the common drift shape, 23701+ = 1).
  k_b = amplitude of that shape in the bar's single-hit amplitude spectrum (photon-flash skims, every good hit), from the
  tail above threshold: quantile-anchored stretch of 20-run blocks against 23701+ in 60-240 mV (x s), fit ln s = k ln Sh
  (edep200/fit200_all.py 60 240). Validated on 001/101: k/k_pair median 0.96/1.08 (16-84% 0.92-1.26); not usable on
  000/100 (their tails change shape), but plane 200's tail follows the shape with 2% residual rms. Cross-check: the
  proton ridge in 1/beta slices per block (fit200_ridge.py) gives a plane-200 median k of 1.07 (tail: 1.09).
  Estimators on the low-amplitude part (MIP window, all hits near threshold) give k ~ 0.5 for plane 200, whose
  spectra sit close to the threshold; that is the threshold compression seen at 0.8-0.9 on the other front planes.
p0, p1, p3: G200 = median over the 44 bars of G_bar / (its period median): the plane-average drift (the tail estimator
  fails in p3, where 22590 changes the FADC window).
Output: out/edep_sum/plane200_perrun.npz (runs, G200 (n, 11), k (11,)).
"""
import csv
import numpy as np
ANA = "/ceph/submit/data/user/e/ehingerl/hallc/lad_calib_2026/photon_flash/ana"
z = np.load(f"{ANA}/out/edep_sum/bars_perrun.npz")
runs, G = z["runs"], z["G_bar"]
k = np.array([float(r["k_all"]) for r in csv.DictReader(open(f"{ANA}/edep200/fit200_all_60_240.csv"))][44:55])
G200 = np.full((len(runs), 11), np.nan)
p5 = runs >= 22698
Sh = np.nanmedian(G, axis=1)
G200[p5] = Sh[p5, None] ** k[None, :]
for lo, hi in ((0, 22374), (22375, 22532), (22536, 22694)):
    m = (runs >= lo) & (runs <= hi)
    rel = G[m] / np.nanmedian(G[m], axis=0)
    G200[m] = np.nanmedian(rel, axis=1)[:, None]
np.savez(f"{ANA}/out/edep_sum/plane200_perrun.npz", runs=runs, G200=G200, k=k)
print("k (200-1..11):", " ".join(f"{x:.2f}" for x in k))
e = (runs >= 22698) & (runs <= 22729)
print("22698-22729 gain / 23701+:", " ".join(f"{x:.2f}" for x in np.nanmedian(G200[e], axis=0)))
