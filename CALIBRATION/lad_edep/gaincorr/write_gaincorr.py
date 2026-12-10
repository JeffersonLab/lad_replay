"""Write the LAD hodoscope gain-drift correction as an hcana run-block file (ladhodo_gaincorr per run range).

Input: out/edep_sum/bars_perrun.npz (edep_bars.py): G_bar = smoothed bar gain (self-scaling median of the fast
front-back pair amplitude sqrt(top btm)) relative to the bar's 23701+ value, per run, for 44 bars
(index plane * 11 + paddle - 1, planes 000, 001, 100, 101).

Correction: corr(run, bar) = G_ref / G_bar(run), applied by LADlib to the energy constants of the run's edep file
(E = c * corr * sqrt(top btm)). G_ref is the gain the period's constants stand for:
  p5 (22698+)              23701+ (the current 22698+ constants match the end of the run), so corr = 1 there
  p0, p1, p3               the median of G over the period's runs (constants fitted on the whole period)
  p2 (22533-22535), p4 (22695-22697)  1 (three runs each, constants transferred from neighbours)
Plane 200 (no front-back partner) comes from out/edep_sum/plane200_perrun.npz (edep200/gain200.py, rough): in 22698+
the common drift shape to a per-bar power from the single-hit spectrum tail, earlier the plane-average drift; same refs.
Gaps (runs without enough pairs) are filled by linear interpolation in run number inside the period, constant at the
ends; 101-2 is split at its 23471 step (held at the last value before it). Bars without data (100-1, 101-1, REFBAR) get 1.

Output: an hcana database-mode file (must be loaded with the run number). Each block covers one measured run up to
the next one, so runs without photon-flash data (cosmics, lasers) take the factors of the run before; consecutive
blocks with the same factors (to 0.001) are merged. Layout as ladhodo_adcInt2MeV: 11 rows (paddles) x 6 columns
(000, 001, 100, 101, 200, REFBAR). Every value has a decimal point, so no continuation line can read as a run range.

Usage: python3 write_gaincorr.py <output .param>
"""
import sys
from datetime import date
import numpy as np

ANA = "/ceph/submit/data/user/e/ehingerl/hallc/lad_calib_2026/photon_flash/ana"
PERIODS = [("p0", 0, 22374, "median"), ("p1", 22375, 22532, "median"), ("p2", 22533, 22535, None),
           ("p3", 22536, 22694, "median"), ("p4", 22695, 22697, None), ("p5", 22698, 99999, "late")]
STEPS = {34: [23471]}      # 101-2
REF_LO = 23701
NCOL = 6                   # 000 001 100 101 200 REFBAR
PLN = ["000", "001", "100", "101"]


def fill(r, g, cuts):
    """Interpolate g(r) over NaNs inside segments split at cuts; NaN if a segment has no data."""
    out = np.full_like(g, np.nan)
    seg = np.searchsorted(cuts, r, side="right")
    for s in np.unique(seg):
        k = seg == s
        ok = k & np.isfinite(g)
        if ok.sum() >= 1:
            out[k] = np.interp(r[k], r[ok], g[ok])
    return out


def main(path):
    z = np.load(f"{ANA}/out/edep_sum/bars_perrun.npz")
    runs, G = z["runs"], z["G_bar"]
    z2 = np.load(f"{ANA}/out/edep_sum/plane200_perrun.npz")
    assert np.array_equal(z2["runs"], runs)
    G = np.concatenate([G, z2["G200"]], axis=1)      # bars 0-54: planes 000 001 100 101 200
    NB = G.shape[1]
    blocks = []                                    # (first, last, corr[66])
    stats = {}
    for per, lo, hi, ref in PERIODS:
        k = (runs >= lo) & (runs <= hi)
        r = runs[k]
        C = np.ones((len(r), NB))
        if ref is not None and len(r):
            for b in range(NB):
                g = G[k, b]
                if np.isfinite(g).sum() < 3:
                    continue
                gf = fill(r, g, STEPS.get(b, []))
                if np.isnan(gf).any():           # a segment without data: interpolate over the period
                    gf = np.where(np.isnan(gf), fill(r, g, []), gf)
                gref = np.nanmedian(G[runs >= REF_LO, b]) if ref == "late" else np.nanmedian(g)
                C[:, b] = gref / gf
        stats[per] = (len(r), np.nanpercentile(C if len(r) else np.ones(1), [0, 16, 50, 84, 100]))
        starts = [lo] + list(r[1:]) if len(r) else [lo]
        ends = list(r[1:] - 1) + [hi] if len(r) else [hi]
        rows = C if len(r) else np.ones((1, NB))
        for a, e, c in zip(starts, ends, rows):
            v = np.ones(11 * NCOL)
            for b in range(NB):
                v[(b % 11) * NCOL + b // 11] = c[b]
            v = np.round(v, 3)
            if blocks and blocks[-1][1] == a - 1 and np.array_equal(blocks[-1][2], v):
                blocks[-1] = (blocks[-1][0], e, v)
            else:
                blocks.append((a, e, v))

    with open(path, "w") as f:
        f.write(f"""; LAD hodoscope PMT gain-drift correction, per run range (written {date.today()} by
; lad_calib_2026/photon_flash/ana/write_gaincorr.py from out/edep_sum/bars_perrun.npz).
; hcana database mode: load with the run number, gHcParms->Load(file, RunNumber).
; ladhodo_gaincorr multiplies ladhodo_adcInt2MeV and ladhodo_adcAmp2MeV of the run's edep file (not the raw ADC).
; Gain = self-scaling median of the fast front-back pair amplitude sqrt(top btm), smoothed over +-5 runs.
; corr = G_ref / G(run): G_ref = 23701+ for 22698+ (the p5 constants match the end of the run), the period median for
; p0, p1, p3; 1 for p2 and p4. REFBAR, 100-1 and 101-1 are not measured: 1.
; Plane 200 has no front-back partner and is rough (edep200/gain200.py): in 22698+ the common drift shape to a per-bar
; power from the tail of its single-hit spectrum, in p0, p1, p3 the plane-average drift of the other four planes.
;           000      001      100      101      200   REFBAR
""")
        for a, e, v in blocks:
            f.write(f"{a}-{e}\n")
            for p in range(11):
                vals = ", ".join(f"{x:6.3f}" for x in v[p * NCOL:(p + 1) * NCOL])
                f.write(("lladhodo_gaincorr = " if p == 0 else " " * 20) + vals + "\n")
    print(f"{len(blocks)} blocks -> {path}")
    for per, (n, q) in stats.items():
        print(f"  {per}: {n:4d} runs; corr min/16/50/84/max " + " ".join(f"{x:.3f}" for x in q))


if __name__ == "__main__":
    main(sys.argv[1])
