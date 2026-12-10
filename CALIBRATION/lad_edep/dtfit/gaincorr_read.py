"""Read the LAD hodoscope gain-drift run-block file (ladhodo_gaincorr_*.param, hcana database mode).

factors(path)  -> (lo, hi, F): run ranges and F[block, paddle 0-10, column] with columns 000 001 100 101 200 REFBAR,
                  the factor LADlib multiplies the energy constants with (E = c f sqrt(top btm)).
lookup(path, runs) -> F[run, 11, 6] for an array of runs (1 outside every block).
"""
import numpy as np

COL = {"000": 0, "001": 1, "100": 2, "101": 3, "200": 4}


def factors(path):
    lo, hi, F, cur = [], [], [], None
    for line in open(path):
        s = line.split(";")[0].strip()
        if not s:
            continue
        if "-" in s and "=" not in s and "." not in s:
            a, b = s.split("-")
            lo.append(int(a)), hi.append(int(b))
            cur = []
            F.append(cur)
            continue
        if "=" in s:
            s = s.split("=", 1)[1]
        cur.extend(float(x) for x in s.split(",") if x.strip())
    return np.array(lo), np.array(hi), np.array(F).reshape(len(F), 11, 6)


def lookup(path, runs):
    lo, hi, F = factors(path)
    runs = np.atleast_1d(runs)
    out = np.ones((len(runs), 11, 6))
    i = np.searchsorted(lo, runs, side="right") - 1
    ok = (i >= 0) & (runs <= hi[np.clip(i, 0, None)])
    out[ok] = F[i[ok]]
    return out
