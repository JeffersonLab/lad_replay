#!/usr/bin/env python3
"""Back-plane Delta-t punch-through fits from the pair ntuples (pairs_ntuple.py), with cuts against the fast-particle
(pion/MIP) blob at Delta-t = 1-3 ns. The ridge finder and fit are lad_edep_back.py's (lad_replay is only read).

Cuts, in units of each bar's MIP peak (Landau MPV of the fast pairs, Delta-t 0.8-2 ns, no cut):
  none
  front K        front-bar ADC > K MIP_front                       (Delta-t independent: applied before the flat
  sum K          ADC_front/MIP_front + ADC_back/MIP_back > K         background subtraction, like any hit selection)
  diag T0 T1 Q1  drop (Delta-t, back ADC) below the line through (T1, Q1 MIP_back) and (T0, 0), for Delta-t < T0
                 (Delta-t dependent: the bins are masked after the flat subtraction, so the sideband stays unbiased)
Cuts combine, e.g. --cut front 2 --cut diag 3 1.5 3.

usage: dtfit.py [--cut NAME ARGS...] [--xlo 1.8] [--scan] [--ext] [--png out.png] [--csv out.csv] [--var int]
                [--gaincorr ladhodo_gaincorr_2026.param]
"""
import argparse
import csv
import glob
import os
import sys

import numpy as np

SW = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # CALIBRATION/lad_edep
NT = "/ceph/submit/data/user/e/ehingerl/hallc/lad_calib_2026/back101/ntP5"
sys.path.insert(0, SW)
import ROOT  # noqa: E402
import lad_edep_back as B  # noqa: E402
import lad_edep_model as M  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

ROOT.gROOT.SetBatch(True)
ROOT.gErrorIgnoreLevel = ROOT.kError
DTB, QB = np.linspace(-4, 12, 161), np.linspace(0, 250, 251)  # lad_edep_histos.C binning
PAIRS = [("001", "000"), ("101", "100")]


def load(var, gaincorr=None):
    """Pairs of all ntuples. With gaincorr (a ladhodo_gaincorr run-block file), both ADCs are multiplied by the run's
    factor for their bar, i.e. put on the gain the file refers to (23701+ for 22698+), as LADlib does with the energy."""
    cols = ["bp", "pad", "dt", f"qb{var[0]}", f"qf{var[0]}"]
    parts = {k: [] for k in cols + ["run"]}
    for fn in sorted(glob.glob(f"{NT}/*.npz")):
        z = np.load(fn)
        for k in cols:
            parts[k].append(z[k])
        parts["run"].append(np.full(len(z["dt"]), int(os.path.basename(fn).split("_")[2])))
    out = {k: np.concatenate(v) for k, v in parts.items()}
    if gaincorr:
        from gaincorr_read import lookup
        ur, inv = np.unique(out["run"], return_inverse=True)
        F = lookup(gaincorr, ur)[inv]                                  # (pairs, 11, 6)
        pad = out["pad"].astype(int) - 1
        cb = out["bp"].astype(int)                                     # 1 = 001, 3 = 101: column of the back plane
        idx = np.arange(len(pad))
        out[f"qb{var[0]}"] = out[f"qb{var[0]}"] * F[idx, pad, cb]
        out[f"qf{var[0]}"] = out[f"qf{var[0]}"] * F[idx, pad, cb - 1]
    return out


def th2(dt, q, name):
    h = ROOT.TH2F(name, "", len(DTB) - 1, DTB, len(QB) - 1, QB)
    h.SetDirectory(0)
    if len(dt):
        h.FillN(len(dt), dt.astype(float), q.astype(float), np.ones(len(dt)))
    return h


def extended_model(kB, tmax=4000.0):
    """DtModel with the range table and the proton grid extended to tmax (MeV), so the fit has no edge at 1.7 ns. The
    model keeps its own tables; lad_edep_model's range table is restored afterwards."""
    saved = (M._T, M._S, M._R)
    M._T = np.concatenate([np.linspace(0.05, 1, 40), np.logspace(0, np.log10(1.25 * tmax), 900)[1:]])
    M._S = M.dedx(M._T)
    M._R = np.concatenate([[0.0], np.cumsum(0.5 * (1 / M._S[1:] + 1 / M._S[:-1]) * np.diff(M._T))])
    M._R += M._T[0] / M._S[0] / 1.75
    ar = np.arange
    np.arange = lambda a, b=None, c=None: ar(82.0, tmax, 1.0) if (a, b) == (82.0, 600.0) else ar(a, b, c) if c else ar(a, b)
    try:
        return B.DtModel(kB)
    finally:
        np.arange = ar
        M._T, M._S, M._R = saved


def scan_start(h, model, g0, xlo, frac=0.12):
    """Starting (g, d): the model curve (+-frac) that collects the most background-subtracted counts."""
    nx, ny = h.GetNbinsX(), h.GetNbinsY()
    z = np.array([[h.GetBinContent(i, j) for j in range(1, ny + 1)] for i in range(1, nx + 1)])
    xc = 0.5 * (DTB[1:] + DTB[:-1])
    yc = 0.5 * (QB[1:] + QB[:-1])
    xs = (xc > xlo) & (xc < 7.5)
    best, gb, db = -np.inf, g0, 0.0
    for d in np.linspace(-0.8, 0.4, 25):
        for g in g0 * np.exp(np.linspace(np.log(0.4), np.log(2.5), 40)):
            m = model(xc[xs], g, d)
            tot = 0.0
            for k, i in enumerate(np.where(xs)[0]):
                if np.isfinite(m[k]) and m[k] > 3:
                    tot += z[i, np.abs(yc - m[k]) < frac * m[k]].sum()
            if tot > best:
                best, gb, db = tot, g, d
    return gb, db


def fit_dt(h, model, g0, d0=0.0, xlo=1.8, cusp_excl=0.25, dfix=None, niter=4, floor=0.02, loss="linear"):
    """lad_edep_back.fit_dt (same defaults) with a configurable lower Delta-t edge, start shift, number of
    ridge/fit iterations, optional fixed shift, relative error floor on the ridge points (the Gaussian peak errors
    range from 1% to more than 100%) and least_squares loss ("soft_l1" down-weights outlying points)."""
    g, d = g0, (d0 if dfix is None else dfix)
    res, pts = None, []
    for _ in range(niter):
        pts = B.ridge(h, model, g, d, xlo, 7.5)
        if len(pts) < 6:
            return None, pts
        P = np.array(pts)
        use = np.abs(P[:, 0] + d - model.dt_cusp) > cusp_excl
        if use.sum() < 5:
            return None, pts
        x, y = P[use, 0], P[use, 1]
        e = np.sqrt(P[use, 2] ** 2 + (floor * y) ** 2)
        if dfix is None:
            r = least_squares(lambda p: np.nan_to_num((model(x, p[0], p[1]) - y) / e, nan=50.0), [g, d],
                              bounds=([0.05 * g0, -1.5], [20 * g0, 1.5]), loss=loss)
            g, d = r.x
        else:
            r = least_squares(lambda p: np.nan_to_num((model(x, p[0], dfix) - y) / e, nan=50.0), [g],
                              bounds=([0.05 * g0], [20 * g0]), loss=loss)
            g = r.x[0]
        npar = 2 if dfix is None else 1
        cov = np.linalg.pinv(r.jac.T @ r.jac) * max(np.sum(r.fun**2) / max(use.sum() - npar, 1), 1.0)
        res = dict(g=g, d=d, chi2=float(np.sum(r.fun**2)) / max(use.sum() - npar, 1), n=int(use.sum()),
                   eg=float(np.sqrt(cov[0, 0])))
    return res, pts


def run(cuts, var="int", xlo=1.8, ext=False, scan=False, dfix=None, niter=4, verbose=True, floor=0.02, loss="linear",
        cusp_excl=0.25, gaincorr=None):
    """Fit every back bar with the given cuts (list of [name, args...]). Returns (rows, plots, model); plots[(plane,
    paddle)] = (cut histogram, ridge points, fit, MIP_back, diagonal masks, histogram without cuts)."""
    global QB
    QB = np.linspace(0, 1000, 251) if var == "amp" else np.linspace(0, 250, 251)
    kB = 0.0126 * M.RHO_PVT
    model = extended_model(kB) if ext else B.DtModel(kB)
    z = load(var, gaincorr)
    qb, qf = z[f"qb{var[0]}"], z[f"qf{var[0]}"]
    ED = f"{SW}/files"
    back = {(r["plane"], int(r["paddle"])): r for r in csv.DictReader(open(f"{ED}/back_v2/back_{var}.csv")) if r["period"] == "p5_22698"}
    front = {(r["plane"], int(r["paddle"])): float(r["g"]) for r in csv.DictReader(open(f"{ED}/fit_v6/fit_{var}.csv"))
             if r["period"] == "p5_22698" and r["g"] not in ("", "nan")}
    rows, plots = [], {}
    for pb, pf in PAIRS:
        for b in range(1, 12):
            # a NaN front ADC (negative pulse integral) is kept unless a cut uses the front bar, which it then fails
            s = (z["bp"] == {"001": 1, "101": 3}[pb]) & (z["pad"] == b) & np.isfinite(qb)
            dt, yb, yf = z["dt"][s], qb[s], qf[s]
            # MIP peaks, no cut (as lad_edep_back.mip)
            hall = B.flat_sub(th2(dt, yb, f"mb{pb}{b}"))
            hall.SetDirectory(0)  # flat_sub clones into the current directory; keep it alive after files close
            mb = B.mip(hall)
            mf = B.mip(B.flat_sub(th2(dt[np.isfinite(yf)], yf[np.isfinite(yf)], f"mf{pb}{b}")))
            keep = np.ones(len(dt), bool)
            masks = []
            for c in cuts:
                if c[0] == "front":
                    keep &= yf > float(c[1]) * mf
                elif c[0] == "sum":
                    keep &= yf / mf + yb / mb > float(c[1])
                elif c[0] == "diag":
                    masks.append(tuple(float(v) for v in c[1:4]))
                elif c[0] != "none":
                    sys.exit(f"unknown cut {c}")
            h = B.flat_sub(th2(dt[keep], yb[keep], f"h{pb}{b}"))
            h.SetDirectory(0)
            xc = 0.5 * (DTB[1:] + DTB[:-1])
            yc = 0.5 * (QB[1:] + QB[:-1])
            for t0, t1, q1 in masks:
                for i, x in enumerate(xc):
                    if x < t0:
                        qcut = q1 * mb * (t0 - x) / (t0 - t1)
                        for j in np.where(yc < qcut)[0]:
                            h.SetBinContent(int(i) + 1, int(j) + 1, 0.0)
            r0 = back[(pb, b)]
            # start as lad_edep_back.py: the MIP-match gain, else the front gain
            g0 = float(r0["g_mip"]) if r0.get("g_mip") not in ("", "nan", None) else (
                float(r0["g_front"]) if r0.get("g_front") not in ("", "nan", None) else 0.5)
            d0 = 0.0
            if scan:
                g0, d0 = scan_start(h, model, g0, xlo)
            r, pts = fit_dt(h, model, g0, d0, xlo, cusp_excl=cusp_excl, dfix=dfix, niter=niter, floor=floor, loss=loss)
            gfr = front.get((pf, b))
            row = dict(plane=pb, paddle=b, mip_front=mf, mip_back=mb, kept=float(keep.mean()),
                       g=r["g"] if r else np.nan, eg=r["eg"] if r else np.nan, d=r["d"] if r else np.nan,
                       chi2ndf=r["chi2"] if r else np.nan, npts=r["n"] if r else 0,
                       g_back_v2=float(r0["g_dt"]) if r0.get("g_dt") not in ("", "nan", None) else np.nan,
                       ridge_over_mip=(gfr / (r["g"] * mf / mb)) if (r and gfr) else np.nan)
            rows.append(row)
            plots[(pb, b)] = (h, pts, r, mb, masks, hall)
            if verbose:
                print(f"{pb}-{b:2d} kept {row['kept']:.2f}  " + (
                    f"1/g {1 / r['g']:.2f} ±{100 * r['eg'] / r['g']:3.0f}%  d {r['d']:+.2f}  chi2/n {r['chi2']:5.1f}  n {r['n']:2d}  "
                    f"(back_v2 1/g {1 / row['g_back_v2']:.2f})  ridge/MIP {row['ridge_over_mip']:.2f}" if r else f"fit failed ({len(pts)} pts)"))
    if verbose:
        ok = [x for x in rows if np.isfinite(x["g"]) and not (x["plane"] == "101" and x["paddle"] == 2)]
        rat = np.array([x["g"] / x["g_back_v2"] for x in ok])
        rm = np.array([x["ridge_over_mip"] for x in ok])
        rm = rm[np.isfinite(rm)]
        print(f"converged {len(ok)}/21 (101-2 left out); g / g(back_v2) median {np.median(rat):.3f} rms {rat.std():.3f}; "
              f"front ridge / MIP match median {np.median(rm):.2f} rms {rm.std():.2f} (n {len(rm)})")
    return rows, plots, model


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cut", nargs="+", action="append", default=[])
    ap.add_argument("--var", default="int", choices=["int", "amp"])
    ap.add_argument("--xlo", type=float, default=1.8)
    ap.add_argument("--scan", action="store_true", help="start from a (g, d) grid scan instead of back_v2's g")
    ap.add_argument("--ext", action="store_true", help="model extended past 600 MeV (no edge at 1.7 ns)")
    ap.add_argument("--dfix", type=float, default=None)
    ap.add_argument("--niter", type=int, default=4)
    ap.add_argument("--floor", type=float, default=0.02, help="relative error floor on the ridge points")
    ap.add_argument("--loss", default="linear", help="least_squares loss, e.g. soft_l1")
    ap.add_argument("--cusp-excl", type=float, default=0.25, help="ridge points within this of the cusp are not fit (ns)")
    ap.add_argument("--gaincorr", default=None, help="ladhodo_gaincorr run-block file: correct both ADCs run by run")
    ap.add_argument("--png", default="")
    ap.add_argument("--csv", default="")
    a = ap.parse_args()
    rows, plots, model = run(a.cut, a.var, a.xlo, a.ext, a.scan, a.dfix, a.niter, floor=a.floor, loss=a.loss, cusp_excl=a.cusp_excl,
                              gaincorr=a.gaincorr)
    if a.csv:
        with open(a.csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    if a.png:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.colors import LogNorm
        for pb, _ in PAIRS:
            fig, axs = plt.subplots(3, 4, figsize=(14, 8.5), sharex=True, sharey=True)
            for b in range(1, 12):
                ax = axs.flat[b - 1]
                h, pts, r, mb, masks, _ = plots[(pb, b)]
                zz = np.array([[h.GetBinContent(i, j) for j in range(1, h.GetNbinsY() + 1)] for i in range(1, h.GetNbinsX() + 1)])
                vmax = zz.max()
                zm = np.ma.masked_where(zz < max(0.01 * vmax, 0.5), zz)
                ax.pcolormesh(DTB, QB, zm.T, norm=LogNorm(vmin=max(0.01 * vmax, 0.5), vmax=vmax), cmap="viridis", rasterized=True)
                for t0, t1, q1 in masks:
                    xx = np.linspace(-1, t0, 50)
                    ax.plot(xx, q1 * mb * (t0 - xx) / (t0 - t1), color="w", lw=1, ls=":")
                if pts:
                    P = np.array(pts)
                    ax.plot(P[:, 0], P[:, 1], "o", ms=3.5, color="#ff8c1a", mec="k", mew=0.5, label="ridge points")
                if r:
                    x = np.linspace(0.5, 9, 400)
                    ax.plot(x, np.nan_to_num(model(x, r["g"], r["d"])), color="C3", lw=1.5, label=r"$\Delta t$ fit")
                txt = f"{pb}-{b}\n" + (f"1/g {1 / r['g']:.2f}, d {r['d']:+.2f}, $\\chi^2$/n {r['chi2']:.1f}" if r else "fit failed")
                ax.text(0.97, 0.95, txt, transform=ax.transAxes, ha="right", va="top", fontsize=7.5,
                        bbox=dict(boxstyle="round", fc="w", ec="0.7", alpha=0.85))
                ax.set_xlim(-1, 9), ax.set_ylim(0, 100 if a.var == "int" else 400)
            axs.flat[11].axis("off")
            hh, ll = axs.flat[0].get_legend_handles_labels()
            axs.flat[11].legend(hh, ll, loc="center")
            axs.flat[11].text(0.5, 0.15, " ".join(" ".join(c) for c in a.cut) or "no cut", ha="center", transform=axs.flat[11].transAxes)
            for ax in axs[-1, :]:
                ax.set_xlabel(r"$t_{back} - t_{front}$ (ns)")
            axs[-1, 3].tick_params(labelbottom=True)
            fig.tight_layout()
            fig.savefig(a.png.replace(".png", f"_{pb}.png"), dpi=70)


if __name__ == "__main__":
    main()
