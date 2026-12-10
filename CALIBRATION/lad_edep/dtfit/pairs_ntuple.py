#!/usr/bin/env python3
"""Per-pair ntuple of same-paddle front-back pairs (000/001, 100/101), for playing with the back-plane Delta-t fit.

Hits are rebuilt from the per-PMT Good arrays exactly as lad_replay/CALIBRATION/lad_hodo_calib/lad_pair_histos.py
does (set 1 of the params file, |dt| < 10 ns, |dy| < 20 cm). For every pair it stores the back plane (1 = 001,
3 = 101), paddle (1-11), dt = t_back - t_front, sqrt(Q_top Q_btm) and sqrt(A_top A_btm) of both bars, y of both bars,
and the front-bar time relative to the vertex: tfv = t_front - t_vertex_RFcorr - z/c (SHMS reference, else HMS; NaN
without a vertex in |z| < 20 cm), with spec (0 SHMS, 1 HMS) and the vertex-to-hit path Lf (cm), so that
1/beta_front = (tfv + offset[spec]) c / Lf.

usage: pairs_ntuple.py replay.root params.txt out.npz
"""
import sys

import numpy as np
import uproot

fn, parf, out = sys.argv[1], sys.argv[2], sys.argv[3]
SET = 1
PL = ["000", "001", "100", "101"]
ZPOS = {"000": 618.8125006, "100": 526.1277344}
THETA = {"000": 2.612452591, "100": 2.212325822}
C = 29.9792458
par, thr = {}, {}
for l in open(parf):
    w = l.split()
    if w[1] == "thr":
        thr[int(w[0])] = float(w[2])
        continue
    par[(int(w[0]), w[1], w[2], int(w[3]))] = tuple(float(x) for x in w[4:9])  # c2 c3 cab lco vel
KS = ["GoodTopTdcTimeUnCorr", "GoodBtmTdcTimeUnCorr", "GoodTopAdcPulseAmp", "GoodBtmAdcPulseAmp", "GoodTopAdcPulseInt",
      "GoodBtmAdcPulseInt"]
EV = [f"{s}.{x}" for s in "PH" for x in ["ladkin.t_vertex_RFcorr", "react.ok", "react.z"]]
t = uproot.open(fn)["T"]
a = t.arrays([f"P.ladhod.{pl}.{k}" for pl in PL for k in KS] + EV, library="np")


def arr(pl, k):
    return np.stack([np.pad(np.asarray(e, float), (0, 11 - len(e)), constant_values=1e30)[:11] for e in a[f"P.ladhod.{pl}.{k}"]])


T = {pl: {k: arr(pl, k) for k in KS} for pl in PL}


def hit(pl):
    tt, tb = T[pl]["GoodTopTdcTimeUnCorr"], T[pl]["GoodBtmTdcTimeUnCorr"]
    at, ab = T[pl]["GoodTopAdcPulseAmp"], T[pl]["GoodBtmAdcPulseAmp"]
    ok = (np.abs(tt) < 1e8) & (np.abs(tb) < 1e8) & (at > 0) & (ab > 0) & (at < 1e8) & (ab < 1e8)
    th, y = np.full(tt.shape, np.nan), np.full(tt.shape, np.nan)
    for b in range(11):
        c2t, c3t, cab, lco, vel = par[(SET, pl, "Top", b + 1)]
        c2b, c3b = par[(SET, pl, "Btm", b + 1)][:2]
        tw = lambda A, c2, c3: c3 * ((A / thr[SET]) ** -c2 - (200 / thr[SET]) ** -c2)
        with np.errstate(all="ignore"):
            ct = tt[:, b] - tw(at[:, b], c2t, c3t) + lco
            cb = tb[:, b] - tw(ab[:, b], c2b, c3b) - 2 * cab + lco
        th[:, b] = np.where(ok[:, b], 0.5 * (ct + cb), np.nan)
        y[:, b] = np.where(ok[:, b], 0.5 * (cb - ct) * vel, np.nan)
    return th, y, ok


# vertex time at the hit's frame: SHMS reference if it has a vertex in |z| < 20 cm, else HMS
tv = np.full(len(a["P.react.z"]), np.nan)
zz = np.full_like(tv, np.nan)
spec = np.full_like(tv, -1.0)
for i, s in enumerate("HP"):  # P last, so it wins
    t0, ok, z = a[f"{s}.ladkin.t_vertex_RFcorr"], a[f"{s}.react.ok"], a[f"{s}.react.z"]
    m = (np.abs(t0) < 1e8) & (ok != 0) & (np.abs(z) < 20)
    tv, zz, spec = np.where(m, t0, tv), np.where(m, z, zz), np.where(m, 1 - i, spec)
H = {pl: hit(pl) for pl in PL}
cols = {k: [] for k in ["bp", "pad", "dt", "qbi", "qfi", "qba", "qfa", "yb", "yf", "tfv", "Lf", "spec"]}
for f_, b_ in [("000", "001"), ("100", "101")]:
    tf, yf, okf = H[f_]
    tb_, yb, okb = H[b_]
    c, s_ = np.cos(THETA[f_]), np.sin(THETA[f_])
    for b in range(11):
        with np.errstate(invalid="ignore"):
            m = okf[:, b] & okb[:, b] & (np.abs(tb_[:, b] - tf[:, b]) < 10) & (np.abs(yb[:, b] - yf[:, b]) < 20)
        n = int(m.sum())
        x0 = 110.0 - 22.0 * b
        X, Zf = x0 * c + ZPOS[f_] * s_, -x0 * s_ + ZPOS[f_] * c - np.nan_to_num(zz[m])
        q = lambda pl, k: np.sqrt(T[pl][f"GoodTop{k}"][m, b] * T[pl][f"GoodBtm{k}"][m, b])
        with np.errstate(invalid="ignore"):
            vals = dict(bp=np.full(n, int(b_[0]) * 2 + 1), pad=np.full(n, b + 1), dt=tb_[m, b] - tf[m, b],
                        qbi=q(b_, "AdcPulseInt"), qfi=q(f_, "AdcPulseInt"), qba=q(b_, "AdcPulseAmp"), qfa=q(f_, "AdcPulseAmp"),
                        yb=yb[m, b], yf=yf[m, b], tfv=tf[m, b] - tv[m] - zz[m] / C, Lf=np.sqrt(X**2 + yf[m, b] ** 2 + Zf**2),
                        spec=spec[m])
        for k, v in vals.items():
            cols[k].append(np.asarray(v, np.float32))
np.savez_compressed(out, **{k: np.concatenate(v) for k, v in cols.items()})
print("wrote", out, len(np.concatenate(cols["dt"])), "pairs from", len(tv), "events")
