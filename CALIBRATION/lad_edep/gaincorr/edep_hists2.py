"""Per-run, per-PMT MIP histograms for the gain-drift appendix (extends edep_hists.py).

Same skims and pair selection as edep_hists.py (hits_P, plus hits_H for events not in hits_P; same-paddle front-back
pairs 000-001 and 100-101, dt = tavg_back - tavg_front, fast 0.8-2.0 ns, flat sideband 8.0-9.9 ns), but the pulse
amplitude is histogrammed per PMT as well as for the bar (sqrt(atop * abtm), what LADlib's energy uses).
Also single hits of all five planes (good hits, sel bit 0), to look for a gain measure that covers plane 200:
  all     every good hit
  prompt  RF-corrected tof - L/c within +-1.0 ns of NOM (0.3 ns; 3.7 ns before 22536, where the photon flash sits late)
  side    the same window one RF period earlier and later (sum of both; subtract 0.5 x side)

out/edep2/<run>.npz (float32), amplitude bins AB (1 mV):
  p_{top,btm,bar}_{fast,side}        (44, nb)  pairs, bars plane * 11 + paddle (planes 000, 001, 100, 101; paddle 0-10,
                                               i.e. bar names 000-1 ... 101-11)
  p_lr_{fast,side}                   (44, nl)  pairs, ln(atop / abtm) in LRB bins: the top/bottom gain ratio (the hit
                                               position spread cancels in its median, run to run)
  s_{top,btm,bar}_{all,prompt,side}  (55, nb)  single hits, planes 000, 001, 100, 101, 200
  scalars (JSON)                     run, nseg, npairs, nhits
Usage: python3 edep_hists2.py <runlist> <task> <ntasks>
"""
import glob, json, os, sys
import numpy as np
import pandas as pd
import uproot

SK = "/ceph/submit/data/user/e/ehingerl/hallc/lad_calib_2026/photon_flash/farm/skims"
OUT = "/ceph/submit/data/user/e/ehingerl/hallc/lad_calib_2026/photon_flash/ana/out/edep2"
AB = np.arange(0, 400.001, 1.0)
LRB = np.arange(-3, 3.0001, 0.02)
FAST, SIDE = (0.8, 2.0), (8.0, 9.9)
T, HW = 4.00801, 1.0
BR = ["evnum", "plane", "paddle", "sel", "tof", "tavg", "atop", "abtm"]
BARS44, BARS55 = np.arange(-0.5, 44), np.arange(-0.5, 55)


def load(f):
    t = uproot.open(f)["hits"]
    if t.num_entries == 0:
        return None
    a = t.arrays(BR, library="np")
    tof = np.stack(a["tof"]) if a["tof"].dtype == object else a["tof"]
    a["x"] = tof[:, 1]
    del a["tof"]
    return pd.DataFrame(a)


def amps(d, s=""):
    at, ab = d[f"atop{s}"].to_numpy(), d[f"abtm{s}"].to_numpy()
    ok = (at > 0) & (ab > 0)
    return ok, {"top": at, "btm": ab, "bar": np.sqrt(np.clip(at, 0, None) * np.clip(ab, 0, None))}


def one_run(r):
    out = {f"p_{q}_{w}": np.zeros((44, len(AB) - 1)) for q in ("top", "btm", "bar") for w in ("fast", "side")}
    out.update({f"p_lr_{w}": np.zeros((44, len(LRB) - 1)) for w in ("fast", "side")})
    out.update({f"s_{q}_{w}": np.zeros((55, len(AB) - 1)) for q in ("top", "btm", "bar") for w in ("all", "prompt", "side")})
    nom = 3.7 if r < 22536 else 0.3
    segs = sorted(int(os.path.basename(f).split("_")[-1][:-5]) for f in glob.glob(f"{SK}/hits_P_{r}_*.root"))
    sc = {"run": r, "nseg": len(segs), "npairs": 0, "nhits": 0}
    for s in segs:
        dp, dh = load(f"{SK}/hits_P_{r}_{s}.root"), load(f"{SK}/hits_H_{r}_{s}.root")
        if dp is not None and dh is not None:
            dh = dh[~dh.evnum.isin(dp.evnum.unique())]
        parts = [x for x in (dp, dh) if x is not None]
        if not parts:
            continue
        d = pd.concat(parts)
        if d.empty:
            continue
        d = d.drop_duplicates(["evnum", "plane", "paddle"])
        # single hits, all planes
        g = d[(d.sel & 1) == 1]
        sc["nhits"] += len(g)
        bar = (g.plane * 11 + g.paddle).to_numpy()
        x = g.x.to_numpy()
        ok, A = amps(g)
        wins = {"all": np.ones(len(g), bool), "prompt": np.abs(x - nom) < HW,
                "side": (np.abs(x - nom - T) < HW) | (np.abs(x - nom + T) < HW)}
        for w, k in wins.items():
            k = k & ok
            for q, v in A.items():
                out[f"s_{q}_{w}"] += np.histogram2d(bar[k], v[k], [BARS55, AB])[0]
        # front-back pairs, planes 0-3
        d = d[d.plane < 4]
        fr = d[d.plane.isin([0, 2])]
        bk = d[d.plane.isin([1, 3])].assign(plane=lambda z: z.plane - 1)
        m = fr.merge(bk, on=["evnum", "plane", "paddle"], suffixes=("_f", "_b"))
        m = m[(np.abs(m.tavg_f) < 1e9) & (np.abs(m.tavg_b) < 1e9)]
        dt = (m.tavg_b - m.tavg_f).to_numpy()
        pl, pd_ = m.plane.to_numpy(), m.paddle.to_numpy()
        sc["npairs"] += len(m)
        for w, (lo, hi) in (("fast", FAST), ("side", SIDE)):
            k = (dt >= lo) & (dt < hi)
            for side, off in (("_f", 0), ("_b", 1)):
                b = (pl + off) * 11 + pd_
                ok, A = amps(m, side)
                kk = k & ok
                for q, v in A.items():
                    out[f"p_{q}_{w}"] += np.histogram2d(b[kk], v[kk], [BARS44, AB])[0]
                out[f"p_lr_{w}"] += np.histogram2d(b[kk], np.log(A["top"][kk] / A["btm"][kk]), [BARS44, LRB])[0]
    np.savez_compressed(f"{OUT}/{r}.npz", scalars=json.dumps(sc), **{k: v.astype(np.float32) for k, v in out.items()})
    print(json.dumps(sc), flush=True)


if __name__ == "__main__":
    runs = [int(l.split()[0]) for l in open(sys.argv[1]) if l.strip()]
    task, ntask = int(sys.argv[2]), int(sys.argv[3])
    os.makedirs(OUT, exist_ok=True)
    for r in runs[task::ntask]:
        one_run(r)
