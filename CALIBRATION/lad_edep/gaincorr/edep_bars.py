"""Per-bar and per-PMT gain drift from out/edep2/<run>.npz (edep_hists2.py), for the appendix of the note.

Bar gain: as edep_scale.py, the self-scaling median M (median inside [0.6 M, 3 M], iterated) of the accidental-subtracted
fast-pair amplitude sqrt(top btm) (fast - 1.2/1.9 x side), per run. This is the combination LADlib's energy uses.

PMT gains: a single PMT's amplitude spectrum is too broad (it depends on where the hit is along the bar) and sits on the
threshold, so the self-scaling median doesn't follow its gain. Instead we take the median of ln(top/btm) of the same
pairs, L. The hit-position spread cancels in it from run to run, and its change is ln(g_top/g_btm). With
D = L - L(23701+):  g_top = g_bar exp(D/2),  g_btm = g_bar exp(-D/2).

Everything is smoothed with a +-5-run running median inside segments that break at the calibration periods and at
101-2's step, and gains are relative to the bar's (PMT's) value in 23701+.

Single hits (all five planes, bar amplitude): the same estimator on (a) every good hit and (b) the prompt photon-flash
window minus 0.5 x its +-1 RF-period sidebands, checked against the pair gain on planes 000-101, to see whether it can
stand in for plane 200, which has no back partner.

Bar names: index = plane * 11 + paddle with paddle 0-10, so index 34 is 101-2.

Outputs in out/edep_sum/:
  bars_perrun.npz   runs, n (pairs per bar); M_bar, S_bar (raw, smoothed amplitude scale); L, SL (raw, smoothed median
                    ln(top/btm)); G_{bar,top,btm} (smoothed gains / 23701+); Q_{all,prompt}, QS_* (single hits, 55 bars)
  bars_summary.csv  per bar and PMT: drift 22698-22729 / 23701+, P3 end / start, levels in P0, P1, P3 vs 23701+,
                    single-hit vs pair agreement
Usage: python3 edep_bars.py [--summary]   (--summary: only redo the summary from bars_perrun.npz)
"""
import glob, json, sys
import numpy as np
import pandas as pd
from edep_scale import scale_med, wmed, BOUND, AB

ANA = "/ceph/submit/data/user/e/ehingerl/hallc/lad_calib_2026/photon_flash/ana"
OUT = f"{ANA}/out/edep_sum"
K = 1.2 / 1.9
LRB = np.arange(-3, 3.0001, 0.02)
PLN = ["000", "001", "100", "101", "200"]
STEPS = {34: [23446, 23471]}          # 101-2: no pairs 23446-23470, higher gain from 23471
DEAD = {34: (23446, 23470)}
SM, REF_LO, NMIN = 5, 23701, 300


def name(b):
    return f"{PLN[b // 11]}-{b % 11 + 1}"


def smooth(runs, M):
    S = np.full_like(M, np.nan)
    for b in range(M.shape[1]):
        cuts = sorted(BOUND + STEPS.get(b, []))
        seg = np.searchsorted(cuts, runs, side="right")
        for s in np.unique(seg):
            ix = np.where(seg == s)[0]
            v = M[ix, b]
            for j in range(len(ix)):
                w = v[max(0, j - SM): j + SM + 1]
                if np.isfinite(w).sum() >= 3:
                    S[ix[j], b] = np.nanmedian(w)
    return S


def lr_med(h):
    h = np.clip(h, 0, None)
    return wmed(h, LRB) if h.sum() >= NMIN else np.nan


def main():
    runs, MB, ML, QA, QP, npair = [], [], [], [], [], []
    for f in sorted(glob.glob(f"{ANA}/out/edep2/*.npz")):
        z = np.load(f)
        runs.append(json.loads(str(z["scalars"]))["run"])
        h = z["p_bar_fast"] - K * z["p_bar_side"]
        MB.append([scale_med(h[b], AB) for b in range(44)])
        npair.append(h.sum(axis=1))
        hl = z["p_lr_fast"] - K * z["p_lr_side"]
        ML.append([lr_med(hl[b]) for b in range(44)])
        QA.append([scale_med(z["s_bar_all"][b], AB) for b in range(55)])
        hp = z["s_bar_prompt"] - 0.5 * z["s_bar_side"]
        QP.append([scale_med(hp[b], AB) for b in range(55)])
    runs = np.array(runs)
    o = np.argsort(runs)
    runs = runs[o]
    res = {"runs": runs, "n": np.array(npair)[o]}
    for key, v in (("M_bar", MB), ("L", ML), ("Q_all", QA), ("Q_prompt", QP)):
        M = np.array(v, float)[o]
        if M.shape[1] == 44:
            for b, (a, e) in DEAD.items():
                M[(runs >= a) & (runs <= e), b] = np.nan
        res[key] = M
    res["S_bar"], res["SL"] = smooth(runs, res["M_bar"]), smooth(runs, res["L"])
    res["QS_all"], res["QS_prompt"] = smooth(runs, res["Q_all"]), smooth(runs, res["Q_prompt"])
    late = runs >= REF_LO
    gb = res["S_bar"] / np.nanmedian(res["M_bar"][late], axis=0)
    D = res["SL"] - np.nanmedian(res["L"][late], axis=0)
    res["G_bar"], res["G_top"], res["G_btm"] = gb, gb * np.exp(D / 2), gb * np.exp(-D / 2)
    np.savez_compressed(f"{OUT}/bars_perrun.npz", **res)
    summarize()


def summarize():
    z = np.load(f"{OUT}/bars_perrun.npz")
    res = {k: z[k] for k in z.files}
    runs = res["runs"]

    def win(M, a, b):
        return np.nanmedian(M[(runs >= a) & (runs <= b)], axis=0)

    rows = []
    for q in ("bar", "top", "btm"):
        G = res[f"G_{q}"]
        ref = win(G, REF_LO, 99999)
        d5 = win(G, 22698, 22729) / ref
        d3 = win(G, 22675, 22694) / win(G, 22556, 22575)
        l0, l1, l3 = (win(G, a, b) / ref for a, b in ((22121, 22374), (22375, 22532), (22556, 22575)))
        for b in range(44):
            rows.append(dict(bar=name(b), idx=b, pmt=q, p5_drift=d5[b], p3_drift=d3[b], p0_level=l0[b],
                             p1_level=l1[b], p3_level=l3[b]))
    sm = pd.DataFrame(rows)
    # single hits vs pairs, P5: drift ratio and run-to-run rms of the ratio of the smoothed, 23701+-normalised gains
    p5 = runs >= 22698
    pr = win(res["M_bar"], 22698, 22729) / win(res["M_bar"], REF_LO, 99999)
    for w in ("all", "prompt"):
        Q = res[f"QS_{w}"] / win(res[f"Q_{w}"], REF_LO, 99999)
        d = (win(res[f"Q_{w}"], 22698, 22729) / win(res[f"Q_{w}"], REF_LO, 99999))
        sm.loc[(sm.pmt == "bar") & (sm.idx < 44), f"single_{w}_drift_ratio"] = d[:44] / pr
        sm.loc[(sm.pmt == "bar") & (sm.idx < 44), f"single_{w}_rms"] = np.nanstd((Q[:, :44] / res["G_bar"])[p5], axis=0)
        for b in range(44, 55):
            rows = dict(bar=name(b), idx=b, pmt="bar", p5_drift=np.nan)
            rows[f"single_{w}_p5_drift"] = d[b]
            if w == "all":
                sm = pd.concat([sm, pd.DataFrame([rows])], ignore_index=True)
            else:
                sm.loc[(sm.idx == b) & (sm.pmt == "bar"), f"single_{w}_p5_drift"] = d[b]
    sm.to_csv(f"{OUT}/bars_summary.csv", index=False, float_format="%.4g")

    b = sm[(sm.pmt == "bar") & (sm.idx < 44)].set_index("bar")
    t = sm[sm.pmt == "top"].set_index("bar")
    m = sm[sm.pmt == "btm"].set_index("bar")
    tab = pd.DataFrame(dict(bar=b.p5_drift, top=t.p5_drift, btm=m.p5_drift, p3=b.p3_drift, p0=b.p0_level,
                            p1=b.p1_level, p3lev=b.p3_level))
    pd.set_option("display.width", 200)
    print("per bar: P5 drift (22698-22729 / 23701+) for bar, top, btm; P3 end/start; levels vs 23701+")
    print(tab.round(2).to_string())
    for c in tab.columns:
        print(f"  {c:6s} 16/50/84%: " + " ".join(f"{v:.2f}" for v in np.nanpercentile(tab[c], [16, 50, 84])))
    tb = np.log(tab.top / tab.btm)
    print(f"  ln(top drift / btm drift): median {np.nanmedian(tb):+.2f}, rms {np.nanstd(tb):.2f}")
    for w in ("all", "prompt"):
        s = b[f"single_{w}_drift_ratio"]
        print(f"single hits {w:6s}: P5 drift / pair drift median {s.median():.3f} (16-84% {s.quantile(.16):.3f}-"
              f"{s.quantile(.84):.3f}), run-to-run rms {b[f'single_{w}_rms'].median():.3f}")
    p2 = sm[sm.idx >= 44].set_index("bar")
    print("plane 200 single-hit P5 drift (all / prompt):")
    print(p2[["single_all_p5_drift", "single_prompt_p5_drift"]].round(2).T.to_string())


if __name__ == "__main__":
    summarize() if "--summary" in sys.argv else main()
