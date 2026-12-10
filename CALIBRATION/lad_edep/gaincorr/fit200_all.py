"""Same per-bar drift amplitude fit as fit200.py, from the photon-flash skims' single good hits (all, every hit; 1 mV
bins), summed in blocks of 20 runs in 22698+. Quantile-anchored stretch against 23701+ in the window A0-A1 (x s)."""
import numpy as np, warnings, csv, sys
warnings.filterwarnings("ignore")
A0, A1 = float(sys.argv[1]), float(sys.argv[2])
P = np.load("single.npz"); r, G, SA = P["runs"], P["G_bar"], P["s_all"]
Sh_run = np.nanmedian(G, axis=1)
E = np.arange(401.0); QL = np.linspace(0.15, 0.85, 8)
def quant(h, lo, hi, q):
    c = np.concatenate([[0], np.cumsum(np.clip(h, 0, None) + 1e-9)])
    clo, chi = np.interp(lo, E, c), np.interp(hi, E, c)
    return np.interp(clo + q * (chi - clo), c, E)
def gain(h, ref):
    qr = quant(ref, A0, A1, QL); s = 1.0
    for _ in range(40):
        s2 = np.median(quant(h, s * A0, s * A1, QL) / qr)
        if abs(s2 - s) < 1e-5: break
        s = s2
    return s
p5 = np.where(r >= 22698)[0]
blk = np.array_split(p5, len(p5) // 20)
late = r >= 23701
S = np.array([[gain(SA[ix, b].sum(0).astype(float), SA[late, b].sum(0).astype(float)) for b in range(55)] for ix in blk])
x = np.log([np.nanmean(Sh_run[ix]) for ix in blk])
GP = np.array([np.nanmean(G[ix], axis=0) for ix in blk])
def kfit(y):
    m = np.isfinite(y) & np.isfinite(x)
    return np.sum(x[m] * y[m]) / np.sum(x[m] ** 2), np.std(y[m] - np.sum(x[m] * y[m]) / np.sum(x[m] ** 2) * x[m])
PL = ["000", "001", "100", "101", "200"]
out = []
for b in range(55):
    k, res = kfit(np.log(S[:, b]))
    kp = kfit(np.log(GP[:, b]))[0] if b < 44 else np.nan
    out.append(dict(bar=f"{PL[b // 11]}-{b % 11 + 1}", idx=b, k_all=k, rms_all=res, k_pair=kp))
with open(f"fit200_all_{int(A0)}_{int(A1)}.csv", "w", newline="") as f:
    wr = csv.DictWriter(f, fieldnames=list(out[0])); wr.writeheader(); wr.writerows(out)
print(f"A0 {A0} A1 {A1}: {len(blk)} blocks")
for p in range(5):
    o = [q for q in out[p * 11:(p + 1) * 11] if q["idx"] not in (22, 33, 34)]
    ka = np.array([q["k_all"] for q in o]); kp = np.array([q["k_pair"] for q in o]); rm = np.array([q["rms_all"] for q in o])
    print(f"plane {PL[p]}: k_all " + " ".join(f"{a:.2f}" for a in ka) + f"  (resid rms median {np.median(rm):.3f})")
    if p < 4:
        print(f"            k_all/k_pair median {np.median(ka / kp):.2f}, 16-84% {np.percentile(ka/kp,16):.2f}-{np.percentile(ka/kp,84):.2f}")
