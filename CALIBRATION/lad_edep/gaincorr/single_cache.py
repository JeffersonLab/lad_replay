"""Cache the per-run single-hit bar-amplitude spectra (all, prompt, side) of out/edep2 in one file, plus the pair gains.
Output: edep200/single.npz  runs (n,), s_all/s_prompt/s_side (n, 55, 400) float32, G_bar (n, 44) from bars_perrun.npz."""
import glob, json
import numpy as np
A = "/ceph/submit/data/user/e/ehingerl/hallc/lad_calib_2026/photon_flash/ana"
fs = sorted(glob.glob(f"{A}/out/edep2/*.npz"))
runs, S = [], {k: [] for k in ("all", "prompt", "side")}
for f in fs:
    z = np.load(f)
    runs.append(json.loads(str(z["scalars"]))["run"])
    for k in S:
        S[k].append(z[f"s_bar_{k}"].astype(np.float32))
runs = np.array(runs); o = np.argsort(runs)
g = np.load(f"{A}/out/edep_sum/bars_perrun.npz")
assert np.array_equal(g["runs"], runs[o])
np.savez(f"{A}/edep200/single.npz", runs=runs[o], G_bar=g["G_bar"], M_bar=g["M_bar"], **{f"s_{k}": np.array(v)[o] for k, v in S.items()})
print(len(runs), "runs")
