#!/usr/bin/env python3
"""Flatten a ladhodo_gaincorr run-block param file (hcana database mode) for lad_edep_histos.C's gain argument.

Output lines: run_lo run_hi f[66], f in the param's order (11 paddles x 6 columns 000 001 100 101 200 REFBAR).
usage: lad_edep_gaincorr_txt.py ladhodo_gaincorr_2026.param out.txt
"""
import sys


def blocks(path):
    out, cur = [], None
    for line in open(path):
        s = line.split(";")[0].strip()
        if not s:
            continue
        if "-" in s and "=" not in s and "." not in s:
            lo, hi = s.split("-")
            cur = [int(lo), int(hi), []]
            out.append(cur)
            continue
        if "=" in s:
            s = s.split("=", 1)[1]
        cur[2].extend(float(x) for x in s.split(",") if x.strip())
    return out


if __name__ == "__main__":
    b = blocks(sys.argv[1])
    with open(sys.argv[2], "w") as f:
        f.write(f"# from {sys.argv[1]}: run_lo run_hi f[66] (paddle-major, columns 000 001 100 101 200 REFBAR)\n")
        for lo, hi, v in b:
            assert len(v) == 66, (lo, hi, len(v))
            f.write(f"{lo} {hi} " + " ".join(f"{x:.3f}" for x in v) + "\n")
    print(len(b), "blocks ->", sys.argv[2])
