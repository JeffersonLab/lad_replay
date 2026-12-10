# LAD hodoscope PMT gain-drift correction (`ladhodo_gaincorr`)

The PMT gains drift within each HV period (in 22698+ they fall by about a factor 1.6 by the end of the run, bar
dependent; 101-2 steps up at 23471). LADlib multiplies the period's energy constants by one factor per bar and run,
`ladhodo_gaincorr`, read from `PARAM/LAD/HODO/ladhodo_gaincorr_2026.param`. That file is in hcana database mode
(run-range blocks), so the replay scripts load it with the run number:
`gHcParms->Load(gHcParms->GetString("g_ctp_lad_hodo_gaincorr_filename"), RunNumber)`.
Only the energy is corrected; the raw amplitudes used by the time-walk correction are not touched.

`f = G_ref / G(run)`: G_ref is the gain the period's constants refer to (23701+ for 22698+, the period median for
the earlier periods, 1 for the three-run periods 22533-22535 and 22695-22697).

## Scripts

These ran on subMIT on the photon-flash skims (`lad_calib_2026/photon_flash/farm/skims`, one per run); the paths at
the top of each script point there.

| Script | What it does |
|---|---|
| `edep_hists2.py` (+ `edep_hists2.sh`, Slurm array) | per run: amplitude spectra of fast same-paddle front-back pairs (000-001, 100-101, dt 0.8-2 ns minus the 8-9.9 ns sideband) per bar and PMT, and single-hit spectra of all five planes |
| `edep_bars.py` | bar gain per run: self-scaling median of the pair amplitude sqrt(top btm), smoothed with an 11-run running median inside each HV period (keeps steps), normalized to 23701+ -> `bars_perrun.npz` |
| `single_cache.py`, `fit200_all.py 60 240` | plane 200 (no back partner): drift amplitude k per bar from the tail (60-240 mV) of its single-hit spectrum, ln s = k ln S with S the median pair drift of the other 44 bars |
| `gain200.py` | plane-200 gain per run: S^k in 22698+, the plane-average drift of the other planes before |
| `write_gaincorr.py <out.param>` | writes the run-block param file |

Plane 200 is rougher than the other planes (about 10% per bar on k); see the LAD hodoscope calibration note,
appendix "Gain drift per bar and PMT".

## Energy calibration on corrected data

`lad_edep_histos.C` takes the gain table as an optional last argument (flattened with `lad_edep_gaincorr_txt.py`),
so the ridge and MIP histograms are filled with corrected ADCs:

```
python3 lad_edep_gaincorr_txt.py ../../PARAM/LAD/HODO/ladhodo_gaincorr_2026.param files/gaincorr_2026.txt
root -l -b -q 'lad_edep_histos.C+("files.dat","out.root",4,"files/exclude_100_1_top.txt",0.,1.03,"files/gaincorr_2026.txt")'
```

The 2026-12 constants (`ladhodo_edep_2026_p*.param`) were made this way: `lad_edep_fit.py` (ridge, front planes and
200), `lad_edep_intamp_check.py` (int constants of 000-2, 000-3, 000-11 from amp x the plane int/amp ratio), back
planes from the Delta-t punch-through fit on gain-corrected pairs, `lad_edep_transfer.py --back-method dt` (other
periods by the MIP peak), `lad_edep_param.py --max-dev 1.0`.

Known limitation: in 22536-22589 (before the FADC window change at 22590) the pair method has almost no data, so those
runs take the factors of the first runs after 22590; several bars change at 22590 (101-2, 100-2, 100-6, 100-9,
101-6).

The back-plane Delta-t fit is `../dtfit/dtfit.py` on per-pair ntuples (`../dtfit/pairs_ntuple.py`, one per replay file),
run as
`dtfit.py --cut front 1.25 --xlo 2.4 --ext --scan --floor 0.05 --loss soft_l1 --cusp-excl 0 --var int --gaincorr ../../../PARAM/LAD/HODO/ladhodo_gaincorr_2026.param --csv back_int.csv`
(the ntuple directory `NT` at the top of `dtfit.py` points to the subMIT copy; the start values come from
`files/back_v2/back_*.csv` and `files/fit_v6/fit_*.csv`, intermediate outputs kept on subMIT, not in the repo). Its g column goes into the `g_dt`
column of the back csv that `lad_edep_transfer.py` reads.
