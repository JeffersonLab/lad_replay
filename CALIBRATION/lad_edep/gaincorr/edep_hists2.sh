#!/bin/bash
# Slurm array for edep_hists2.py: task i processes lines i::N of the run list.
#   sbatch --array=0-49 edep_hists.sh runs_edep.txt 50
#SBATCH --job-name=flash_edep2
#SBATCH --partition=submit
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=03:00:00
#SBATCH --exclude=submit80,submit95,submit96
#SBATCH --output=/ceph/submit/data/user/e/ehingerl/hallc/lad_calib_2026/photon_flash/ana/logs/edep2_%A_%a.out
source /cvmfs/sft.cern.ch/lcg/views/LCG_105/x86_64-el9-gcc11-opt/setup.sh >/dev/null 2>&1
cd /ceph/submit/data/user/e/ehingerl/hallc/lad_calib_2026/photon_flash/ana
python3 edep_hists2.py "$1" "$SLURM_ARRAY_TASK_ID" "$2"
