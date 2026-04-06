#!/bin/bash
#SBATCH --job-name=hpsc_dem
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=01:00:00
## SBATCH --partition=YOUR_PARTITION

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"

module purge 2>/dev/null || true
# module load gcc/12

make clean && make

mkdir -p results

# Verification + timestep study
./dem_sim --mode freefall --steps 200000 --Lz 20 --out results/freefall.csv
./dem_sim --mode constvel --steps 200000 --Lx 20 --Ly 20 --Lz 20 --out results/constvel.csv
./dem_sim --mode bounce --steps 800000 --Lz 20 --out results/bounce.csv
./dem_sim --mode dtstudy

# Profiling
./dem_sim --mode profile --particles 5000 --steps 400

# Scaling (adjust THREAD_LIST to cpus-per-task)
export PARTICLES="${PARTICLES:-5000}"
export STEPS="${STEPS:-500}"
export REPEATS="${REPEATS:-4}"
export THREAD_LIST="${THREAD_LIST:-1 2 4 8 16 32}"
bash scripts/run_scaling.sh

# Grid vs brute (bonus)
./dem_sim --mode gridbench --particles 5000 --steps 300

# Plots
python3 scripts/plot_verification.py
python3 scripts/plot_scaling.py

echo "Done. Copy results/*.png and CSVs; build whitepaper.tex with IEEEtran."
