# HPSC 2026 — Assignment 1 (3D DEM + OpenMP)

This repository matches **Assignment 1 (2026)** by G. Bhutani: a **3D translational DEM** for spheres in a box (spring–dashpot contacts, semi-implicit Euler), **verification**, **profiling**, **OpenMP** parallelisation, **performance analysis**, and an **IEEE-format white paper** (4–6 pages). **Source code must be on GitHub** with the link in the PDF report.

## What to run on the supercomputer

```bash
module load gcc   # if needed
make
mkdir -p results

# Verification tests + CSVs (use larger box so plots span seconds)
./dem_sim --mode freefall --steps 200000 --Lz 20 --out results/freefall.csv
./dem_sim --mode constvel --steps 200000 --Lx 20 --Ly 20 --Lz 20 --out results/constvel.csv
./dem_sim --mode bounce   --steps 800000 --Lz 20 --out results/bounce.csv
./dem_sim --mode dtstudy

# Profiling (serial, mean time per stage)
./dem_sim --mode profile --particles 5000 --steps 400

# Strong scaling (set thread list to your node)
export THREAD_LIST="1 2 4 8 16 32"
export PARTICLES=5000 STEPS=500 REPEATS=4
bash scripts/run_scaling.sh

# Bonus: grid vs brute-force neighbour search
./dem_sim --mode gridbench --particles 5000 --steps 300

# Parallel vs serial sanity check
./dem_sim --mode verify --particles 200 --steps 100

# Figures (matplotlib)
pip install -r requirements.txt
python3 scripts/plot_verification.py
python3 scripts/plot_scaling.py
```

Or submit everything: `sbatch job.slurm` (edit partition and time).

## Plots on your laptop

Use **cluster** CSVs for scaling if you have them; matplotlib only:

```powershell
cd "C:\Users\gvish\Downloads\asssign HPSC"
pip install matplotlib
python scripts\plot_verification.py
python scripts\plot_scaling.py
```

**Pull `results/` from the cluster (Windows PowerShell):**

```powershell
scp -r b23440@10.8.1.19:~/asssign\ HPSC/results "C:\Users\gvish\Downloads\cluster_results"
```

(Do not run that `scp` line *on* the Linux cluster—that caused your earlier error.)

## LaTeX

- Use **`whitepaper.tex`** with the official **IEEE conference LaTeX template** (`IEEEtran.cls` from [IEEE templates](https://www.ieee.org/conferences/publishing/templates.html)) or the same template on Overleaf.
- Target **4–6 pages** as required.
- Put your real **GitHub** URL in the abstract (replace `YOUR_USERNAME/YOUR_REPO`).

## Project layout

| Path | Description |
|------|-------------|
| `src/main.cpp` | CLI modes: tests, profile, benchmark, verify, gridbench, dtstudy |
| `src/dem.cpp` | Physics, serial timestep, OpenMP timestep |
| `src/dem_grid.cpp` | Cell-linked list neighbour search (bonus) |
| `src/vec3.hpp`, `src/dem.hpp` | Types and declarations |
| `Makefile` | Builds `dem_sim` with `-O3 -fopenmp` |
| `scripts/run_scaling.sh` | Strong scaling CSV |
| `scripts/plot_verification.py` | Free-fall, bounce, dt error figures |
| `scripts/plot_scaling.py` | Speedup and efficiency from scaling CSV |
| `whitepaper.tex` | Paper skeleton |

## Evaluation checklist (from PDF)

- Correctness: tests 1–3; parallel vs serial (use `verify` mode; multi-thread may differ slightly due to atomics).
- Profiling: `--mode profile` prints time per stage.
- OpenMP: pair loop parallelised with atomics; other stages use parallel loops.
- Performance: `dem_strong_scaling.csv` → speedup/efficiency plots.
- Bonus +1: neighbour grid (`gridbench`, `timestep_serial_grid` in code).
- Bonus +1: extra experiments (e.g. damping sweep, settling) — extend `main.cpp` or add scripts.
- Bonus +5: separate **15–20 page** IEEE paper — optional; not included here.

## LLM use

The assignment requires **reporting LLM use** and **understanding** all submitted work. Add your own disclosure in the white paper.

## Original starter

`simulation.cpp` is a minimal 1D bounce demo (reference only); the assignment solution is `dem_sim`.
