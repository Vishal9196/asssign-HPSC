HPSC Assignment 1 — Overleaf upload (single bundle)
====================================================

WHAT'S IN THIS ZIP
------------------
  main.tex              — report (IEEEtran)
  figures/              — all PNGs referenced by main.tex
  results_data/         — CSVs + multiN_summary.txt (numbers behind plots)

BEFORE YOU SUBMIT
-----------------
  1) https://www.overleaf.com → New Project → Upload Project → upload this ZIP
  2) Open main.tex → set \GitHubRepoURL to your real repo
  3) Set \author{Your Name \\ ...}
  4) Menu → Recompile → Download PDF

FIGURES (figures/)
------------------
  Verification: fig_freefall.png, fig_freefall_error.png, fig_constvel.png,
                fig_bounce_z.png, fig_ke_bounce.png, fig_dt_error.png, fig_snapshot_xy.png
  Scaling: dem_speedup.png, dem_efficiency.png
  Multi-N: dem_runtime_multiN.png, dem_speedup_multiN.png, dem_efficiency_multiN.png

DATA (results_data/)
--------------------
  dem_N200.csv, dem_N1000.csv, dem_N5000.csv — strong scaling vs threads
  dem_strong_scaling.csv — benchmark scaling
  dt_error.csv — timestep study
  multiN_summary.txt — quick numeric summary for multi-N plots

NOTE
----
  Old duplicate ZIPs in the project folder were removed; use only this submission ZIP.
