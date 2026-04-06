#!/usr/bin/env python3
"""Speedup and efficiency from results/dem_strong_scaling.csv (two columns: threads,seconds_mean)."""

import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    p = root / "results" / "dem_strong_scaling.csv"
    if not p.is_file():
        print("Missing", p, file=sys.stderr)
        sys.exit(1)
    rows = []
    with p.open() as f:
        r = csv.DictReader(f)
        for row in r:
            rows.append((int(row["threads"]), float(row["seconds_mean"])))
    rows.sort(key=lambda x: x[0])
    threads = [x[0] for x in rows]
    times = [x[1] for x in rows]
    t1 = times[0]
    speedup = [t1 / t if t > 0 else 0.0 for t in times]
    ideal = [float(threads[i]) / threads[0] for i in range(len(threads))]
    eff = [speedup[i] / threads[i] if threads[i] else 0.0 for i in range(len(threads))]

    out = root / "results"
    out.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 11})

    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    ax.plot(threads, speedup, "o-", label="Measured")
    ax.plot(threads, ideal, "--", label="Ideal")
    ax.set_xlabel("Threads")
    ax.set_ylabel(r"Speedup $T_1/T_p$")
    ax.set_title("DEM strong scaling (OpenMP)")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(out / "dem_speedup.png", dpi=220)
    plt.close()

    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    ax.plot(threads, eff, "s-", color="darkgreen")
    ax.axhline(1.0, color="gray", linestyle="--", alpha=0.6)
    ax.set_xlabel("Threads")
    ax.set_ylabel(r"Efficiency $S(p)/p$")
    ax.set_ylim(0.0, min(1.05, max(eff) * 1.15 if eff else 1.0))
    ax.set_title("Parallel efficiency")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(out / "dem_efficiency.png", dpi=220)
    plt.close()
    print("Wrote", out / "dem_speedup.png", out / "dem_efficiency.png")


if __name__ == "__main__":
    main()
