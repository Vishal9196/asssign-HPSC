#!/usr/bin/env python3
"""Combined scaling plots for N=200, 1000, 5000."""

import csv
import sys
from pathlib import Path
from typing import Optional

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parents[1]


def find_csv(name: str) -> Optional[Path]:
    """Look in repo root, results/, and current working directory."""
    for base in (ROOT, ROOT / "results", Path.cwd(), Path.cwd() / "results"):
        p = base / name
        if p.is_file():
            return p
    return None


def read_scaling(path: Path):
    rows = []
    with path.open() as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append((int(row["threads"]), float(row["seconds_mean"])))
    rows.sort(key=lambda x: x[0])
    threads = [r[0] for r in rows]
    times = [r[1] for r in rows]
    t1 = times[0]
    speedup = [t1 / t for t in times]
    eff_strong = [s / p for s, p in zip(speedup, threads)]
    return threads, times, speedup, eff_strong


def main() -> None:
    names = {
        "N=200": "dem_N200.csv",
        "N=1000": "dem_N1000.csv",
        "N=5000": "dem_N5000.csv",
    }
    out = ROOT / "results"
    out.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 11})

    all_data = {}
    for label, fname in names.items():
        p = find_csv(fname)
        if p is not None:
            all_data[label] = read_scaling(p)
            print(f"Using {label}: {p}")
        else:
            print(f"Missing {fname} (searched repo root, results/, cwd)", file=sys.stderr)

    if not all_data:
        print(
            "ERROR: No dem_N*.csv files found. Copy dem_N200.csv, dem_N1000.csv, dem_N5000.csv "
            "into the project folder or results/, or generate them on the cluster.",
            file=sys.stderr,
        )
        sys.exit(1)

    best_points = {}
    for label, (threads, times, _, _) in all_data.items():
        best_idx = min(range(len(times)), key=lambda i: times[i])
        best_points[label] = (threads[best_idx], times[best_idx])

    # Runtime vs threads (combined)
    fig, ax = plt.subplots(figsize=(7.0, 4.2))
    for label, (threads, times, _, _) in all_data.items():
        ax.plot(threads, times, "o-", label=label)
        best_t, best_time = best_points[label]
        ax.plot([best_t], [best_time], "o", markersize=7, color="red")
        ax.annotate(
            f"best {label}: {best_t}T",
            (best_t, best_time),
            textcoords="offset points",
            xytext=(6, 6),
            fontsize=8,
            color="red",
        )
    ax.set_xlabel("Threads")
    ax.set_ylabel("Runtime (s)")
    ax.set_title("Strong scaling runtime comparison across particle counts")
    ax.grid(True, alpha=0.3)
    if all_data:
        ax.legend()
    fig.tight_layout()
    fig.savefig(out / "dem_runtime_multiN.png", dpi=220)
    plt.close()

    # Speedup vs threads (combined)
    fig, ax = plt.subplots(figsize=(7.0, 4.2))
    for label, (threads, _, speedup, _) in all_data.items():
        ax.plot(threads, speedup, "o-", label=label)
    if all_data:
        baseline_threads = next(iter(all_data.values()))[0]
        ideal = [t / baseline_threads[0] for t in baseline_threads]
        ax.plot(baseline_threads, ideal, "--", color="gray", label="Ideal")
    ax.set_xlabel("Threads")
    ax.set_ylabel("Speedup ($T_1/T_p$)")
    ax.set_title("Speedup comparison across particle counts")
    ax.grid(True, alpha=0.3)
    if all_data:
        ax.legend()
    fig.tight_layout()
    fig.savefig(out / "dem_speedup_multiN.png", dpi=220)
    plt.close()

    # Standard strong-scaling efficiency vs threads (combined)
    fig, ax = plt.subplots(figsize=(7.0, 4.2))
    for label, (threads, _, _, eff_strong) in all_data.items():
        ax.plot(threads, eff_strong, "o-", label=label)
    ax.axhline(1.0, color="gray", linestyle="--", alpha=0.6)
    ax.set_xlabel("Threads")
    ax.set_ylabel("Strong-scaling efficiency ($S(p)/p$)")
    ax.set_title("Standard efficiency comparison across particle counts")
    ax.grid(True, alpha=0.3)
    if all_data:
        ax.legend()
    fig.tight_layout()
    fig.savefig(out / "dem_efficiency_multiN.png", dpi=220)
    plt.close()

    # Plain-text summary for report inclusion
    summary = out / "multiN_summary.txt"
    with summary.open("w", encoding="utf-8") as f:
        for label, (threads, times, _, eff_strong) in all_data.items():
            best_idx = min(range(len(times)), key=lambda i: times[i])
            f.write(
                f"{label}: best runtime={times[best_idx]:.5f}s at {threads[best_idx]} threads; "
                f"runtime at 32T={times[threads.index(32)]:.5f}s; "
                f"strong-eff@16T={eff_strong[threads.index(16)]:.3f}; "
                f"strong-eff@32T={eff_strong[threads.index(32)]:.3f}\n"
            )

    print("Wrote combined N plots to results/")


if __name__ == "__main__":
    main()
