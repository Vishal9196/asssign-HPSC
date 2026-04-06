#!/usr/bin/env python3
"""Plots for verification CSVs in results/."""

import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

ROOT = Path(__file__).resolve().parents[1]
plt.rcParams.update({"font.size": 11})


def plot_freefall() -> None:
    p = ROOT / "results" / "freefall.csv"
    if not p.is_file():
        return
    t, zn, za = [], [], []
    with p.open() as f:
        r = csv.DictReader(f)
        for row in r:
            t.append(float(row["t"]))
            zn.append(float(row["z_num"]))
            za.append(float(row["z_analytical"]))
    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    ax.plot(t, zn, label="Numerical")
    ax.plot(t, za, "--", label="Analytical")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("z (m)")
    ax.set_title("Free fall (Test 1)")
    ax.legend()
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(ROOT / "results" / "fig_freefall.png", dpi=220)
    plt.close()


def plot_freefall_error() -> None:
    p = ROOT / "results" / "freefall.csv"
    if not p.is_file():
        return
    t, err = [], []
    with p.open() as f:
        r = csv.DictReader(f)
        for row in r:
            t.append(float(row["t"]))
            err.append(float(row["error"]))
    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    ax.plot(t, err)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("z_num − z_analytical")
    ax.set_title("Free-fall error")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(ROOT / "results" / "fig_freefall_error.png", dpi=220)
    plt.close()


def _bounce_series() -> tuple:
    p = ROOT / "results" / "bounce.csv"
    if not p.is_file():
        return (), (), ()
    t, z, ke = [], [], []
    with p.open() as f:
        r = csv.DictReader(f)
        for row in r:
            t.append(float(row["t"]))
            z.append(float(row["z"]))
            ke.append(float(row["ke"]))
    return t, z, ke


def _local_max_indices(z, t, skip_until_t: float = 0.05) -> list:
    out = []
    for i in range(1, len(z) - 1):
        if t[i] < skip_until_t:
            continue
        if z[i - 1] < z[i] and z[i] > z[i + 1]:
            out.append(i)
    return out


def _pick_zoom_window_2s(t, z) -> tuple:
    """Choose [t0, t0+2] containing 2–3 post-release bounce peaks; else first 2 s."""
    if len(t) < 10:
        return t[0], min(t[0] + 2.0, t[-1])
    peaks = _local_max_indices(z, t, skip_until_t=0.05)
    if len(peaks) < 2:
        return t[0], min(t[0] + 2.0, t[-1])
    for n in (3, 2):
        for j in range(len(peaks) - n + 1):
            i0, i1 = peaks[j], peaks[j + n - 1]
            span = t[i1] - t[i0]
            if span > 2.0:
                continue
            margin = max(0.0, (2.0 - span) * 0.5)
            t0 = max(t[0], t[i0] - margin)
            t1 = t0 + 2.0
            if t1 > t[-1]:
                t1 = t[-1]
                t0 = max(t[0], t1 - 2.0)
            return t0, t1
    return t[0], min(t[0] + 2.0, t[-1])


def plot_bounce() -> None:
    t, z, ke = _bounce_series()
    if not t:
        return
    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    ax.plot(t, z)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("z (m)")
    ax.set_title("Bouncing particle (Test 3)")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(ROOT / "results" / "fig_bounce_z.png", dpi=220)
    plt.close()

    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    ax.plot(t, ke)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Kinetic energy (J)")
    ax.set_title("Kinetic energy vs time")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(ROOT / "results" / "fig_ke_bounce.png", dpi=220)
    plt.close()


def plot_bounce_zoom() -> None:
    t, z, ke = _bounce_series()
    if not t:
        return
    t0, t1 = _pick_zoom_window_2s(t, z)
    mask = [t0 <= ti <= t1 for ti in t]
    tz = [ti for ti, m in zip(t, mask) if m]
    zz = [zi for zi, m in zip(z, mask) if m]
    kez = [ki for ki, m in zip(ke, mask) if m]
    if len(tz) < 2:
        return

    z_lo, z_hi = min(zz), max(zz)
    pad_z = max(1e-4, 0.08 * (z_hi - z_lo))
    k_lo, k_hi = min(kez), max(kez)
    pad_k = max(1e-9, 0.08 * (k_hi - k_lo))

    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    ax.plot(tz, zz)
    ax.set_xlim(t0, t1)
    ax.set_ylim(z_lo - pad_z, z_hi + pad_z)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("z (m)")
    ax.set_title(r"$z(t)$: 2\,s window, expanded $z$ scale")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(ROOT / "results" / "fig_bounce_z_zoom.png", dpi=220)
    plt.close()

    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    ax.plot(tz, kez)
    ax.set_xlim(t0, t1)
    ax.set_ylim(k_lo - pad_k, k_hi + pad_k)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Kinetic energy (J)")
    ax.set_title(r"Kinetic energy — 2\,s window (expanded scale)")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(ROOT / "results" / "fig_ke_bounce_zoom.png", dpi=220)
    plt.close()


def plot_constvel() -> None:
    p = ROOT / "results" / "constvel.csv"
    if not p.is_file():
        return
    t, xn, xe = [], [], []
    with p.open() as f:
        r = csv.DictReader(f)
        for row in r:
            t.append(float(row["t"]))
            xn.append(float(row["x_num"]))
            xe.append(float(row["x_exact"]))
    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    ax.plot(t, xn, label="Numerical")
    ax.plot(t, xe, "--", label="Exact")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("x (m)")
    ax.set_title("Constant velocity (Test 2, g=0)")
    ax.legend()
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(ROOT / "results" / "fig_constvel.png", dpi=220)
    plt.close()


def plot_snapshot_3d() -> None:
    p = ROOT / "results" / "particle_snapshot.csv"
    if not p.is_file():
        return
    # last timestep only: max step in file
    rows = []
    with p.open() as f:
        r = csv.DictReader(f)
        for row in r:
            rows.append(
                (int(row["step"]), float(row["x"]), float(row["y"]), float(row["z"]))
            )
    if not rows:
        return
    last_step = max(r[0] for r in rows)
    xs = [r[1] for r in rows if r[0] == last_step]
    ys = [r[2] for r in rows if r[0] == last_step]
    zs = [r[3] for r in rows if r[0] == last_step]
    fig = plt.figure(figsize=(6.5, 5.6))
    ax = fig.add_subplot(111, projection="3d")
    ax.scatter(xs, ys, zs, s=6, alpha=0.55)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_zlabel("z")
    ax.set_title("Particle centres (3D), last saved step")
    fig.tight_layout()
    fig.savefig(ROOT / "results" / "fig_snapshot_3d.png", dpi=220)
    plt.close()


def plot_dt_error() -> None:
    p = ROOT / "results" / "dt_error.csv"
    if not p.is_file():
        return
    dt, e = [], []
    with p.open() as f:
        r = csv.DictReader(f)
        for row in r:
            dt.append(float(row["dt"]))
            e.append(abs(float(row["z_err_at_t"])))
    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    ax.loglog(dt, e, "o-")
    ax.set_xlabel(r"$\Delta t$")
    ax.set_ylabel(r"$|z_{\mathrm{num}} - z_{\mathrm{exact}}|$ at fixed $T$")
    ax.set_title("Timestep error (free fall)")
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(ROOT / "results" / "fig_dt_error.png", dpi=220)
    plt.close()


def main() -> None:
    (ROOT / "results").mkdir(parents=True, exist_ok=True)
    plot_freefall()
    plot_freefall_error()
    plot_bounce()
    plot_bounce_zoom()
    plot_constvel()
    plot_dt_error()
    plot_snapshot_3d()
    print("Wrote verification figures under results/")


if __name__ == "__main__":
    main()
