#!/usr/bin/env python3
"""Regenerate results/bounce.csv using the same 1-particle + walls model as src/dem.cpp (serial timestep)."""

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def clamp_nonneg(v: float) -> float:
    return v if v > 0.0 else 0.0


def run_bounce(steps: int, dt: float, kn: float, gn: float, lx: float, ly: float, lz: float) -> None:
    # initialize_bounce / initialize_free_fall
    z0 = 0.6 * lz
    x, y, z = 0.5 * lx, 0.5 * ly, z0
    vx = vy = vz = 0.0
    m = 1.0
    r = 0.02
    gx, gy, gz = 0.0, 0.0, -9.81

    out_path = ROOT / "results" / "bounce.csv"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    with out_path.open("w", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["t", "z", "vz", "ke"])
        for k in range(steps):
            # zero forces
            fx = fy = fz = 0.0
            # gravity
            fx += gx * m
            fy += gy * m
            fz += gz * m
            # wall_contacts (same order as dem.cpp)
            if x < r:
                delta = r - x
                nx, ny, nz = 1.0, 0.0, 0.0
                vn = vx * nx + vy * ny + vz * nz
                fn = clamp_nonneg(kn * delta - gn * vn)
                fx += nx * fn
            if x > lx - r:
                delta = r - (lx - x)
                nx, ny, nz = -1.0, 0.0, 0.0
                vn = vx * nx + vy * ny + vz * nz
                fn = clamp_nonneg(kn * delta - gn * vn)
                fx += nx * fn
            if y < r:
                delta = r - y
                nx, ny, nz = 0.0, 1.0, 0.0
                vn = vx * nx + vy * ny + vz * nz
                fn = clamp_nonneg(kn * delta - gn * vn)
                fy += ny * fn
            if y > ly - r:
                delta = r - (ly - y)
                nx, ny, nz = 0.0, -1.0, 0.0
                vn = vx * nx + vy * ny + vz * nz
                fn = clamp_nonneg(kn * delta - gn * vn)
                fy += ny * fn
            if z < r:
                delta = r - z
                nx, ny, nz = 0.0, 0.0, 1.0
                vn = vx * nx + vy * ny + vz * nz
                fn = clamp_nonneg(kn * delta - gn * vn)
                fz += nz * fn
            if z > lz - r:
                delta = r - (lz - z)
                nx, ny, nz = 0.0, 0.0, -1.0
                vn = vx * nx + vy * ny + vz * nz
                fn = clamp_nonneg(kn * delta - gn * vn)
                fz += nz * fn
            # integrate_semi_implicit_euler
            invm = 1.0 / m
            vx += fx * invm * dt
            vy += fy * invm * dt
            vz += fz * invm * dt
            x += vx * dt
            y += vy * dt
            z += vz * dt

            t = float(k + 1) * dt
            ke = 0.5 * m * (vx * vx + vy * vy + vz * vz)
            w.writerow([repr(t), repr(z), repr(vz), repr(ke)])

    print("Wrote", out_path, "steps=", steps, "T=", steps * dt, "s")


def main() -> None:
    steps = 500_000
    dt = 1e-5
    kn = 5.0e4
    gn = 2.0
    lx = ly = lz = 1.0
    if len(sys.argv) > 1:
        steps = int(sys.argv[1])
    run_bounce(steps, dt, kn, gn, lx, ly, lz)


if __name__ == "__main__":
    main()
