"""Reproduce a 3D square-patch versus y-invariant stripe comparison.

The output is a numerical benchmark for the reduced hole/surface-reaction
model, not an experimentally validated MacEtch prediction. All parameter
values below are illustrative until independently measured or calibrated.
"""

import argparse
import csv
from pathlib import Path
from time import perf_counter

from three_d_hole_benchmark import solve


def mean_region(surface, n, x_min, x_max, y_min, y_max):
    selected = [surface[j*n+i] for j in range(n) for i in range(n)
                if x_min <= (i+0.5)/n < x_max
                and y_min <= (j+0.5)/n < y_max]
    if not selected:
        raise ValueError("region has no cells; use a finer grid")
    return sum(selected)/len(selected)


def run_case(n, pattern):
    started = perf_counter()
    result = solve(n=n, width=10e-6, depth=10e-6, patch_fraction=0.5,
                   diffusivity=1e-6, lifetime=1e-6, flux=1e-8,
                   tolerance=1e-9, max_sweeps=5000, pattern=pattern,
                   surface_velocity=0.1, holes_per_si=2.0)
    elapsed = perf_counter()-started
    if not result["converged"] or result["relative_balance_error"] > 1e-5:
        raise RuntimeError(f"{n} {pattern}: numerical checks failed")
    surface = result["surface_field"]
    center = mean_region(surface, n, .4, .6, .4, .6)
    edge = mean_region(surface, n, .25, .35, .4, .6)
    corner = mean_region(surface, n, .25, .35, .25, .35)
    outside = mean_region(surface, n, .75, .85, .4, .6)
    return {
        "n": n, "pattern": pattern, "sweeps": result["sweeps"],
        "runtime_s": elapsed,
        "relative_balance_error": result["relative_balance_error"],
        "surface_hole_capture_fraction": result["surface_consumed_mol_s"]
                                         / result["injected_mol_s"],
        "center_hole_mol_m3": center,
        "edge_over_center": edge/center,
        "corner_over_center": corner/center,
        "outside_over_center": outside/center,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grids", type=int, nargs="+", default=[8, 16, 24, 32])
    parser.add_argument("--out", type=Path,
                        default=Path(__file__).resolve().parent / "results" /
                                "three_d_study.csv")
    args = parser.parse_args()
    rows = []
    for n in args.grids:
        for pattern in ("square", "stripe"):
            row = run_case(n, pattern)
            rows.append(row)
            print(f"n={n:2d} {pattern:6s} corner/center="
                  f"{row['corner_over_center']:.4f} "
                  f"balance={row['relative_balance_error']:.2e} "
                  f"runtime={row['runtime_s']:.2f}s")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print(f"Study table: {args.out}")


if __name__ == "__main__":
    main()
