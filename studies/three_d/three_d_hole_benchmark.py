"""Small 3D Si hole-transport and surface-reaction benchmark.

Steady state: D*laplacian(p) - p/tau = 0 in Si, with hole flux J at
the catalyst/Si top face, a first-order hole sink k*p on the whole top
surface, zero flux at the sides, and p=0 at the bottom. The surface
sink is a reduced stand-in for local Si dissolution. HF and H2O2 are
not resolved, so calculated velocity is an illustrative Si-equivalent
quantity, not a calibrated etch prediction. Uses only the standard
library and writes a top-surface map for edge/corner comparisons.
"""

import argparse
import csv
from array import array
from pathlib import Path


SI_MOLAR_VOLUME = 0.0280855 / 2330.0  # m^3/mol


def solve(n, width, depth, patch_fraction, diffusivity, lifetime, flux,
          tolerance, max_sweeps, pattern="square", surface_velocity=0.1,
          holes_per_si=2.0):
    if n < 3 or min(width, depth, diffusivity, lifetime, flux,
                    surface_velocity, holes_per_si) <= 0:
        raise ValueError("grid size must be >= 3 and physical inputs positive")
    if not 0 < patch_fraction <= 1:
        raise ValueError("patch_fraction must lie in (0, 1]")
    if pattern not in ("square", "stripe"):
        raise ValueError("pattern must be square or stripe")

    hx, hy, hz = width / n, width / n, depth / n
    ax, ay, az = diffusivity / hx**2, diffusivity / hy**2, diffusivity / hz**2
    # Eliminate the unknown face concentration analytically for a cell-centered
    # finite-volume grid. Using k*p_cell directly biases coarse-grid fluxes.
    face_factor = 1.0 / (1.0 + surface_velocity*hz/(2.0*diffusivity))
    sink = 1.0 / lifetime
    field = array("d", [0.0]) * (n**3)
    patch = array("b", [0]) * (n*n)
    low = (1.0 - patch_fraction) * width / 2.0
    high = width - low
    for j in range(n):
        for i in range(n):
            x, y = (i + 0.5)*hx, (j + 0.5)*hy
            patch[j*n+i] = int(low <= x <= high and
                               (pattern == "stripe" or low <= y <= high))
    if not any(patch):
        raise ValueError("patch has no grid cells; increase n or patch_fraction")

    scale = n*n
    converged = False
    for sweep in range(1, max_sweeps + 1):
        largest_change = 0.0
        largest_value = 0.0
        for k in range(n):
            for j in range(n):
                for i in range(n):
                    idx = k*scale+j*n+i
                    numer = 0.0
                    denom = sink
                    if i > 0:
                        numer += ax*field[idx-1]
                        denom += ax
                    if i < n-1:
                        numer += ax*field[idx+1]
                        denom += ax
                    if j > 0:
                        numer += ay*field[idx-n]
                        denom += ay
                    if j < n-1:
                        numer += ay*field[idx+n]
                        denom += ay
                    if k == 0:
                        # Cell center is hz/2 above the absorbing bottom face.
                        denom += 2*az
                    else:
                        numer += az*field[idx-scale]
                        denom += az
                    if k == n-1:
                        numer += face_factor*flux/hz * patch[j*n+i]
                        denom += face_factor*surface_velocity/hz
                    else:
                        numer += az*field[idx+scale]
                        denom += az
                    updated = numer/denom
                    largest_change = max(largest_change, abs(updated-field[idx]))
                    largest_value = max(largest_value, updated)
                    field[idx] = updated
        if largest_change <= tolerance*max(largest_value, 1e-300):
            converged = True
            break

    area = hx*hy
    volume = area*hz
    injected = sum(patch)*area*flux
    recombined = sum(field)*volume/lifetime
    bottom_loss = sum(field[:scale])*area*2*diffusivity/hz
    surface_field = array("d", [0.0]) * scale
    for q in range(scale):
        surface_field[q] = face_factor * (
            field[-scale+q] + flux*patch[q]*hz/(2.0*diffusivity))
    surface_consumed = sum(surface_field)*area*surface_velocity
    balance = abs(injected-recombined-bottom_loss-surface_consumed)/injected
    return {
        "n": n, "width": width, "depth": depth, "field": field,
        "surface_field": surface_field,
        "patch": patch, "pattern": pattern, "surface_velocity": surface_velocity,
        "holes_per_si": holes_per_si, "sweeps": sweep, "converged": converged,
        "injected_mol_s": injected, "recombined_mol_s": recombined,
        "bottom_loss_mol_s": bottom_loss,
        "surface_consumed_mol_s": surface_consumed,
        "si_removed_m3_s": surface_consumed * SI_MOLAR_VOLUME / holes_per_si,
        "relative_balance_error": balance,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=16, help="cells per dimension")
    parser.add_argument("--width-um", type=float, default=10.0)
    parser.add_argument("--depth-um", type=float, default=10.0)
    parser.add_argument("--patch-fraction", type=float, default=0.5)
    parser.add_argument("--pattern", choices=("square", "stripe"),
                        default="square")
    parser.add_argument("--diffusivity", type=float, default=1e-6, help="m^2/s")
    parser.add_argument("--lifetime", type=float, default=1e-6, help="s")
    parser.add_argument("--injection-flux", type=float, default=1e-8,
                        help="mol/(m^2 s); illustrative, not calibrated")
    parser.add_argument("--surface-velocity", type=float, default=0.1,
                        help="first-order hole-consumption coefficient (m/s)")
    parser.add_argument("--holes-per-si", type=float, default=2.0,
                        help="assumed holes consumed per Si atom dissolved")
    parser.add_argument("--tolerance", type=float, default=1e-8)
    parser.add_argument("--max-sweeps", type=int, default=3000)
    parser.add_argument("--csv", type=Path, default=None,
                        help="optional top surface map path")
    args = parser.parse_args()
    result = solve(args.n, args.width_um*1e-6, args.depth_um*1e-6,
                   args.patch_fraction, args.diffusivity, args.lifetime,
                   args.injection_flux, args.tolerance, args.max_sweeps,
                   args.pattern, args.surface_velocity, args.holes_per_si)
    print(f"Grid: {args.n}^3; sweeps: {result['sweeps']}; converged: {result['converged']}")
    print(f"Injection: {result['injected_mol_s']:.6e} mol/s")
    print(f"Recombination: {result['recombined_mol_s']:.6e} mol/s")
    print(f"Bottom loss: {result['bottom_loss_mol_s']:.6e} mol/s")
    print(f"Surface hole consumption: {result['surface_consumed_mol_s']:.6e} mol/s")
    print(f"Illustrative Si volume removal: {result['si_removed_m3_s']:.6e} m^3/s")
    print(f"Relative conservation error: {result['relative_balance_error']:.3e}")
    if args.csv:
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        n = args.n
        with args.csv.open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("x_um", "y_um", "under_catalyst", "hole_mol_m3",
                             "hole_consumption_mol_m2_s", "si_equivalent_nm_s"))
            for j in range(n):
                for i in range(n):
                    hole = result["surface_field"][j*n+i]
                    consumed = args.surface_velocity*hole
                    writer.writerow(((i+0.5)*args.width_um/n,
                                     (j+0.5)*args.width_um/n,
                                     result["patch"][j*n+i],
                                     hole, consumed,
                                     consumed*SI_MOLAR_VOLUME/args.holes_per_si*1e9))
        print(f"Surface map: {args.csv}")
    if not result["converged"] or result["relative_balance_error"] > 1e-5:
        raise SystemExit("Benchmark did not pass convergence and conservation checks")


if __name__ == "__main__":
    main()
