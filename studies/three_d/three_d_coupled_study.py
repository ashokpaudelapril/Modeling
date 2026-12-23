"""Compare square and stripe catalyst patterns in the coupled 3D benchmark.

The CSV records conservation, convergence, runtime and process peak RSS.
Values are illustrative and do not predict experimental etch depth.
"""

import argparse
import csv
import resource
import sys
from pathlib import Path

from three_d_coupled_benchmark import solve
from three_d_study import mean_region


def peak_rss_mb():
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss/(1024*1024) if sys.platform == "darwin" else rss/1024


def run_case(n, pattern):
    result = solve(n=n, pattern=pattern)
    if not result["all_converged"]:
        raise RuntimeError(f"{n} {pattern}: coupled solver did not converge")
    max_balance = max(result[name]["relative_balance_error"]
                      for name in ("holes", "hf", "oxidant"))
    if max_balance > 1e-5 or max(result["stoichiometry_error"],
                                result["oxidant_stoichiometry_error"]) > 1e-5:
        raise RuntimeError(f"{n} {pattern}: conservation check failed")
    surface = result["hole_consumption_flux"]
    center = mean_region(surface, n, .4, .6, .4, .6)
    corner = mean_region(surface, n, .25, .35, .25, .35)
    return {
        "n": n, "pattern": pattern,
        "coupling_iterations": result["coupling_iterations"],
        "runtime_s": result["runtime_s"],
        "process_peak_rss_mb": peak_rss_mb(),
        "max_relative_balance_error": max_balance,
        "hf_to_hole_stoichiometry_error": result["stoichiometry_error"],
        "oxidant_to_injection_stoichiometry_error": result["oxidant_stoichiometry_error"],
        "injected_mol_s": result["injected_mol_s"],
        "hole_consumed_mol_s": result["hole_consumed_mol_s"],
        "hf_consumed_mol_s": result["hf_consumed_mol_s"],
        "oxidant_consumed_mol_s": result["oxidant_consumed_mol_s"],
        "si_equivalent_m3_s": result["si_equivalent_m3_s"],
        "corner_over_center_hole_consumption": corner/center,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grids", type=int, nargs="+", default=[8, 12, 16])
    parser.add_argument("--out", type=Path,
                        default=Path(__file__).resolve().parent / "results" /
                                "three_d_coupled_study.csv")
    args = parser.parse_args()
    rows = []
    for n in args.grids:
        for pattern in ("square", "stripe"):
            row = run_case(n, pattern)
            rows.append(row)
            print(f"n={n:2d} {pattern:6s} "
                  f"corner/center={row['corner_over_center_hole_consumption']:.4f} "
                  f"balance={row['max_relative_balance_error']:.2e} "
                  f"runtime={row['runtime_s']:.2f}s "
                  f"process peak RSS={row['process_peak_rss_mb']:.1f}MB")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print(f"Study table: {args.out}")


if __name__ == "__main__":
    main()
