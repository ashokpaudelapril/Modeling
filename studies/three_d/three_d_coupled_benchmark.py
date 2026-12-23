"""Illustrative steady 3D Si/electrolyte transport benchmark.

Two separate cell-centered grids share a flat interface. Holes diffuse in Si;
HF and H2O2 diffuse in electrolyte. A square or stripe catalyst injects holes
at the interface at a rate proportional to local H2O2. Interfacial hole
consumption is proportional to local HF. HF consumption is tied to that hole
flux by assumed stoichiometry. All numbers are illustrative, the interface
does not move, and the model is not a calibrated MacEtch etch-rate predictor.

Concentrations are mol/m^3, lengths m, diffusivities m^2/s, interface rates
mol/(m^2 s), and the first-order hole coefficient m/s.
"""

import argparse
import csv
from array import array
from pathlib import Path
from time import perf_counter

from three_d_hole_benchmark import SI_MOLAR_VOLUME


def _patch(n, fraction, pattern):
    if pattern not in ("square", "stripe") or not 0 <= fraction <= 1:
        raise ValueError("pattern must be square or stripe and fraction in [0, 1]")
    if fraction == 0:
        return array("b", [0])*(n*n)
    low, high = (1-fraction)/2, (1+fraction)/2
    mask = array("b", (int(low <= (i+.5)/n <= high and
                            (pattern == "stripe" or low <= (j+.5)/n <= high))
                       for j in range(n) for i in range(n)))
    if not any(mask):
        raise ValueError("catalyst has no cells on this grid")
    return mask


def _constant_transport(n, concentration):
    scale = n*n
    zero = array("d", [0.0])*scale
    face = array("d", [concentration])*scale
    return {
        "field": array("d", [concentration])*(scale*n),
        "top_face": face, "bottom_face": face,
        "top_flux": zero, "bottom_flux": zero,
        "bulk_loss_mol_s": 0.0, "sweeps": 0,
        "converged": True, "relative_balance_error": 0.0,
    }


def _transport(n, width, depth, diffusivity, lifetime, top_value,
               bottom_value, top_source, top_sink, bottom_sink,
               tolerance, max_sweeps):
    """Solve D laplacian(c)-c/tau=0 with insulated sides and Robin faces.

    A value on a face means Dirichlet there; otherwise source and sink are
    outward Robin terms. Source/sink arrays have one entry per surface cell.
    Fluxes are evaluated at faces, not cell centers, to retain conservation.
    """
    hxy, hz = width/n, depth/n
    axy, az = diffusivity/hxy**2, diffusivity/hz**2
    scale = n*n
    field = array("d", [0.0]) * (scale*n)
    initial = top_value if top_value is not None else bottom_value
    if initial is not None:
        field = array("d", [initial]) * (scale*n)
    bulk_sink = 0.0 if lifetime is None else 1.0/lifetime

    def face_terms(sink, source):
        factor = 1.0/(1.0 + sink*hz/(2*diffusivity))
        return factor, factor*sink/hz, factor*source/hz

    top = [face_terms(top_sink[q], top_source[q]) for q in range(scale)]
    bottom = [face_terms(bottom_sink[q], 0.0) for q in range(scale)]
    converged = False
    for sweep in range(1, max_sweeps+1):
        largest_change = largest_value = 0.0
        for k in range(n):
            for j in range(n):
                for i in range(n):
                    q = j*n+i
                    idx = k*scale+q
                    numerator = 0.0
                    denominator = bulk_sink
                    if i:
                        numerator += axy*field[idx-1]
                        denominator += axy
                    if i < n-1:
                        numerator += axy*field[idx+1]
                        denominator += axy
                    if j:
                        numerator += axy*field[idx-n]
                        denominator += axy
                    if j < n-1:
                        numerator += axy*field[idx+n]
                        denominator += axy
                    if k:
                        numerator += az*field[idx-scale]
                        denominator += az
                    elif bottom_value is not None:
                        numerator += 2*az*bottom_value
                        denominator += 2*az
                    else:
                        _, sink, source = bottom[q]
                        numerator += source
                        denominator += sink
                    if k < n-1:
                        numerator += az*field[idx+scale]
                        denominator += az
                    elif top_value is not None:
                        numerator += 2*az*top_value
                        denominator += 2*az
                    else:
                        _, sink, source = top[q]
                        numerator += source
                        denominator += sink
                    # Moderate over-relaxation reduces the cost of resolving
                    # weak concentration depletion on a 3D grid.
                    updated = field[idx] + 1.5*(numerator/denominator-field[idx])
                    largest_change = max(largest_change, abs(updated-field[idx]))
                    largest_value = max(largest_value, abs(updated))
                    field[idx] = updated
        if largest_change <= tolerance*max(largest_value, 1e-300):
            area = hxy*hxy
            top_total = bottom_total = top_abs = bottom_abs = 0.0
            for q in range(scale):
                if top_value is not None:
                    flux = 2*diffusivity*(field[-scale+q]-top_value)/hz
                else:
                    factor, _, _ = top[q]
                    face = factor*(field[-scale+q] +
                                   top_source[q]*hz/(2*diffusivity))
                    flux = top_sink[q]*face-top_source[q]
                top_total += flux
                top_abs += abs(flux)
                if bottom_value is not None:
                    flux = 2*diffusivity*(field[q]-bottom_value)/hz
                else:
                    flux = bottom_sink[q]*bottom[q][0]*field[q]
                bottom_total += flux
                bottom_abs += abs(flux)
            net = (top_total+bottom_total)*area + sum(field)*hxy*hxy*hz*bulk_sink
            scale_flux = max(top_abs, bottom_abs)*area
            if abs(net) <= 1e-6*max(scale_flux, 1e-300):
                converged = True
                break

    top_face = array("d", [0.0])*scale
    bottom_face = array("d", [0.0])*scale
    top_flux = array("d", [0.0])*scale  # outward; negative means supply
    bottom_flux = array("d", [0.0])*scale
    for q in range(scale):
        if top_value is not None:
            top_face[q] = top_value
            top_flux[q] = 2*diffusivity*(field[-scale+q]-top_value)/hz
        else:
            factor, _, _ = top[q]
            top_face[q] = factor*(field[-scale+q] +
                                  top_source[q]*hz/(2*diffusivity))
            top_flux[q] = top_sink[q]*top_face[q]-top_source[q]
        if bottom_value is not None:
            bottom_face[q] = bottom_value
            bottom_flux[q] = 2*diffusivity*(field[q]-bottom_value)/hz
        else:
            factor, _, _ = bottom[q]
            bottom_face[q] = factor*field[q]
            bottom_flux[q] = bottom_sink[q]*bottom_face[q]
    volume = hxy*hxy*hz
    area = hxy*hxy
    bulk_loss = sum(field)*volume*bulk_sink
    net_flux = (sum(top_flux)+sum(bottom_flux))*area
    scale_flux = max(sum(abs(x) for x in top_flux)*area,
                     sum(abs(x) for x in bottom_flux)*area, 1e-300)
    return {
        "field": field, "top_face": top_face, "bottom_face": bottom_face,
        "top_flux": top_flux, "bottom_flux": bottom_flux,
        "bulk_loss_mol_s": bulk_loss, "sweeps": sweep,
        "converged": converged,
        "relative_balance_error": abs(net_flux+bulk_loss)/scale_flux,
    }


def solve(n=16, width=10e-6, si_depth=10e-6, electrolyte_depth=10e-6,
          patch_fraction=.5, pattern="square", hole_diffusivity=1e-6,
          hole_lifetime=1e-6, hf_diffusivity=1e-9,
          oxidant_diffusivity=1e-9, hf_bulk=1000.0, oxidant_bulk=500.0,
          injection_flux=1e-3, hole_surface_velocity=.1,
          holes_per_si=4.0, hf_per_si=6.0, holes_per_oxidant=2.0,
          tolerance=1e-8, max_sweeps=3000, max_coupling_iterations=50):
    values = (width, si_depth, electrolyte_depth, hole_diffusivity,
              hole_lifetime, hf_diffusivity, oxidant_diffusivity, hf_bulk,
              hole_surface_velocity,
              holes_per_si, hf_per_si, holes_per_oxidant, tolerance)
    if (n < 3 or min(values) <= 0 or oxidant_bulk < 0 or injection_flux < 0
            or max_sweeps < 1 or max_coupling_iterations < 1):
        raise ValueError("n must be >= 3; concentrations/flux nonnegative and other inputs positive")
    patch = _patch(n, patch_fraction, pattern)
    scale = n*n
    zero = array("d", [0.0])*scale
    start = perf_counter()
    if not any(patch) or oxidant_bulk == 0 or injection_flux == 0:
        return {
            "n": n, "pattern": pattern, "patch": patch,
            "holes": _constant_transport(n, 0.0),
            "hf": _constant_transport(n, hf_bulk),
            "oxidant": _constant_transport(n, oxidant_bulk),
            "injection_flux": zero, "hole_consumption_flux": zero,
            "injected_mol_s": 0.0, "hole_consumed_mol_s": 0.0,
            "hf_consumed_mol_s": 0.0, "oxidant_consumed_mol_s": 0.0,
            "si_equivalent_m3_s": 0.0, "stoichiometry_error": 0.0,
            "oxidant_stoichiometry_error": 0.0,
            "coupling_iterations": 0, "coupling_converged": True,
            "all_converged": True, "runtime_s": perf_counter()-start,
        }
    # H2O2 is consumed only at the catalyst, so its Robin coefficient is
    # independent of the other fields and can be solved once.
    oxidant_sink = array("d", (injection_flux*patch[q]/
                                (holes_per_oxidant*oxidant_bulk)
                                for q in range(scale)))
    oxidant = _transport(n, width, electrolyte_depth, oxidant_diffusivity,
                          None, oxidant_bulk, None, zero, zero,
                          oxidant_sink, tolerance, max_sweeps)
    oxidant_face = oxidant["bottom_face"]
    actual_injection = array("d", (injection_flux*patch[q]*
                                    oxidant_face[q]/oxidant_bulk
                                    for q in range(scale)))
    hf_face = array("d", [hf_bulk])*scale
    converged = False
    for iteration in range(1, max_coupling_iterations+1):
        hole_sink = array("d", (hole_surface_velocity*hf_face[q]/hf_bulk
                                 for q in range(scale)))
        holes = _transport(n, width, si_depth, hole_diffusivity,
                           hole_lifetime, None, 0.0, actual_injection,
                           hole_sink, zero, tolerance, max_sweeps)
        hole_face = holes["top_face"]
        hf_sink = array("d", (hf_per_si/holes_per_si *
                               hole_surface_velocity*hole_face[q]/hf_bulk
                               for q in range(scale)))
        hf = _transport(n, width, electrolyte_depth, hf_diffusivity,
                        None, hf_bulk, None, zero, zero, hf_sink,
                        tolerance, max_sweeps)
        new_hf_face = hf["bottom_face"]
        change = max(abs(new_hf_face[q]-hf_face[q]) for q in range(scale))/hf_bulk
        hf_face = new_hf_face
        if change <= tolerance:
            converged = True
            break
    # Re-solve holes at the final HF interface field for matched fluxes.
    hole_sink = array("d", (hole_surface_velocity*hf_face[q]/hf_bulk
                             for q in range(scale)))
    holes = _transport(n, width, si_depth, hole_diffusivity, hole_lifetime,
                       None, 0.0, actual_injection, hole_sink, zero,
                       tolerance, max_sweeps)
    hole_consumption = array("d", (hole_sink[q]*holes["top_face"][q]
                                    for q in range(scale)))
    area = (width/n)**2
    injected = sum(actual_injection)*area
    hf_consumed = sum(hf["bottom_flux"])*area
    oxidant_consumed = sum(oxidant["bottom_flux"])*area
    hole_consumed = sum(hole_consumption)*area
    stoich_error = abs(hf_consumed-hf_per_si/holes_per_si*hole_consumed)/max(hf_consumed, 1e-300)
    oxidant_error = abs(oxidant_consumed-injected/holes_per_oxidant)/max(oxidant_consumed, 1e-300)
    return {
        "n": n, "pattern": pattern, "patch": patch, "holes": holes,
        "hf": hf, "oxidant": oxidant, "injection_flux": actual_injection,
        "hole_consumption_flux": hole_consumption,
        "injected_mol_s": injected, "hole_consumed_mol_s": hole_consumed,
        "hf_consumed_mol_s": hf_consumed,
        "oxidant_consumed_mol_s": oxidant_consumed,
        "si_equivalent_m3_s": hole_consumed*SI_MOLAR_VOLUME/holes_per_si,
        "stoichiometry_error": stoich_error,
        "oxidant_stoichiometry_error": oxidant_error,
        "coupling_iterations": iteration, "coupling_converged": converged,
        "all_converged": converged and all(x["converged"] for x in
                                            (holes, hf, oxidant)),
        "runtime_s": perf_counter()-start,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=16)
    parser.add_argument("--pattern", choices=("square", "stripe"), default="square")
    parser.add_argument("--patch-fraction", type=float, default=.5)
    parser.add_argument("--injection-flux", type=float, default=1e-3,
                        help="nominal catalyst flux in mol/(m^2 s)")
    parser.add_argument("--oxidant-bulk", type=float, default=500.0,
                        help="H2O2 bulk concentration in mol/m^3")
    parser.add_argument("--csv", type=Path, default=None)
    args = parser.parse_args()
    result = solve(n=args.n, pattern=args.pattern,
                   patch_fraction=args.patch_fraction,
                   injection_flux=args.injection_flux,
                   oxidant_bulk=args.oxidant_bulk)
    print(f"{args.pattern} n={args.n}; coupling iterations={result['coupling_iterations']}; "
          f"converged={result['all_converged']}; runtime={result['runtime_s']:.2f} s")
    for key in ("injected_mol_s", "hole_consumed_mol_s", "hf_consumed_mol_s",
                "oxidant_consumed_mol_s", "si_equivalent_m3_s",
                "stoichiometry_error", "oxidant_stoichiometry_error"):
        print(f"{key}: {result[key]:.6e}")
    for name in ("holes", "hf", "oxidant"):
        item = result[name]
        print(f"{name}: sweeps={item['sweeps']} "
              f"balance={item['relative_balance_error']:.3e}")
    if args.csv:
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        with args.csv.open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("i", "j", "under_catalyst", "hole_mol_m3",
                             "hf_mol_m3", "h2o2_mol_m3", "si_equivalent_nm_s"))
            for q in range(args.n**2):
                writer.writerow((q%args.n, q//args.n, result["patch"][q],
                                 result["holes"]["top_face"][q],
                                 result["hf"]["bottom_face"][q],
                                 result["oxidant"]["bottom_face"][q],
                                 result["hole_consumption_flux"][q]*
                                 SI_MOLAR_VOLUME/4*1e9))
        print(f"Surface map: {args.csv}")
    if not result["all_converged"] or max(
            result[name]["relative_balance_error"]
            for name in ("holes", "hf", "oxidant")) > 1e-5 or max(
            result["stoichiometry_error"],
            result["oxidant_stoichiometry_error"]) > 1e-5:
        raise SystemExit("Coupled benchmark failed numerical checks")


if __name__ == "__main__":
    main()
