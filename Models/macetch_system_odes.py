# macetch_system_odes.py

import numpy as np
from macetch_constants import *
from macetch_spatial_discretization import create_1d_grid
from macetch_kinetics import (
    calculate_hole_injection_rate,
    calculate_si_oxidation_rate,
    calculate_sio2_etching_rate
)

def macetch_ode_system(t, state_vector, si_thickness, sio2_thickness, solution_gap_thickness):
    """
    Defines the system of ordinary differential equations (ODEs) for the MacEtch process.
    This function returns the time derivatives (dY/dt) for all concentrations.

    The state_vector is organized as:
    [C_h_si_0, C_h_si_1, ..., C_h_si_N_si-1, C_HF_0, C_HF_1, ..., C_HF_N_solution-1]

    Parameters:
    - t (float): Current time.
    - state_vector (np.array): Current state of all concentrations.
    - si_thickness (float): Current thickness of the silicon layer.
    - sio2_thickness (float): Current thickness of the SiO2 layer.
    - solution_gap_thickness (float): The fixed gap size under the gold catalyst where HF diffuses.

    Returns:
    - d_state_dt (np.array): Array of time derivatives for each concentration.
    """
    # 1. Recreate the grid based on current thicknesses
    x_si, x_sio2_solution, dx_si, dx_sio2_solution = create_1d_grid(
        si_thickness, sio2_thickness, solution_gap_thickness
    )

    # Check for numerical stability
    min_dx = 1e-11  # Minimum allowed grid spacing to prevent overflow
    if dx_si < min_dx or dx_sio2_solution < min_dx:
        print(f"Warning: Very small grid spacing detected - dx_si: {dx_si:.2e}, dx_sio2_solution: {dx_sio2_solution:.2e}")
        # Clamp to minimum value to prevent overflow
        dx_si = max(dx_si, min_dx)
        dx_sio2_solution = max(dx_sio2_solution, min_dx)

    # 2. Extract current concentrations from the state vector
    C_h_si = state_vector[:N_si_grid_points]
    C_HF = state_vector[N_si_grid_points:]

    # Initialize derivatives
    dC_h_si_dt = np.zeros_like(C_h_si)
    dC_HF_dt = np.zeros_like(C_HF)

    # --- A. Hole Transport in Silicon (C_h_si) ---

    # Interior points for holes in Si: standard central difference for diffusion
    dC_h_si_dt[1:-1] = D_h_Si * (C_h_si[2:] - 2 * C_h_si[1:-1] + C_h_si[:-2]) / (dx_si**2)

    # Boundary Conditions for Holes in Silicon:
    # At the bottom of the Si substrate (x=0, C_h_si[0]): No flux (Neumann boundary)
    dC_h_si_dt[0] = D_h_Si * 2 * (C_h_si[1] - C_h_si[0]) / (dx_si**2)

    # At the Si-SiO2 interface (top of Si, C_h_si[-1]):
    C_H2O2_at_au_interface = C_H2O2_initial
    hole_injection_flux = calculate_hole_injection_rate(C_H2O2_at_au_interface)

    si_oxidation_flux = calculate_si_oxidation_rate(C_h_si[-1], C_H2O2_initial)

    net_hole_flux_at_si_interface = hole_injection_flux - si_oxidation_flux
    dC_h_si_dt[-1] = D_h_Si * (C_h_si[-2] - C_h_si[-1]) / (dx_si**2) + (net_hole_flux_at_si_interface / dx_si)


    # --- B. HF Transport in Solution Gap (C_HF) ---

    # Interior points for HF in solution gap: standard central difference for diffusion
    dC_HF_dt[1:-1] = D_HF_solution * (C_HF[2:] - 2 * C_HF[1:-1] + C_HF[:-2]) / (dx_sio2_solution**2)

    # Boundary Conditions for HF:
    # At the top of the solution gap (C_HF[0]): Fixed concentration (Dirichlet boundary)
    dC_HF_dt[0] = 0.0

    # At the bottom of the solution gap (C_HF[-1]): HF consumed by etching
    sio2_etching_flux = calculate_sio2_etching_rate(C_HF[-1])

    dC_HF_dt[-1] = D_HF_solution * (C_HF[-2] - C_HF[-1]) / (dx_sio2_solution**2) - (sio2_etching_flux / dx_sio2_solution)

    # --- Diagnostic Prints ---
    # These prints will help trace the values at each sub-step of RK4
    # print(f"  ODE: t={t:.8f}")
    # print(f"  ODE: C_h_si[-1]={C_h_si[-1]:.4e}, C_HF[-1]={C_HF[-1]:.4e}")
    # print(f"  ODE: si_oxidation_flux={si_oxidation_flux:.4e}, sio2_etching_flux={sio2_etching_flux:.4e}")
    # print(f"  ODE: dC_h_si_dt[-1]={dC_h_si_dt[-1]:.4e}, dC_HF_dt[-1]={dC_HF_dt[-1]:.4e}")


    # Combine all derivatives into a single vector
    d_state_dt = np.concatenate((dC_h_si_dt, dC_HF_dt))

    # Check for NaN or infinite values
    if np.any(np.isnan(d_state_dt)) or np.any(np.isinf(d_state_dt)):
        print(f"ERROR: NaN or Inf detected in derivatives at t={t:.8f}")
        print(f"dx_si: {dx_si:.2e}, dx_sio2_solution: {dx_sio2_solution:.2e}")
        print(f"C_h_si range: [{np.min(C_h_si):.2e}, {np.max(C_h_si):.2e}]")
        print(f"C_HF range: [{np.min(C_HF):.2e}, {np.max(C_HF):.2e}]")
        print(f"dC_h_si_dt range: [{np.min(dC_h_si_dt):.2e}, {np.max(dC_h_si_dt):.2e}]")
        print(f"dC_HF_dt range: [{np.min(dC_HF_dt):.2e}, {np.max(dC_HF_dt):.2e}]")
        # Replace NaN/Inf with zeros to prevent crash
        d_state_dt = np.nan_to_num(d_state_dt, nan=0.0, posinf=0.0, neginf=0.0)

    return d_state_dt