# macetch_spatial_discretization.py

import numpy as np
from macetch_constants import * # N_si_grid_points and N_solution_grid_points are imported from here

def create_1d_grid(si_thickness, sio2_thickness, solution_gap_thickness):
    """
    Creates a 1D non-uniform grid for the simulation domain.
    The domain consists of:
    1. Silicon (Si) layer
    2. Silicon Dioxide (SiO2) layer (dynamically growing/etching)
    3. Solution gap under the gold (where HF diffuses)
    4. Gold interface (treated as a boundary between solution gap and Si/SiO2)

    Parameters:
    - si_thickness (float): Current thickness of the silicon layer.
    - sio2_thickness (float): Current thickness of the SiO2 layer.
    - solution_gap_thickness (float): The fixed gap size under the gold catalyst where HF diffuses.

    Returns:
    - x_si (np.array): Grid points for the silicon domain.
    - x_sio2_solution (np.array): Grid points for the solution gap domain.
    - dx_si (float): Grid spacing in the silicon domain.
    - dx_sio2_solution (float): Grid spacing in the solution gap domain.
    """
    # Define the extent of each region based on current thicknesses
    # We'll set the bottom of the Si as x=0.

    # Silicon domain: from 0 to si_thickness
    # The clamping for si_thickness should ideally happen *before* calling this function
    # in the solver, but this acts as a final safeguard.
    if si_thickness < 0:
        si_thickness = 0.0 # Clamp to zero to prevent negative dx

    x_si = np.linspace(0, si_thickness, N_si_grid_points) # N_si_grid_points is from macetch_constants
    dx_si = x_si[1] - x_si[0]

    # Solution gap domain (under gold): Always spans the fixed solution gap thickness
    # regardless of SiO2 thickness, to maintain consistent grid spacing
    x_sio2_solution = np.linspace(
        0,  # Start at 0 for the solution gap coordinates
        solution_gap_thickness,  # End at the solution gap thickness
        N_solution_grid_points # N_solution_grid_points is from macetch_constants
    )
    dx_sio2_solution = x_sio2_solution[1] - x_sio2_solution[0]

    # Diagnostic print to check dx values and raise error if problematic
    if N_si_grid_points > 1 and dx_si <= 0:
        raise ValueError(f"Spatial step (dx_si) is zero or negative! dx_si={dx_si:.2e}. Current Si thickness: {si_thickness*1e9:.2f} nm")
    if N_solution_grid_points > 1 and dx_sio2_solution <= 0:
        raise ValueError(f"Spatial step (dx_sio2_solution) is zero or negative! dx_sio2_solution={dx_sio2_solution:.2e}. Current SiO2-Solution gap thickness: {solution_gap_thickness*1e9:.2f} nm")

    # Additional numerical stability check: prevent extremely small grid spacings
    min_dx = 1e-12  # Minimum allowed grid spacing (1 pm)
    if dx_si < min_dx:
        print(f"Warning: dx_si ({dx_si:.2e}) is very small. Si thickness: {si_thickness*1e9:.2f} nm")
        # Consider reducing N_si_grid_points or stopping simulation
    if dx_sio2_solution < min_dx:
        print(f"Warning: dx_sio2_solution ({dx_sio2_solution:.2e}) is very small. Solution gap: {solution_gap_thickness*1e9:.2f} nm")
        # Consider reducing N_solution_grid_points or stopping simulation
        raise ValueError(f"Spatial step (dx_sio2_solution) is zero or negative! dx_sio2_solution={dx_sio2_solution:.2e}. Current SiO2-Solution gap thickness: {solution_gap_thickness*1e9:.2f} nm")

    return x_si, x_sio2_solution, dx_si, dx_sio2_solution