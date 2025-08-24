# macetch_solver.py

import numpy as np
from macetch_constants import *
from macetch_spatial_discretization import create_1d_grid
from macetch_kinetics import calculate_si_etch_velocity, calculate_sio2_layer_change_rate, calculate_si_oxidation_rate, calculate_sio2_etching_rate
from macetch_system_odes import macetch_ode_system

def runge_kutta_4(func, t, y, dt, *args):
    """
    Implements the 4th order Runge-Kutta method.

    Parameters:
    - func (callable): The function defining the ODE system (dy/dt = func(t, y, *args)).
    - t (float): Current time.
    - y (np.array): Current state vector.
    - dt (float): Time step.
    - *args: Additional arguments to pass to func.

    Returns:
    - y_next (np.array): State vector at t + dt.
    """
    k1 = dt * func(t, y, *args)
    k2 = dt * func(t + 0.5 * dt, y + 0.5 * k1, *args)
    k3 = dt * func(t + 0.5 * dt, y + 0.5 * k2, *args)
    k4 = dt * func(t + dt, y + k3, *args)
    y_next = y + (k1 + 2*k2 + 2*k3 + k4) / 6
    return y_next

def run_macetch_simulation_rk4():
    """
    Runs the MacEtch simulation using FDM for spatial discretization
    and RK4 for time integration.
    """
    print("Starting MacEtch simulation with FDM-RK4...")
    print(f"Simulation parameters: dt = {dt} s, T_end = {T_end} s")

    # --- Initial State ---
    # Initial thicknesses
    current_si_thickness = si_substrate_thickness_initial
    current_sio2_thickness = 0.0 # Start with no SiO2 layer
    # The solution gap under the gold is assumed constant
    solution_gap_thickness = solution_gap_thickness_fixed # Use the fixed value from constants

    # Create initial grid to get dx values
    x_si, x_sio2_solution, dx_si, dx_sio2_solution = create_1d_grid(
        current_si_thickness, current_sio2_thickness, solution_gap_thickness
    )
    print(f"Initial dx_si: {dx_si*1e9:.2f} nm, dx_sio2_solution: {dx_sio2_solution*1e9:.2f} nm")


    # Initial concentrations
    # Holes in Si: Assume a very small positive value initially to avoid division by zero or NaN issues
    C_h_si_initial = np.full(N_si_grid_points, 1.0e-10) # Small positive initial concentration
    # HF in solution gap: Assume uniform initial concentration (Dirichlet BC at top will maintain C_HF_initial)
    C_HF_initial_profile = np.full(N_solution_grid_points, C_HF_initial) # Uniform initial concentration

    # Combine into initial state vector
    state_vector = np.concatenate((C_h_si_initial, C_HF_initial_profile))

    # --- Data Storage for Results ---
    time_points = [0.0]
    si_thickness_history = [current_si_thickness]
    sio2_thickness_history = [current_sio2_thickness]
    hole_concentration_history = [C_h_si_initial.copy()]
    hf_concentration_history = [C_HF_initial_profile.copy()]

    # --- Time Stepping Loop (RK4) ---
    t = 0.0
    step = 0
    while t < T_end:
        # Pass current thicknesses to the ODE system
        args = (current_si_thickness, current_sio2_thickness, solution_gap_thickness)

        # Perform one RK4 step
        state_vector_next = runge_kutta_4(macetch_ode_system, t, state_vector, dt, *args)

        # --- CRITICAL: CLAMP CONCENTRATIONS TO BE NON-NEGATIVE ---
        # This prevents negative concentrations from propagating and causing NaNs
        state_vector_next[state_vector_next < 0] = 0.0

        # Update state vector
        state_vector = state_vector_next

        # Extract current concentrations for boundary conditions and interface update
        C_h_si_current = state_vector[:N_si_grid_points]
        C_HF_current = state_vector[N_si_grid_points:]

        # --- Update Interface Position (SiO2 layer) ---
        # Need concentrations at the interfaces for rate calculations
        # Assuming C_H2O2_initial is available at the Si-SiO2 interface for oxidation
        # C_h_si_interface is C_h_si_current[-1]
        # C_HF_interface is C_HF_current[-1]

        # Calculate fluxes at the interface (using current concentrations)
        si_oxidation_flux = calculate_si_oxidation_rate(C_h_si_current[-1], C_H2O2_initial)
        sio2_etching_flux = calculate_sio2_etching_rate(C_HF_current[-1])

        # Calculate silicon etch velocity
        si_etch_velocity = calculate_si_etch_velocity(si_oxidation_flux)

        # Calculate SiO2 layer thickness change rate
        sio2_layer_change_rate = calculate_sio2_layer_change_rate(si_oxidation_flux, sio2_etching_flux)

        # Update SiO2 thickness and Si thickness
        current_sio2_thickness += sio2_layer_change_rate * dt
        current_si_thickness -= si_etch_velocity * dt # Si thickness reduces due to etching

        # --- CRITICAL CLAMPING FOR THICKNESSES ---
        # Ensure thicknesses never go negative AFTER they are updated
        if current_sio2_thickness < 0:
            current_sio2_thickness = 0.0
        if current_si_thickness < 0:
            current_si_thickness = 0.0


        # Update time
        t += dt
        step += 1

        # Store results and print periodically
        if step % 1000 == 0 or t >= T_end - dt: # Print every 1000 steps or at the end
            print(f"Step: {step}, Time: {t:.8f} s, Si Thickness: {current_si_thickness*1e6:.4f} um, "
                  f"SiO2 Thickness: {current_sio2_thickness*1e9:.4f} nm")
            # Also print the current fluxes and velocities for debugging
            print(f"  Si Oxidation Flux: {si_oxidation_flux:.4e} mol/(m^2 s), SiO2 Etching Flux: {sio2_etching_flux:.4e} mol/(m^2 s)")
            print(f"  Si Etch Vel: {si_etch_velocity*1e9:.4e} nm/s, SiO2 Change Rate: {sio2_layer_change_rate*1e9:.4e} nm/s")
            time_points.append(t)
            si_thickness_history.append(current_si_thickness)
            sio2_thickness_history.append(current_sio2_thickness)
            hole_concentration_history.append(C_h_si_current.copy())
            hf_concentration_history.append(C_HF_current.copy())

    print("\nMacEtch simulation with FDM-RK4 finished.")
    print(f"Final Si Thickness: {current_si_thickness*1e6:.4f} um")
    print(f"Final SiO2 Thickness: {current_sio2_thickness*1e9:.4f} nm")

    # You can return these histories for plotting or further analysis
    return {
        "time": np.array(time_points),
        "si_thickness": np.array(si_thickness_history),
        "sio2_thickness": np.array(sio2_thickness_history),
        "hole_concentrations": hole_concentration_history,
        "hf_concentrations": hf_concentration_history,
    }

# To run the simulation:
if __name__ == "__main__":
    results = run_macetch_simulation_rk4()
    # Example of accessing results:
    # print(results["time"])
    # print(results["si_thickness"])