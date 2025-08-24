# hole_diffusion_fem.py

from dolfin import * # Conceptual import for FEniCS
from macetch_constants import * # Import constants

# This file conceptually defines the variational problem for hole transport
# in the silicon (and potentially gold) domain.

def define_hole_diffusion_problem(
    V_h, # Function space for hole concentration
    dt,  # Time step
    mesh, # The computational mesh (conceptual)
    boundary_markers, # Marked boundaries (conceptual)
    ds_interface, # Measure for interface integration (conceptual)
    u_h_prev_solution # Previous time step solution for hole concentration (dolfin.Function)
):
    """
    Conceptually defines the variational problem for time-dependent hole diffusion.

    Equation (simplified for a single domain, e.g., Silicon):
    dH/dt - D_h_Si * div(grad(H)) = 0 (in the bulk Si)

    Boundary Conditions:
    1. At Au-Si interface (top of Si under gold): Hole injection flux (Neumann)
       -D_h_Si * grad(H) . n = R_injection (from H2O2 reduction)
       R_injection = k_H2O2_reduction * C_H2O2_interface (assuming C_H2O2_interface is known)

    2. At Si-SiO2 interface (if SiO2 layer is present): Hole consumption flux (Neumann/Robin)
       -D_h_Si * grad(H) . n = -R_oxidation (sink term, negative flux out of Si)
       R_oxidation = k_Si_oxidation * H_interface * C_H2O2_interface (simplified)

    3. At bottom of Si substrate: No flux (Neumann)
       -D_h_Si * grad(H) . n = 0

    Parameters:
    - V_h (FunctionSpace): The finite element function space for hole concentration.
    - dt (float): Time step.
    - mesh: The computational mesh (dolfin.Mesh).
    - boundary_markers: MeshFunction marking boundaries (dolfin.MeshFunction).
    - ds_interface: Measure for integration over marked boundaries (dolfin.Measure).
    - u_h_prev_solution (dolfin.Function): The hole concentration from the previous time step.

    Returns:
    - F_h (Form): The variational form for the hole transport problem.
    - u_h (TrialFunction): The current time step solution variable.
    """

    print("\n--- Defining Hole Diffusion FEM Problem ---")

    # Define trial and test functions for hole concentration
    u_h = TrialFunction(V_h) # Current time step solution
    v_h = TestFunction(V_h)
    u_h_n = u_h_prev_solution # Previous time step solution

    # Diffusion coefficient (assuming it's constant within the Si domain)
    D_h = Constant(D_h_Si)

    # Variational Problem for Time-Dependent Diffusion (Implicit Euler)
    # (u - u_n)/dt * v * dx + D * grad(u) . grad(v) * dx = 0
    # Rearranging:
    # F_h = ((u_h - u_h_n) / dt) * v_h * dx + D_h * dot(grad(u_h), grad(v_h)) * dx

    # Define the left-hand side (LHS) and right-hand side (RHS) for the linear system A*u = b
    # a(u, v) = L(v)
    a_h = (u_h * v_h * dx + dt * D_h * dot(grad(u_h), grad(v_h)) * dx)
    L_h = u_h_n * v_h * dx

    # --- Add Boundary Conditions as Source/Sink Terms to L_h ---

    # 1. Hole injection flux at Au-Si interface (Source term)
    # This is a Neumann boundary condition. The integral of flux * test_function over the boundary
    # is added to the RHS (L_h).
    # Assume 'au_si_interface_tag' is the marker for this boundary.
    # The flux is R_injection = k_H2O2_reduction * C_H2O2_interface
    # For simplicity, we assume C_H2O2_interface is constant C_H2O2_initial.
    R_injection_flux = k_H2O2_reduction * C_H2O2_initial # mol/(m^2 s)
    # L_h += dt * R_injection_flux * v_h * ds_interface(au_si_interface_tag) # Conceptual
    print(f"  Conceptual: Adding hole injection flux (source) at Au-Si interface. Flux: {R_injection_flux:.2e} mol/(m^2 s)")

    # 2. Hole consumption flux at Si-SiO2 interface (Sink term)
    # This is also a Neumann boundary condition, but acts as a sink.
    # Assume 'si_sio2_interface_tag' is the marker for this boundary.
    # The flux is R_oxidation = k_Si_oxidation * H_interface * C_H2O2_interface
    # This term depends on the unknown H_interface (u_h at the boundary), so it's a Robin-like condition
    # or part of the non-linear solver if H2O2 also diffuses.
    # For now, let's treat it as a sink that depends on u_h at the interface.
    # This means it would be on the LHS (a_h) if implicitly handled, or RHS if explicitly.
    # Let's assume an explicit treatment for simplicity in this conceptual example.
    # R_oxidation_flux = k_Si_oxidation * u_h * C_H2O2_initial # This would be u_h at the boundary
    # L_h -= dt * R_oxidation_flux * v_h * ds_interface(si_sio2_interface_tag) # Conceptual
    print("  Conceptual: Adding hole consumption flux (sink) at Si-SiO2 interface.")

    # 3. No flux at bottom of Si substrate (Neumann BC = 0)
    # This term is naturally handled by integration by parts if no other flux is specified.
    print("  Conceptual: No flux boundary condition at the bottom of Si substrate.")

    # Define the overall variational problem: Find u_h such that a_h(u_h, v_h) = L_h(v_h) for all v_h
    F_h = a_h - L_h

    print("  Hole diffusion problem conceptually defined.")
    return F_h, u_h # Return the form and the TrialFunction
