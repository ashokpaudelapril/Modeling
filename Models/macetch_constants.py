# macetch_constants.py

# --- Physical Constants ---
k_B = 1.380649e-23  # Boltzmann constant (J/K)
q = 1.602176634e-19  # Elementary charge (C)
T = 298.15  # Temperature (K) - 25 degrees Celsius

# --- Material Properties ---
# Silicon (Si)
D_h_Si = 1.0e-6  # Hole diffusion coefficient in silicon (m^2/s)
rho_Si_atoms = 5e28  # Approx. atoms per cubic meter in Si (for conceptual understanding, not directly used for etch velocity)
M_Si = 0.0280855 # Molar mass of Si (kg/mol)
rho_Si = 2330 # Density of Si (kg/m^3)
V_m_Si = M_Si / rho_Si # Molar volume of Si (m^3/mol)

# Silicon Dioxide (SiO2)
rho_SiO2 = 2200  # Density of SiO2 (kg/m^3)
M_SiO2 = 0.06008  # Molar mass of SiO2 (kg/mol)
V_m_SiO2 = M_SiO2 / rho_SiO2 # Molar volume of SiO2 (~2.73e-5 m^3/mol)

# Solution Properties
C_H2O2_initial = 1.0e-3  # Initial concentration of H2O2 in solution (mol/m^3 or M)
C_HF_initial = 1.0e-2  # Initial concentration of HF in solution (mol/m^3 or M) - Increased slightly
D_HF_solution = 1.0e-9  # Diffusion coefficient of HF in solution (m^2/s)

# --- Kinetic Parameters (Rate Constants) ---
k_H2O2_reduction = 1.0e-5 # m/s
k_Si_oxidation = 1.0e-10 # m^4/(mol s)
k_SiO2_etching = 1.0e-6 # m/s

# --- Geometric Parameters (for 1D FDM) ---
gold_thickness = 100e-9  # 100 nm (This will be a boundary condition location)
si_substrate_thickness_initial = 100e-6 # 100 um (Initial Si thickness)
solution_gap_thickness_fixed = gold_thickness # The fixed gap size under the gold catalyst where HF diffuses.

# --- FDM Grid Parameters ---
N_si_grid_points = 50  # Reduced from 100 to prevent very small dx
N_solution_grid_points = 20  # Reduced from 50 to prevent very small dx

# --- Time stepping parameters ---
dt = 1.0e-7  # s, increased time step from 1e-8 for stability
T_end = 1.0e-3  # s, reduced total simulation time from 1e-2 for testing