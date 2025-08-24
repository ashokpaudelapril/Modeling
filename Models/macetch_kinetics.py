# macetch_kinetics.py

from macetch_constants import *
import numpy as np

def calculate_hole_injection_rate(C_H2O2_surface):
    """
    Calculates the rate of hole injection from H2O2 reduction on gold.
    This is a flux (moles/area/time) into the gold/silicon interface.
    Assumed to be first order with respect to H2O2 concentration at the surface.

    Parameters:
    - C_H2O2_surface (float): Concentration of H2O2 at the gold-solution interface.

    Returns:
    - rate_holes_injected (float): Flux of holes injected (mol/(m^2 s)).
    """
    # Rate = k_H2O2_reduction * C_H2O2_surface
    # This rate is a flux, so it has units of mol/(m^2 s)
    return k_H2O2_reduction * C_H2O2_surface

def calculate_si_oxidation_rate(C_h_si_interface, C_H2O2_interface):
    """
    Calculates the rate of silicon oxidation at the Si-SiO2 interface.
    This rate represents the consumption of Si and formation of SiO2.
    Assumed to depend on hole concentration at the interface and H2O2 concentration.

    Parameters:
    - C_h_si_interface (float): Hole concentration at the Si-SiO2 interface.
    - C_H2O2_interface (float): H2O2 concentration at the Si-SiO2 interface.

    Returns:
    - rate_si_oxidation (float): Rate of Si consumption (mol/(m^2 s)).
    """
    # Simplified rate law: k * [Holes] * [H2O2]
    # This rate is a flux, so it has units of mol/(m^2 s)
    return k_Si_oxidation * C_h_si_interface * C_H2O2_interface

def calculate_sio2_etching_rate(C_HF_interface):
    """
    Calculates the rate of SiO2 etching by HF at the SiO2-solution interface.
    This rate represents the consumption of SiO2.
    Assumed to be first order with respect to HF concentration at the surface.

    Parameters:
    - C_HF_interface (float): Concentration of HF at the SiO2-solution interface.

    Returns:
    - rate_sio2_etching (float): Rate of SiO2 consumption (mol/(m^2 s)).
    """
    # Rate = k_SiO2_etching * C_HF_interface
    # This rate is a flux, so it has units of mol/(m^2 s)
    return k_SiO2_etching * C_HF_interface

def calculate_si_etch_velocity(si_oxidation_flux):
    """
    Calculates the velocity at which the silicon substrate is etched.
    This is directly related to the silicon oxidation flux.
    A positive value indicates etching (reduction in Si thickness).
    """
    # Convert molar flux of Si consumption to velocity (m/s)
    # Flux (mol/m^2 s) * Molar_Volume_Si (m^3/mol) = Velocity (m/s)
    return si_oxidation_flux * V_m_Si

def calculate_sio2_layer_change_rate(si_oxidation_flux, sio2_etching_flux):
    """
    Calculates the net rate of change of the SiO2 layer thickness.
    Positive for growth, negative for etching.
    """
    sio2_formation_velocity = si_oxidation_flux * V_m_SiO2
    sio2_etching_velocity = sio2_etching_flux * V_m_SiO2
    return sio2_formation_velocity - sio2_etching_velocity