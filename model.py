"""
Dynamical-systems model of a Beta Stirling engine.

State variables
---------------
theta : float   flywheel angle (rad)
omega : float   angular velocity = dθ/dt (rad/s)

Physical setup
--------------
A wide, short cylinder with a hot plate at the bottom (T_H) and a cold
environment at the top (T_L).  Two pistons share the cylinder and connect to
the flywheel via cranks 90° out of phase (displacer leads):

    power piston displacement   x_p(θ) =  r cos θ      (out = positive)
    displacer displacement      x_d(θ) = −r sin θ      (up/cold = positive)

Power piston (sealed): transmits P–V work to the flywheel.
Displacer (semi-permeable): shuttles gas between hot and cold regions;
    exerts no net pressure force on the gas.

Key quantities (ideal gas, instantaneous heat exchange)
-------------------------------------------------------
    Gas temperature  T(θ) = T_mean − (ΔT/2) sin θ

      x_d > 0  →  displacer near cold end  →  gas in hot region  →  T → T_H
      x_d < 0  →  displacer near hot end   →  gas in cold region  →  T → T_L

    Cylinder volume  V(θ) = V₀ + A·r·cos θ

    Gas pressure     P(θ) = P₀ · (1 − ε_T sin θ) / (1 + ε_V cos θ)

      P₀   = n R T_mean / V₀  (mean / atmospheric pressure)
      ε_T  = ΔT / (2 T_mean)  fractional temperature amplitude
      ε_V  = A·r / V₀          fractional volume amplitude

Equation of motion
------------------
From virtual work (τ dθ = F_gas dx_p, dx_p/dθ = −r sin θ):

    τ_gas(θ) = −A·r·sin θ · [P(θ) − P₀]

    I dω/dt = τ_gas(θ) − γ ω

Net work per cycle (first-order in ε_T, ε_V):

    W = π·A·r·P₀·ΔT / (2 T_mean)  > 0 for ΔT > 0

Terminal angular velocity (mean torque = drag):

    ω_∞ ≈ A·r·P₀·ΔT / (4·γ·T_mean)
"""

from __future__ import annotations

import numpy as np
from dataclasses import dataclass
import scipy.integrate


@dataclass
class Params:
    """Physical parameters of the toy LTD Beta Stirling engine.

    Defaults correspond roughly to a 10 cm-diameter, 2 cm-tall cylinder with
    a 5 mm crank radius, a 30 K temperature difference (warm water vs. room
    temperature), and a ~500 g flywheel of 5 cm radius.
    """

    # Thermal
    T_H: float = 330.0   # hot-plate temperature (K)
    T_L: float = 300.0   # cold environment temperature (K)
    P_0: float = 1e5     # mean gas pressure (Pa, ≈ atmospheric)

    # Geometry
    A: float = 7.85e-3   # piston cross-sectional area (m²) — 10 cm diameter
    r: float = 5e-3      # crank radius / piston half-stroke (m)
    V_0: float = 1.57e-4 # dead volume (m³) — 10 cm × 2 cm cylinder

    # Mechanical
    I: float = 5e-4      # flywheel moment of inertia (kg·m²)
    gamma: float = 1.5e-2  # viscous drag coefficient (N·m·s)

    @property
    def T_mean(self) -> float:
        return (self.T_H + self.T_L) / 2.0

    @property
    def V_sw(self) -> float:
        """Swept volume of the power piston (= A·r)."""
        return self.A * self.r

    @property
    def eps_T(self) -> float:
        """Fractional temperature amplitude ΔT / (2 T_mean)."""
        return (self.T_H - self.T_L) / (2.0 * self.T_mean)

    @property
    def eps_V(self) -> float:
        """Fractional volume amplitude V_sw / V₀."""
        return self.V_sw / self.V_0


def gas_pressure(theta: float | np.ndarray, p: Params) -> float | np.ndarray:
    """Gas pressure at flywheel angle theta.

    P(θ) = P₀ · (1 − ε_T sin θ) / (1 + ε_V cos θ)

    Derived from the ideal gas law P V = n R T with T(θ) = T_mean − (ΔT/2) sin θ
    and V(θ) = V₀ + A·r·cos θ.
    """
    return p.P_0 * (1.0 - p.eps_T * np.sin(theta)) / (1.0 + p.eps_V * np.cos(theta))


def gas_torque(theta: float | np.ndarray, p: Params) -> float | np.ndarray:
    """Net torque on the flywheel from gas pressure above atmospheric.

    τ_gas(θ) = −A·r·sin θ · [P(θ) − P₀]

    From virtual work: τ dθ = F_gas dx_p with dx_p/dθ = −r sin θ.
    """
    return -p.A * p.r * np.sin(theta) * (gas_pressure(theta, p) - p.P_0)


def deriv(t: float, state: list[float], p: Params) -> list[float]:
    """RHS of the equations of motion: returns [dθ/dt, dω/dt]."""
    theta, omega = state
    tau = gas_torque(theta, p)
    return [omega, (tau - p.gamma * omega) / p.I]


def steady_state_omega(p: Params) -> float:
    """Approximate terminal angular velocity ω_∞.

    Balances the mean gas torque W/(2π) against viscous drag γ·ω, using the
    exact expression for W derived in README.md:

        W = 2π·A·r·P₀·ε_T·(1 - sqrt(1 - ε_V²)) / ε_V²

    so  ω_∞ ≈ A·r·P₀·ε_T·(1 - sqrt(1 - ε_V²)) / (γ·ε_V²)

    Reduces to A·r·P₀·ΔT / (4·γ·T_mean) as ε_V → 0.
    """
    return (
        p.A * p.r * p.P_0 * p.eps_T
        * (1.0 - np.sqrt(1.0 - p.eps_V**2))
        / (p.gamma * p.eps_V**2)
    )


def simulate(
    t_span: tuple[float, float],
    theta_0: float = 0.0,
    omega_0: float = 0.0,
    params: Params | None = None,
    **kwargs,
) -> scipy.integrate.OdeResult:
    """Integrate the equations of motion; returns a scipy OdeResult."""
    if params is None:
        params = Params()
    return scipy.integrate.solve_ivp(
        deriv,
        t_span,
        [theta_0, omega_0],
        args=(params,),
        dense_output=True,
        **kwargs,
    )
