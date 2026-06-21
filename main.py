"""Print key parameters and derived quantities for the Stirling engine model."""

import numpy as np
from model import Params, steady_state_omega


def main() -> None:
    p = Params()

    print("=== Stirling engine model ===")
    print(f"  Temperature difference  ΔT   = {p.T_H - p.T_L:.1f} K")
    print(f"  Fractional temp amp     ε_T  = {p.eps_T:.4f}")
    print(f"  Fractional volume amp   ε_V  = {p.eps_V:.4f}")
    print()

    W = (2 * np.pi * p.A * p.r * p.P_0 * p.eps_T
         * (1 - np.sqrt(1 - p.eps_V**2)) / p.eps_V**2)
    print(f"  Net work per cycle  W = {W:.4f} J")

    omega_inf = steady_state_omega(p)
    print(f"  Terminal speed    ω_∞ = {omega_inf:.2f} rad/s  ({omega_inf / (2*np.pi):.2f} Hz)")


if __name__ == "__main__":
    main()
