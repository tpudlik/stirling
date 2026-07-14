"""
Compute the critical flywheel moment of inertia I_crit at which the Stirling
engine limit cycle is born (heteroclinic bifurcation).

At I = I_crit the unstable manifold of the saddle at θ = 0 connects exactly to
the saddle at θ = π through the upper half-plane, tracing a "critical orbit"
with ω(0) = ω(π) = 0.  Integrating the energy equation along this orbit,

    I d(ω²/2)/dθ = τ_gas(θ) − γω,

gives the implicit condition (see engine.md §Critical inertia):

    γ ∫₀^π ω*(θ) dθ = Φ(π),     Φ(θ) ≡ ∫₀^θ τ_gas dφ.

Shooting method
---------------
Near (θ, ω) = (0, 0) the linearised dynamics on the unstable manifold give
ω ≈ c·θ, where c satisfies  Ic² + γc − k = 0  with k = dτ_gas/dθ|_{θ=0}:

    c = (−γ + √(γ² + 4Ik)) / (2I)

Starting from E(θ_init) = ½Ic²θ_init² we integrate the ODE forward and
bisect on I until E(π) = 0.
"""

import numpy as np
from scipy.integrate import solve_ivp

from model import Params, gas_torque


# ---------------------------------------------------------------------------
# Shooting
# ---------------------------------------------------------------------------

def _unstable_manifold_slope(I: float, p: Params, dth: float = 1e-7) -> float:
    """Linearised ω/θ on the unstable manifold at the saddle (θ=0, ω=0)."""
    k = (gas_torque(dth, p) - gas_torque(-dth, p)) / (2 * dth)
    return (-p.gamma + np.sqrt(p.gamma**2 + 4 * I * k)) / (2 * I)


def energy_at_pi(I: float, p: Params, theta_init: float = 1e-4) -> float:
    """
    Integrate dE/dθ = τ_gas(θ) − γ√(2E/I) from θ_init to π, starting on the
    unstable manifold.

    Returns E(π) ≥ 0 if the orbit reaches π, or −1 (sentinel) if it stalls
    (E decreases to 0) strictly before π.
    """
    c = _unstable_manifold_slope(I, p)
    E0 = 0.5 * I * c**2 * theta_init**2

    def rhs(theta, E):
        omega = np.sqrt(max(2.0 * E[0] / I, 0.0))
        return [gas_torque(theta, p) - p.gamma * omega]

    def stall_event(theta, E):
        return E[0]
    stall_event.terminal = True
    stall_event.direction = -1  # only trigger when E decreases through 0

    sol = solve_ivp(
        rhs, (theta_init, np.pi), [E0],
        events=stall_event, max_step=1e-3, rtol=1e-8, atol=1e-12,
    )

    # Stalled strictly before π → orbit doesn't connect the two saddles
    if sol.t_events[0].size and sol.t_events[0][-1] < np.pi - 1e-6:
        return -1.0

    return float(sol.y[0, -1])


def find_i_crit(p: Params, i_lo: float = 1e-6, i_hi: float = 10.0,
                n_iter: int = 50) -> float:
    """
    Bisect on I (geometric midpoint) to find I_crit where energy_at_pi
    changes sign from ≤ 0 (orbit stalls) to > 0 (orbit reaches π).
    """
    if energy_at_pi(i_lo, p) > 0:
        raise ValueError(f"i_lo = {i_lo} is already above I_crit")
    if energy_at_pi(i_hi, p) < 0:
        raise ValueError(f"i_hi = {i_hi} is below I_crit")

    for _ in range(n_iter):
        i_mid = np.sqrt(i_lo * i_hi)
        if energy_at_pi(i_mid, p) <= 0:
            i_lo = i_mid
        else:
            i_hi = i_mid

    return np.sqrt(i_lo * i_hi)


# ---------------------------------------------------------------------------
# Approximate formula (zero-drag orbit)
# ---------------------------------------------------------------------------

def approx_i_crit(p: Params, n: int = 20_000) -> float:
    """
    Closed-form estimate from replacing ω*(θ) with the drag-free approximation
    √(2Φ(θ)/I) in the energy-balance condition:

        I_crit ≈ 2γ² (∫₀^π √Φ(θ) dθ)² / Φ(π)²

    Overestimates by ≈ 2× because drag slows the real orbit below the
    conservative prediction.
    """
    th = np.linspace(0, np.pi, n)
    tau = gas_torque(th, p)
    dth = th[1] - th[0]
    Phi = np.concatenate([[0.0], np.cumsum(0.5 * (tau[:-1] + tau[1:]) * dth)])
    integral = np.trapezoid(np.sqrt(np.maximum(Phi, 0.0)), th)
    return 2 * p.gamma**2 * integral**2 / Phi[-1] ** 2


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    p = Params()

    print("=== Critical moment of inertia ===\n")

    i_exact = find_i_crit(p)
    i_approx = approx_i_crit(p)

    print(f"  Exact  (shooting):   I_crit = {i_exact:.5e} kg·m²")
    print(f"  Approx (zero-drag):  I_crit = {i_approx:.5e} kg·m²"
          f"   ({i_approx / i_exact:.3f}× exact)")
    print(f"  I_crit / γ²        = {i_exact / p.gamma**2:.4f} J⁻¹")

    # Equivalent solid-disk flywheel (I = MR²/2)
    R = 0.05  # m  (5 cm radius, matching the default flywheel size)
    M_equiv = 2 * i_exact / R**2
    print(f"\n  Equivalent solid disk (R = {R*100:.0f} cm): M_crit = {M_equiv*1e3:.1f} g")
    print(f"  Default flywheel: I = {p.I:.1e} kg·m²  "
          f"({'below' if p.I < i_exact else 'above'} I_crit"
          f" → engine {'stalls' if p.I < i_exact else 'runs'})")

    # Verify I_crit ∝ γ² scaling
    print("\n=== I_crit ∝ γ² scaling ===\n")
    print(f"  {'γ (N·m·s)':>12}  {'I_crit (kg·m²)':>16}  {'I_crit/γ² (J⁻¹)':>17}")
    print(f"  {'-'*12}  {'-'*16}  {'-'*17}")
    for gam in [0.005, 0.010, 0.015, 0.020, 0.030]:
        ic = find_i_crit(Params(gamma=gam))
        print(f"  {gam:12.3f}  {ic:16.5e}  {ic / gam**2:17.4f}")


if __name__ == "__main__":
    main()
