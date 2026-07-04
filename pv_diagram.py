"""P–V diagram: sinusoidal model cycle vs. ideal Stirling cycle."""

import numpy as np
import matplotlib.pyplot as plt

from model import Params, gas_pressure


def ideal_stirling_pv(p: Params, n: int = 400):
    """Four-stage ideal Stirling cycle, traversed clockwise in P–V space.

    Stage 1: Isothermal expansion at T_H  (V_min → V_max)
    Stage 2: Isochoric cooling at V_max   (T_H → T_L)
    Stage 3: Isothermal compression at T_L (V_max → V_min)
    Stage 4: Isochoric heating at V_min   (T_L → T_H)
    """
    V_min = p.V_0 - p.V_sw
    V_max = p.V_0 + p.V_sw
    nR = p.P_0 * p.V_0 / p.T_mean

    V_rng = np.linspace(V_min, V_max, n)

    V1, P1 = V_rng,             nR * p.T_H / V_rng           # expand at T_H
    V2, P2 = np.full(n, V_max), nR * np.linspace(p.T_H, p.T_L, n) / V_max
    V3, P3 = V_rng[::-1],       nR * p.T_L / V_rng[::-1]    # compress at T_L
    V4, P4 = np.full(n, V_min), nR * np.linspace(p.T_L, p.T_H, n) / V_min

    return (np.concatenate([V1, V2, V3, V4]),
            np.concatenate([P1, P2, P3, P4]))


def arrow_at(ax, xs, ys, frac, color):
    """Draw a direction arrow at fractional position frac along (xs, ys)."""
    i = int(frac * (len(xs) - 2))
    ax.annotate('',
                xy=(xs[i + 1], ys[i + 1]), xytext=(xs[i], ys[i]),
                arrowprops=dict(arrowstyle='->', color=color, lw=1.5))


def main() -> None:
    p = Params()
    nR = p.P_0 * p.V_0 / p.T_mean

    # ── model cycle ────────────────────────────────────────────────────────
    theta = np.linspace(0, 2 * np.pi, 1200)
    V_mod = (p.V_0 + p.V_sw * np.cos(theta)) * 1e6   # cm³
    P_mod = gas_pressure(theta, p) * 1e-3              # kPa

    # ── ideal Stirling cycle ───────────────────────────────────────────────
    V_ideal_si, P_ideal_si = ideal_stirling_pv(p)
    V_ideal = V_ideal_si * 1e6   # cm³
    P_ideal = P_ideal_si * 1e-3  # kPa

    # ── reference isotherms ────────────────────────────────────────────────
    V_ref = np.linspace((p.V_0 - p.V_sw) * 0.88, (p.V_0 + p.V_sw) * 1.12, 300)
    P_TH = nR * p.T_H / V_ref * 1e-3   # kPa
    P_TL = nR * p.T_L / V_ref * 1e-3
    V_ref_cm3 = V_ref * 1e6

    # ── plot ───────────────────────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(7, 5))

    # faint reference isotherms
    ax.plot(V_ref_cm3, P_TH, color='#b33', lw=0.9, ls=':', alpha=0.55)
    ax.plot(V_ref_cm3, P_TL, color='#33b', lw=0.9, ls=':', alpha=0.55)

    # isotherm labels at the right edge of the plot
    ax.text(V_ref_cm3[-1], P_TH[-1], f'  $T_H = {p.T_H:.0f}$ K',
            color='#b33', va='center', fontsize=9)
    ax.text(V_ref_cm3[-1], P_TL[-1], f'  $T_L = {p.T_L:.0f}$ K',
            color='#33b', va='center', fontsize=9)

    # shaded enclosed areas (= net work per cycle)
    ax.fill(V_ideal, P_ideal, alpha=0.08, color='#c33')
    ax.fill(V_mod,   P_mod,   alpha=0.10, color='#33c')

    # ideal Stirling cycle
    ax.plot(V_ideal, P_ideal, color='#c33', lw=1.6, ls='--',
            label='Simple thermodynamic model')
    for frac in [0.08, 0.35, 0.60, 0.85]:
        arrow_at(ax, V_ideal, P_ideal, frac, '#c33')

    # sinusoidal model cycle
    ax.plot(V_mod, P_mod, color='#33c', lw=2.0,
            label='Dynamical systems model')
    for frac in [0.10, 0.35, 0.60, 0.85]:
        arrow_at(ax, V_mod, P_mod, frac, '#33c')

    ax.set_xlabel('Volume (cm³)')
    ax.set_ylabel('Pressure (kPa)')
    ax.set_title('P–V diagram: dynamical system vs simple thermodynamic model')
    ax.legend(loc='upper right')
    plt.tight_layout()
    plt.savefig('pv_diagram.png', dpi=150, bbox_inches='tight')
    print('Saved pv_diagram.png')


if __name__ == '__main__':
    main()
