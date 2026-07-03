"""
Phase portrait of the Stirling engine dynamical system.

The state space is the cylinder S1 x R (flywheel angle theta, angular velocity
omega).  Two qualitatively different behaviours arise depending on flywheel
inertia I:

  Small I (< I_crit ~3.85e-3 kg*m^2): engine stalls.  The stable attractors are
    two fixed points on the omega=0 axis, at the angles where tau_gas first
    crosses zero from positive to negative (~113 deg and ~293 deg).

  Large I (> I_crit): engine runs.  The only stable attractor is a limit cycle
    at omega ~ omega_inf, with omega oscillating as gas torque waxes and wanes.
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

from model import Params, gas_torque, simulate, steady_state_omega


def vector_field(theta_g, omega_g, p: Params):
    TH, OM = np.meshgrid(theta_g, omega_g)
    dth = OM
    dom = (gas_torque(TH, p) - p.gamma * OM) / p.I
    return dth, dom


def trajectory(theta_0, omega_0, t_end, p: Params, n=3000):
    """Integrate; return (theta mod 2pi, omega) with NaN breaks at wrap-around."""
    sol = simulate((0, t_end), theta_0=theta_0, omega_0=omega_0, params=p,
                   t_eval=np.linspace(0, t_end, n))
    th = np.mod(sol.y[0], 2 * np.pi).astype(float)
    om = sol.y[1].astype(float)
    breaks = np.where(np.abs(np.diff(th)) > np.pi)[0] + 1
    return np.insert(th, breaks, np.nan), np.insert(om, breaks, np.nan)


def tau_zeros(p: Params):
    """Return list of (theta, is_stable) for zeros of tau_gas on omega=0."""
    th = np.linspace(0, 2 * np.pi, 50_000)
    tau = gas_torque(th, p)
    result = []
    for i in np.where(np.diff(np.sign(tau)) != 0)[0]:
        a, b = th[i], th[i + 1]
        for _ in range(60):
            m = (a + b) / 2
            if gas_torque(m, p) * gas_torque(a, p) > 0:
                a = m
            else:
                b = m
        th_z = (a + b) / 2
        dtau = (gas_torque(th_z + 1e-4, p) - gas_torque(th_z - 1e-4, p)) / 2e-4
        result.append((th_z, dtau < 0))
    return result


def limit_cycle(p: Params, n_cycles=2):
    """Return (theta, omega) on the limit cycle (settled)."""
    w_inf = steady_state_omega(p)
    T = 2 * np.pi / w_inf
    t0 = 30 * T
    sol = simulate((0, t0 + n_cycles * T),
                   theta_0=np.pi / 2, omega_0=w_inf * 1.2, params=p,
                   t_eval=np.linspace(t0, t0 + n_cycles * T, 2000))
    th = np.mod(sol.y[0], 2 * np.pi).astype(float)
    om = sol.y[1].astype(float)
    breaks = np.where(np.abs(np.diff(th)) > np.pi)[0] + 1
    return np.insert(th, breaks, np.nan), np.insert(om, breaks, np.nan)


def draw_panel(ax, p: Params, title, om_range, ics, t_end,
               show_lc=False):
    w_inf = steady_state_omega(p)
    theta_g = np.linspace(0, 2 * np.pi, 60)
    omega_g = np.linspace(om_range[0], om_range[1], 80)
    dth, dom = vector_field(theta_g, omega_g, p)
    speed = np.hypot(dth, dom)

    ax.streamplot(theta_g, omega_g, dth, dom,
                  density=1.3, color=np.log1p(speed),
                  cmap='Greys', linewidth=0.7, arrowsize=0.7, zorder=1)

    # equilibria on omega=0
    for th_z, stable in tau_zeros(p):
        color = '#cc2222' if stable else '#888'
        marker = 'o' if stable else 's'
        ax.plot(th_z, 0.0, marker, ms=8, color=color, zorder=6,
                markeredgecolor='k', markeredgewidth=0.6)

    # trajectories
    colors = plt.cm.tab10(np.linspace(0, 0.75, len(ics)))
    for (th0, om0), col in zip(ics, colors):
        th_tr, om_tr = trajectory(th0, om0, t_end, p)
        ax.plot(th_tr, om_tr, color=col, lw=1.1, alpha=0.85, zorder=3)
        ax.plot(th0 % (2 * np.pi), om0, 'o', ms=4.5, color=col, zorder=4)

    # limit cycle
    if show_lc:
        th_lc, om_lc = limit_cycle(p)
        ax.plot(th_lc, om_lc, color='#cc2222', lw=2.5, zorder=5)
        ax.axhline(w_inf, color='#cc2222', ls=':', lw=0.9, alpha=0.5)
        ax.text(0.01, w_inf, f'  $\\omega_\\infty \\approx {w_inf:.0f}$ rad/s',
                transform=ax.get_yaxis_transform(), va='bottom',
                fontsize=8, color='#cc2222')

    ax.axhline(0, color='k', lw=0.5, alpha=0.35)
    ax.set_xlim(0, 2 * np.pi)
    ax.set_ylim(*om_range)
    ax.set_xlabel('Flywheel angle $\\theta$ (rad)')
    ax.set_ylabel('Angular velocity $\\omega$ (rad/s)')
    ax.set_title(title, fontsize=10)
    ax.set_xticks([0, np.pi / 2, np.pi, 3 * np.pi / 2, 2 * np.pi])
    ax.set_xticklabels(['$0$', r'$\pi/2$', r'$\pi$', r'$3\pi/2$', r'$2\pi$'])

    # legend
    saddle = mpatches.Patch(facecolor='#888', edgecolor='k', label='Saddle (unstable FP)')
    if show_lc:
        other = mpatches.Patch(facecolor='#cc2222', edgecolor='k', label='Limit cycle')
    else:
        other = mpatches.Patch(facecolor='#cc2222', edgecolor='k', label='Stable FP (stall)')
    ax.legend(handles=[saddle, other], loc='lower right', fontsize=8)


def main() -> None:
    base = Params()
    w_inf = steady_state_omega(base)
    T = 2 * np.pi / w_inf

    p_small = Params(I=5e-5)   # current default — engine stalls
    p_large = Params(I=5e-2)   # heavy flywheel  — engine runs

    ics_small = [
        (0.2,             1.0),
        (np.pi / 2,       0.5),
        (3 * np.pi / 4,   1.5),
        (np.pi,           1.0),
        (3 * np.pi / 2,   0.5),
        (np.pi / 4,      -1.5),
        (5 * np.pi / 4,  -1.5),
    ]
    ics_large = [
        (0.2,            0.0),
        (np.pi / 2,      0.0),
        (np.pi,          0.0),
        (3 * np.pi / 2,  0.0),
        (np.pi / 4,      w_inf * 1.3),
        (np.pi,          w_inf * 1.3),
    ]

    fig, (ax_l, ax_r) = plt.subplots(1, 2, figsize=(13, 5))

    draw_panel(ax_l, p_small,
               title=f'Small flywheel  ($I = {p_small.I:.0e}$ kg·m²): engine stalls',
               om_range=(-70.0, 70.0),
               ics=ics_small,
               t_end=0.15,
               show_lc=False)

    draw_panel(ax_r, p_large,
               title=f'Heavy flywheel  ($I = {p_large.I:.0e}$ kg·m²): engine runs',
               om_range=(-20.0, 20.0),
               ics=ics_large,
               t_end=10 * T,
               show_lc=True)

    fig.suptitle(
        r'Phase portrait: $I\,\mathrm{d}\omega/\mathrm{d}t'
        r'= \tau_\mathrm{gas}(\theta) - \gamma\omega$',
        fontsize=11)
    plt.tight_layout()
    plt.savefig('phase_portrait.png', dpi=150, bbox_inches='tight')
    print('Saved phase_portrait.png')


if __name__ == '__main__':
    main()
