# Stirling engine

This is a model of a
[Stirling engine](https://en.wikipedia.org/wiki/Stirling_engine) in the
[Beta](https://en.wikipedia.org/wiki/Stirling_engine#Beta) configuration. See
BACKGROUND.md for further background.

## Engine description

We're focused on a toy engine, similar to the one shown in stirling_engine.png.
It has roughly the following parts, from bottom to top:

- A **hot plate** below the cylinder (e.g. a warm cup of water).
- A **cylinder**, wide but short.
- A **displacer piston** inside the cylinder. It is semi-permeable: working gas
  flows freely past it. Its job is to shuttle gas between the hot (bottom) and
  cold (top) regions of the cylinder.
- A **power piston** (sealed) at the top of the cylinder. Pressure changes in
  the working gas push it up and down, transmitting P–V work to the flywheel.
- A large **flywheel** at the top. Both pistons are connected to it via crank
  arms that are 90° out of phase; the flywheel stores angular momentum to carry
  the engine through the phases where the gas torque is negative.

```
              _______________
             /               \
            /    flywheel     \
           | o   o   o   o   o |
           |         *         |  <- crank (both pistons connect here,
            \                 /       90° out of phase)
             \_______________/
                     |
    _________________|_______________
   |         ________|________       |
   |        |   power piston  |      |  <- sealed; P-V work -> flywheel
   |        |_________________|      |
   |                                 |
   |         cold working space      |  <- T_cold ≈ room temperature
   |                                 |
   |  =============================== |  <- displacer (semi-permeable)
   |                                 |     shuttles gas between spaces
   |          hot working space      |  <- T_hot = T_cold + ΔT
   |                                 |
   |_________________________________|
   |=================================|  <- hot plate (heat source)
```

## Dynamical systems model

State variables: flywheel angle $\theta$ and angular velocity
$\omega = d\theta/dt$.

### Kinematics

Both pistons share a common crank radius $r$ and connect to the flywheel 90° out
of phase, with the displacer leading the power piston:

$$x_p(\theta) = r\cos\theta, \qquad x_d(\theta) = -r\sin\theta \quad \text{(displacer leads by 90°)}$$

Positive $x_p$ means the piston moves outward (volume increases); positive $x_d$
means the displacer is near the cold (top) end of the cylinder.

### Volume

The working gas volume is set by the power piston:

$$V(\theta) = V_0 + Ar\cos\theta$$

where $V_0$ is the dead volume (gas volume at $\theta = \pi/2$) and $A$ is the
piston cross-sectional area. The ratio $\varepsilon_V = Ar/V_0$ is the
fractional volume amplitude.

### Temperature

The displacer controls how much gas is in contact with each plate. When $x_d$ is
positive (displacer near the cold end), gas fills the hot region below it; when
$x_d$ is negative (displacer near the hot plate), gas is in the cold region. The
fraction of gas in the hot region is $f_h = (1 + x_d/r)/2 = (1 - \sin\theta)/2$,
giving an effective gas temperature

$$T(\theta) = T_L + \Delta T \cdot f_h = T_\text{mean} - \frac{\Delta T}{2}\sin\theta$$

with $T_\text{mean} = (T_H + T_L)/2$ and $\Delta T = T_H - T_L$. This gives
$T = T_L$ at $\theta = \pi/2$ (gas cold, displacer at hot end) and $T = T_H$ at
$\theta = 3\pi/2$ (gas hot, displacer at cold end).

### Pressure

Assuming ideal gas and instantaneous heat exchange (quasi-static limit):

$$P(\theta)\,V(\theta) = nRT(\theta)$$

Setting mean pressure $P_0 = nRT_\text{mean}/V_0$:

$$P(\theta) = P_0 \cdot \frac{1 - \varepsilon_T\sin\theta}{1 + \varepsilon_V\cos\theta}$$

where $\varepsilon_T = \Delta T/(2T_\text{mean})$ is the fractional temperature
amplitude.

### Torque and equation of motion

By virtual work, $\tau\,d\theta = F_\text{gas}\,dx_p$, so the net torque the gas
exerts on the flywheel through the power piston is

$$\tau_\text{gas}(\theta) = [P(\theta) - P_0] \cdot A \cdot \frac{dx_p}{d\theta} = -Ar\sin\theta \cdot [P(\theta) - P_0]$$

($P_\text{atm} = P_0$ balances on average; only the fluctuating part does net
work.) The flywheel equation of motion is then

$$\frac{d\theta}{dt} = \omega, \qquad I\frac{d\omega}{dt} = \tau_\text{gas}(\theta) - \gamma\omega$$

where $I$ is the flywheel moment of inertia and $\gamma$ is the viscous drag
coefficient (air resistance, bearing friction, etc.).

### Net work and terminal velocity

Substituting the pressure formula into the work integral:

$$W = \oint \tau_\text{gas}\,d\theta = ArP_0 \int_0^{2\pi} \frac{\sin\theta\,(\varepsilon_T\sin\theta + \varepsilon_V\cos\theta)}{1 + \varepsilon_V\cos\theta}\,d\theta$$

The $\varepsilon_V$ term in the numerator has the form
$\sin\theta\,f(\cos\theta)$, which is a total derivative and integrates exactly
to zero over any full period (for any value of $\varepsilon_V$). This leaves

$$W = ArP_0\,\varepsilon_T \int_0^{2\pi} \frac{\sin^2\theta}{1 + \varepsilon_V\cos\theta}\,d\theta$$

To evaluate the integral exactly, write $\sin^2\theta = 1-\cos^2\theta$ and use
the partial-fraction identity

$$\frac{\cos^2\theta}{1+a\cos\theta} = \frac{\cos\theta}{a} - \frac{1}{a^2} + \frac{1}{a^2(1+a\cos\theta)}$$

together with $\int_0^{2\pi}(1+a\cos\theta)^{-1}d\theta = 2\pi/\sqrt{1-a^2}$ to
obtain

$$\int_0^{2\pi} \frac{\sin^2\theta}{1+\varepsilon_V\cos\theta}\,d\theta = \frac{2\pi\,(1-\sqrt{1-\varepsilon_V^2})}{\varepsilon_V^2}$$

The closed-form result for the net work per cycle is therefore

$$W = \frac{2\pi ArP_0\,\varepsilon_T\,(1 - \sqrt{1-\varepsilon_V^2})}{\varepsilon_V^2} > 0 \quad (\Delta T > 0)$$

This is exact in $\varepsilon_V$ (and linear in $\varepsilon_T$, since $P - P_0$
is linear in $\varepsilon_T$). Expanding for small $\varepsilon_V$:

$$W = \pi ArP_0\,\varepsilon_T\!\left(1 + \frac{\varepsilon_V^2}{4} + O(\varepsilon_V^4)\right)$$

The leading term is the familiar first-order result; the $\varepsilon_V^2/4$
correction is already $\sim$6% at $\varepsilon_V = 0.5$, so it is not always
negligible.

Setting the mean driving torque $W/(2\pi)$ equal to the drag at steady state
gives the terminal angular velocity:

$$\omega_\infty \approx \frac{ArP_0\,\varepsilon_T\,(1-\sqrt{1-\varepsilon_V^2})}{\gamma\,\varepsilon_V^2}$$

which reduces to $ArP_0\Delta T/(4\gamma T_\text{mean})$ as
$\varepsilon_V \to 0$. The flywheel must have enough rotational kinetic energy
to coast through the phases where $\tau_\text{gas} < 0$; increasing $I$ does not
change $\omega_\infty$ but widens the basin of attraction of the limit cycle.

The model is implemented in [model.py](model.py).

#### Comparison to ideal Stirling engine

As discussed in BACKGROUND.md, an ideal Striling engine outputs work per cycle
given by,

$$
W_* = \frac{m}{M} k_B \ln \frac{V_2}{V_1} (T_H - T_L)
$$

This looks quite different from the expression obtained above. But note that
(Taylor-expanding the natural logarithms),

$$
W_* = \frac{m}{M} k_B \ln \frac{1 + \varepsilon_V}{1 - \varepsilon_V} (T_H - T_L) = 2 \frac{m}{M} k_B \varepsilon_V \Delta T + O(\varepsilon_V^3)
$$

while,

$$
W = \pi ArP_0\,\varepsilon_T = \pi A r \left(\frac{m}{M} k_B \frac{T_0}{V_0}\right)\left(\frac{\Delta T}{2 T_0}\right) = \frac{\pi}{2} \frac{m}{M} k_B \Delta T \varepsilon_V
$$

and so,

$$
W = \frac{\pi}{4} W_* +  O(\varepsilon_V^3)
$$

That is, to low order in $\varepsilon_V$, our estimate of the work is about
$\pi/4$ of the ideal engine's work. The difference is because the cycle does not
consist of isothermal and isochoric sections, as assumed in the ideal model. See
pv_diagram.png for a nice illustration of this.

## Phase portraits

The script [phase_portrait.py](phase_portrait.py) integrates the equations of
motion from a variety of initial conditions and plots the resulting flow on the
$(\theta, \omega)$ cylinder (see `phase_portrait.png`).

### Fixed points

Fixed points satisfy $\omega = 0$ and $d\omega/dt = 0$, so $\tau_\text{gas}(\theta) = 0$.
Substituting the pressure formula:

$$\tau_\text{gas}(\theta) = Ar P_0 \frac{\sin\theta\,(\varepsilon_T\sin\theta + \varepsilon_V\cos\theta)}{1 + \varepsilon_V\cos\theta} = 0$$

The denominator is never zero (since $|\varepsilon_V| < 1$), leaving two families:

1. $\sin\theta = 0$, giving $\theta = 0$ and $\theta = \pi$ — the **saddle points**
   where the piston is momentarily stationary ($dV/d\theta = 0$).

2. $\varepsilon_T\sin\theta + \varepsilon_V\cos\theta = 0$, i.e. $P(\theta) = P_0$
   — the **stable fixed points** where the gas pressure returns to its mean
   despite the piston still moving. This gives

$$\tan\theta = -\frac{\varepsilon_V}{\varepsilon_T}$$

whose two solutions in $(0, 2\pi)$ with $\sin\theta \neq 0$ are

$$\theta^* = \pi - \arctan\!\frac{\varepsilon_V}{\varepsilon_T}, \qquad 2\pi - \arctan\!\frac{\varepsilon_V}{\varepsilon_T}$$

For our parameters, $\varepsilon_V/\varepsilon_T \approx 2.39$, so
$\theta^* \approx 113°$ and $293°$.

The four fixed points and their stability:

| $\theta$ | $d\tau_\text{gas}/d\theta$ | character |
|---|---|---|
| $0°$ and $180°$ | positive | **saddle** (unstable) |
| $\pi - \arctan(\varepsilon_V/\varepsilon_T) \approx 113°$ | negative | **stable node / spiral** |
| $2\pi - \arctan(\varepsilon_V/\varepsilon_T) \approx 293°$ | negative | **stable node / spiral** |

### Two dynamical regimes

Whether these fixed points are the final attractors depends on the flywheel
inertia $I$:

**Small $I$ (left panel, $I = 5\times 10^{-5}$ kg·m², current default):** The
flywheel stores too little kinetic energy to coast through the braking phases of
the cycle. The engine **stalls**: trajectories converge to one of the two stable
fixed points at $\approx 113°$ or $\approx 293°$.

**Large $I$ (right panel, $I = 5\times 10^{-2}$ kg·m²):** The flywheel carries
the engine through the braking regions and a stable **limit cycle** is born at
$\omega \approx \omega_\infty$ as an additional attractor.  The stable fixed
points at $113°$ and $293°$ remain stable (the linearised eigenvalues have
negative real parts for all $I > 0$), but their basins of attraction shrink, so
most initial conditions converge to the limit cycle instead.  Just above
$I_\text{crit} \approx 3.85\times 10^{-3}$ kg·m² the $\omega$-oscillation on
the limit cycle is large ($\sim 40\%$); it shrinks as $I$ grows.

### Critical inertia

The transition between the two regimes occurs at the value $I_\text{crit}$ for
which the limit cycle is born.  This is a **heteroclinic bifurcation**: at
$I = I_\text{crit}$, the unstable manifold of the saddle at $\theta = 0$
connects exactly to the saddle at $\theta = \pi$ through the upper half-plane
($\omega > 0$), tracing a critical orbit with $\omega(0) = \omega(\pi) = 0$.

**Exact implicit condition.** Multiply the equation of motion by $\omega$ and
rewrite it as an energy equation:

$$I\frac{d(\omega^2/2)}{d\theta} = \tau_\text{gas}(\theta) - \gamma\omega$$

Integrate along the critical orbit from $\theta = 0$ to $\theta = \pi$:

$$\underbrace{\tfrac{I}{2}\!\left[\omega(\pi)^2 - \omega(0)^2\right]}_{= \;0}
= \underbrace{\int_0^\pi \tau_\text{gas}\,d\theta}_{\Phi(\pi)}
\;-\; \gamma\int_0^\pi \omega^*\,d\theta$$

With both endpoints at $\omega = 0$, this gives

$$\gamma\int_0^\pi \omega^*(\theta)\,d\theta = \Phi(\pi)
\equiv \int_0^\pi \tau_\text{gas}(\theta)\,d\theta$$

The right-hand side, $\Phi(\pi)$, is the net gas work over the first
half-cycle; the left-hand side is the energy dissipated by drag.  Because
$\omega^*$ depends on $I$, this is an implicit condition for $I_\text{crit}$.

**Exact $\gamma^2$ scaling.** Rescale $\omega = (\tau_0/\gamma)\hat\omega$ where
$\tau_0$ is any fixed torque scale derived from the gas cycle (e.g. the torque
amplitude $ArP_0\varepsilon_T$).  The equation of motion becomes

$$\underbrace{\frac{I\tau_0}{\gamma^2}}_{\Lambda}\;\hat\omega\,\frac{d\hat\omega}{d\theta}
= \hat\tau(\theta) - \hat\omega, \qquad \hat\tau = \tau_\text{gas}/\tau_0$$

The dimensionless ratio $\Lambda \equiv I\tau_0/\gamma^2$ is the only parameter.
The heteroclinic orbit condition ($\hat\omega = 0$ at both endpoints) determines
a critical value $\Lambda_*$ that depends only on the *shape* of the normalized
torque profile $\hat\tau(\theta)$, which is fixed by the gas cycle and
independent of $\gamma$.  Therefore $I_\text{crit} = \Lambda_* \gamma^2/\tau_0$,
and

$$\boxed{I_\text{crit} \propto \gamma^2}$$

exactly — confirmed numerically across a factor-of-six range in $\gamma$, with
$I_\text{crit}/\gamma^2 \approx 17.1\;\text{J}^{-1}$ constant to four
significant figures.

**Numerical value.** The constant $\Lambda_*$ has no closed-form expression for
our torque profile; it is found by solving the boundary-value problem
$\omega(0) = \omega(\pi) = 0$ numerically (shooting method):

$$I_\text{crit} \approx 3.85\times 10^{-3}\;\text{kg·m}^2$$

For a solid-disk flywheel of radius 5 cm this corresponds to a mass of $\approx
3$ kg — far heavier than the typical ~50 g toy flywheel.  A real engine
therefore requires a sufficiently massive flywheel relative to its drag
coefficient, consistent with the large, heavy flywheels used in practice.

## Simulation

TODO 4: Use HTML5 (plus JS if necessary) to create a simulation of this
dynamical system, together with a visualization of the motion of the engine.
