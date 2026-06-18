# Background: Stirling engine

A machine for converting a temperature difference into mechanical work. More
formally, a type of closed-cycle external combustion engine.

## Theory

The basic principle behind its operation is that the change in the internal
energy of a gas associated with compression is greater at high than at low
temperature. This implies that if a piston compresses a gas when the gas is cold
and decompresses it when it is hot, the gas will on net do work on the piston. A
simple quantitative model of this is a
[four-stage cycle](https://en.wikipedia.org/wiki/Stirling_engine#Theory)
(isothermal compression, isovolumetric heating, isothermal expansion,
isovolumetric cooling). This leads to the following estimate for the amount of
work done by the engine per cycle:

$$
W = n k_B \ln \frac{V_2}{V_1} (T_H - T_L)
$$

where $n$ is the number of moles of the gas. This can more usefully be
reexpressed as,

$$
W = \frac{m}{M} k_B \ln \frac{V_2}{V_1} (T_H - T_L)
$$

where $m$ is the mass of the gas and $M$ the
[molar mass](https://en.wikipedia.org/wiki/Molar_mass). (This form makes it
clear that lighter gases, such as hydrogen and helium, lead to more powerful
engines.) For a derivation, see D. Haywood,
[An Introduction to Stirling-Cycle Machines (pdf)](http://www.occc.edu/gholland/Thermo/Stirling_Intro.pdf).
Haywood also uses the differential form of the Second Law of Thermodynamics to
show that the efficiency of such a four-stage cycle engine would be equal to
that of the Carnot engine.

Unfortunately, as quickly becomes obvious from observing a Stirling engine in
action (including the diagrams on Wikipedia), the four-stage cycle is not an
accurate model of the transformations which the working gas undergoes. An
interesting (but still analytically tractable) generalization is to replace the
isothermal/isovolumetric cycle with a
[polytropic process](https://en.wikipedia.org/wiki/Polytropic_process). This is
discussed in a 2017 paper by A. Romanelli,
[Alternative thermodynamic cycle for the Stirling machine](https://aapt.scitation.org/doi/abs/10.1119/1.5007063)
([arxiv](https://arxiv.org/abs/1704.01611)).

## Practice

I got a model of such an engine as a Christmas gift in 2018
([video](https://photos.google.com/photo/AF1QipNLsgtyL_h8GI7Jz_ka2O3MF0wNWXFVGDnTndc)),
which inspired me to read up about it.

I wonder if there's a dynamical systems perspective to be taken on this problem,
similar to the
[Theory of a simple DC motor](https://physics.stackexchange.com/questions/64892/how-does-the-speed-of-a-dc-motor-depend-on-the-size-of-the-coil/180935#180935).
Perhaps once the thermodynamics is done, the actual dynamics is too trivial: the
power ($\frac{dW}{dt}$) is just equal to the rate of mechanical dissipation,
which includes a component proportional to velocity (from air resistance,
perhaps), and this determines the rate at which the engine operates. As the
temperature gradient becomes weaker (in my toy model, the cup of water cools
down), the power drops, and so the engine slows down.

An interesting experimental task would be to measure the actual pressure and
volume during the cycle. I'm not sure how to go about this.

## Further reading

- John S. Reid (2018), _Stirling Stuff_
  ([arxiv](https://arxiv.org/abs/1604.02362)). A historical overview.
- William R. Martini (1983), _Stirling Engine Design Manual_
  ([pdf](https://ntrs.nasa.gov/archive/nasa/casi.ntrs.nasa.gov/19830022057.pdf)).
  A book-length theoretical treatment with a focus on numerical modeling of
  practical designs, created as part of an investigation into Stirling engines
  for automotive applications.
- A.J. Organ (1992), _Thermodynamics and Gas Dynamics of the Stirling Cycle
  Machine_. Apparently the most comprehensive work on the thermodynamics of the
  Stirling engine.
