# Striling engine

This is a model of a
[Stirling engine](https://en.wikipedia.org/wiki/Stirling_engine). See
BACKGROUND.md for further background.

## Engine description

We're focused on a toy engine, similar to the one shown in stirling_engine.png.
It has roughly the following parts, from bottom to top:

- A cylinder, wide but short, heated from the bottom.
- A piston in the cylinder, attached to a semi-permeable membrane.
- A piston rod drives the rotational motion of a large wheel.

```
               _______________
              /               \
             /    flywheel     \
            | o   o   o   o   o |
            |         *         |  <- crank
             \                 /
              \_______________/
                      |
                      |  <- piston rod
                      |
         _____________|_____________
        |        _____|_____        |
        |       |           |       |
        |       |  piston   |       |  <- semi-permeable membrane
        |       |___________|       |
        |                           |
        |         cylinder          |  (wide, short)
        |___________________________|
        |===========================|  <- heat source (hot plate)
```

## Dynamical systems model

TODO 2: A dynamical-systems model as suggested in the "Practice" section of
BACKGROUND.md. Some model of the gas + piston (would an ideal gas do?), coupled
with the wheel, treated similarly as in the linked simple DC motor piece. We'd
assume a constant temperature difference between the top and bottom plates.

## Phase portraits

TODO 3: Write a Python script to generate phase portraits for this model,
including identifying the attractors.

## Simulation

TODO 4: Use HTML5 (plus JS if necessary) to create a simulation of this
dynamical system, together with a visualization of the motion of the engine.
