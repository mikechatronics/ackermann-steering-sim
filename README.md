# Ackermann Steering Simulator (MATLAB + Web)

An interactive simulator for **Ackermann steering geometry** and its effect on vehicle
handling. Change the Ackermann percentage, toe, steering ratio, chassis, tires and drive
layout, and watch the wheel angles, tire slip, ICR and handling balance respond.

[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=mikechatronics/ackermann-steering-sim)

## Try it in your browser (no install)

**[Open the web version](https://mikechatronics.github.io/ackermann-steering-sim/)**, or download
[`index.html`](index.html) and double-click it. It runs offline in any browser and uses the same
physics as the MATLAB version.

## Quick start (MATLAB)

```matlab
% open MATLAB in the folder containing these files, then run:
ackermannSim
```

**Requirements:** MATLAB R2017b or newer, no toolboxes. (Octave is not supported: the GUI uses
nested functions, `uitable` and `timer`.)

## Features

- **Ackermann geometry:** percentage from 0 % (parallel steering) through 100 % (true Ackermann)
  to anti-Ackermann (above 100 %), front toe-in, steering ratio, maximum inner wheel angle
- **Two models:**
  - *Kinematic*: no tire slip; the wheel axle lines meet at the ICR when the geometry is right
  - *Dynamic*: four-wheel model with tire slip angles, saturating tire forces (friction circle),
    load transfer, RWD/FWD/AWD drive, rolling resistance and aero drag
- **Maneuvers:** hold a steering angle, step steer, or sine steer
- **Presets:** passenger car, RC car, rover (all parameters adjustable)
- **Outputs:** inner/outer wheel angles and their error from ideal, per-wheel slip angle, wheel
  rotation (rad/s, rpm), loads and tire forces, turn radius, lateral g, understeer gradient,
  rollover threshold, and warnings for tire saturation and wheel lift-off
- **Plots:** world view with axle lines, ICR and tire force arrows; Ackermann curve (ideal vs
  parallel vs your setting); tire slip-angle history (MATLAB version)

## Files

| File | Purpose |
|---|---|
| `ackermannSim.m` | Interactive MATLAB simulator (start here). |
| `index.html` | Single-file browser version (also served by GitHub Pages). |

## Theory

For a virtual centre-wheel angle `dc`, the rear-axle turn radius is `R = L / tan(dc)`.
With track width `T` and wheelbase `L`, **ideal Ackermann** gives

```
inner = atan(L / (R - T/2))        outer = atan(L / (R + T/2))
cot(outer) - cot(inner) = T / L
```

so all wheel axle lines intersect at one point (the ICR) on the rear axle line. The simulator
blends between parallel steering and the ideal with `A`: `wheel = dc + A * (ideal - dc)`.
Any mismatch makes the front tires scrub (non-zero slip angle) at low speed.

Dynamic model, per wheel `i` at `(xi, yi)` from the CG, steer angle `di`:

```
slip angle   alpha_i = di - atan2(v_lat_i, |v_along_i|)
lateral force  Fy_i = Fymax_i * tanh(C_i * N_i * alpha_i / Fymax_i),   Fymax_i = sqrt((mu N_i)^2 - Fx_i^2)
body         m(dvx - wz*vy) = sum Fx    m(dvy + wz*vx) = sum Fy    Iz*dwz = sum(xi*Fy - yi*Fx)
```

Rear/front cornering ratio above 1 gives understeer; below 1 gives oversteer.

## Status and limitations

- The physics was cross-checked between a Python port and the web version (identical results).
  The MATLAB GUI has **not yet been tested across MATLAB versions**: please open an issue if you
  hit a problem.
- Planar model: no pitch/roll dynamics (load transfer is quasi-static with a first-order lag).
- Steering uses an Ackermann-percentage blend, not an explicit tie-rod/trapezoid linkage; no
  camber, caster or suspension geometry; simplified saturating tire model (not Pacejka).
- Defaults are plausible estimates, **not validated against a specific vehicle**.
- The web version has no slip-angle history plot (slip is shown in the table).

## References

- J. Y. Wong, *Theory of Ground Vehicles*.
- R. Rajamani, *Vehicle Dynamics and Control*.
- T. D. Gillespie, *Fundamentals of Vehicle Dynamics*.

## License

MIT, see [LICENSE](LICENSE).
