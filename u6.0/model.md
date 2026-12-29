## Disk Wave Model

The disks of the simulations carry waves whose period rises outwards in steps. This model predicts
the waves from the inputs of a run alone, without averages of the simulation and without fitted
numbers. Building it also showed that radiation does not move with the gas in the runs.

![period and strength of the waves in the model and in three runs](plots/model.png)

Lengths are in gravitational radii and speeds in units of the speed of light. The swing is the
standard deviation of the surface density over its mean.

### Model

The disk is cut into 300 rings from 5 to 60 gravitational radii, each with a surface density $S$ and
a half thickness $h$ that can breathe. A ring has 5 layers of equal mass, which have their own
radial velocity $u$ and orbital velocity $v$ as well as their own radiation energy $E$ with the
pressure $P = E / 3$ and the density $\rho = S / 2 h$ of the ring.

- **Mass:** conserved in every layer, gas moves between the layers to keep their masses equal
- **Orbit:** angular momentum is conserved and carried outwards by friction
- **Radius:** pressure, rotation and gravity act on every layer, with friction between the layers
- **Height:** pressure lifts the disk against gravity, friction damps the breathing
- **Radiation:** heated by friction, cools by diffusion, and is carried and compressed by the gas

The radial velocity follows from the forces on the gas in the Paczyński and Wiita potential

$$\frac{\mathrm{d} u}{\mathrm{d} t} = - \frac{1}{\rho} \frac{\partial P}{\partial r} +
\frac{v^2}{r} - \frac{1}{(r - 2)^2} + \mathrm{friction}$$

and the half thickness from the pressure $\Pi$ summed over the height and the orbital frequency

$$\frac{\mathrm{d}^2 h}{\mathrm{d} t^2} = \frac{3 \Pi}{S h} - \Omega^2 h - \mathrm{friction}$$

while the radiation energy contains the share $a$ of the radiation that moves with the gas

$$\frac{\partial E}{\partial t} = \frac{1 - 4 a}{3} \mathbf{v} \cdot \nabla E -
\frac{4 a}{3} E \nabla \cdot \mathbf{v} + \mathrm{heating} +
\nabla \cdot \frac{\nabla E}{3 \kappa \rho}$$

where $a = 1$ is the full physics and $a = 0$ is what the runs do.

The inputs are the viscosity parameter, the height the viscosity uses, the gas supply with its ring,
the opacity and the potential. The model starts from the analytic steady disk.

The layers are needed, as the gas in the waves of `u5.2` moves up to 6 times faster in the midplane
than near the surface. Friction between the layers limits the waves. With a single layer, the swing
beyond 12 gravitational radii grows to 70 to 100 percent.

### Radiation

Radiation cannot leave the disk quickly, so it should move with the gas. Its flux is then the sum
of diffusion and $4/3 \, E v$ and it is compressed together with the gas. In the runs only the
diffusion is there. PLUTO 4.4 Patch 4 has the other terms in `AddRelTerms` but only calls them under

<pre>
#if RADIATION_IMPL == RADIATION_IMPLICIT_NR
</pre>

which compares the number of the solver with the value for yes and is never true. Three checks
without the model confirm this:

- compiled file of `u6.1` has no call to these terms
- seven snapshots of five runs have the flux of diffusion within 10 percent and nothing of the rest
- energy budget of weak waves in the midplane only closes without the missing terms

The pressure therefore hardly follows the density. When a wave compresses the gas, the pressure
rises by 0.1 to 0.6 times as much as the density, where 1.2 to 1.3 times are expected.

### Comparison

Period of the waves in the simulation and in the model with $a = 0$ at different radii:

| Run | Source | 8 | 10 | 12 | 14 | 16 | 18 |
|---|---|---|---|---|---|---|---|
| `v1.5` | simulation | 328 | 328 | 328 | 328 | 328 | 328 |
| | model | 320 | 320 | 320 | 320 | 320 | 320 |
| `v1.6` | simulation | 256 | 256 | 256 | 256 | 256 | |
| | model | 262 | 262 | 262 | 262 | 262 | 262 |
| `v1.7` | simulation | 223 | 233 | 259 | 354 | 440 | 485 |
| | model | 208 | 206 | 239 | 286 | 356 | 360 |
| `u2.2` | simulation | 194 | 233 | 253 | 250 | 274 | 351 |
| | model | 208 | 206 | 260 | 312 | 351 | 351 |
| `u5.2` | simulation | 188 | 234 | 274 | 318 | 393 | 460 |
| | model | 189 | 235 | 296 | 368 | 410 | 421 |
| `u6.0` | simulation | 197 | 197 | 263 | 268 | 277 | 378 |
| | model | 208 | 206 | 239 | 286 | 356 | 360 |

Swing in percent at the same radii:

| Run | Source | 8 | 10 | 12 | 14 | 16 | 18 |
|---|---|---|---|---|---|---|---|
| `v1.5` | simulation | 78 | 73 | 50 | 29 | 15 | 7 |
| | model | 76 | 73 | 48 | 28 | 14 | 6 |
| `v1.6` | simulation | 102 | 79 | 46 | 19 | 4 | 1 |
| | model | 131 | 102 | 62 | 29 | 9 | 2 |
| `v1.7` | simulation | 85 | 61 | 47 | 37 | 35 | 29 |
| | model | 142 | 88 | 63 | 53 | 41 | 27 |
| `u2.2` | simulation | 151 | 67 | 41 | 31 | 20 | 11 |
| | model | 145 | 86 | 63 | 55 | 35 | 22 |
| `u5.2` | simulation | 77 | 51 | 40 | 23 | 16 | 8 |
| | model | 98 | 71 | 68 | 65 | 52 | 21 |
| `u6.0` | simulation | 115 | 62 | 37 | 34 | 10 | 7 |
| | model | 142 | 88 | 63 | 53 | 41 | 27 |

- periods are off by 9 percent on average over seven runs, these six and `u4.2`
- model finds a single period for the thick disks of `v1.5` and `v1.6` and steps for the thin ones
- steps vanish in the model with $a = 1$ which has one period from 8 to 16 gravitational radii
- waves beyond 14 gravitational radii are then weak in the thin disks

In the model, the steps and the outer waves therefore come from the radiation that does not move
with the gas. The exact solution for weak waves in a layer agrees. With moving radiation, waves at
12 gravitational radii grow about 5 times slower for a viscosity parameter of 0.5 and hardly at all
for a value of 0.1 as in `u5.2` and similar runs.

### Limits

- swing in the thin disks is mostly a quarter to a half too large within 10 gravitational radii
- swing further out is 1.5 to 4 times too large and does not shrink with more cells
- steps are 1 to 2 gravitational radii away from those of the runs and shift with the cells
- waves at low viscosity start late, as they depend on the first disturbance
- periods of the short run `u4.2` are off by 20 percent, and by 56 percent with 500 cells
- disk of `u5.2` is 23 percent too thin at 12 gravitational radii
- disk of `v1.6` is 30 to 50 percent too thick from 10 to 14 gravitational radii
- inner swing alone does not tell whether radiation moves, only the periods and outer waves do

### Correction

The corrected files are in `u5.3` and replace those of PLUTO when the run is built. Switching on the
skipped terms is not enough, as they are large and stop the run in the second step. The flux is now
solved together with the momentum of the gas:

- `rad_step.c` lets the flux relax to the value at which radiation is at rest for the moving gas
- work of the radiation on the gas is taken from its energy, otherwise the disk swells
- gas exchanges heat with the radiation energy it sees itself, not with the one seen from outside
- `rad_speed.c` adds the speed of the gas to the signal speed, which only knew diffusion
- `rad_rhs.c` keeps the wrong condition, so that the terms are not counted twice

Small tests in one dimension have exact answers:

| Test | Orbital Speed | PLUTO | Corrected | Exact |
|---|---|---|---|---|
| speed of a radiation pulse over that of the gas | 0 to 0.6 | 0.000 | 1.000 | 1.000 |
| speed of sound | 0 | 0.0082 | 0.01472 | 0.01472 |
| speed of sound | 0.4 | unstable | 0.01377 | 0.01377 |
| speed of sound | 0.6 | not run | 0.01262 | 0.01263 |
| flux of glowing gas at half the speed of light over the exact one | | 0.000 | 1.000 | 1.000 |
| energy this gas sees over that of its temperature | | 0.692 | 1.000 | 1.000 |

Energy and momentum are kept to rounding. The pulse spreads 30 percent faster than by diffusion with
200 cells and 9 percent faster with 400 cells, which comes from the grid.

Two short tests of the disk show that the files work, but not yet what happens to the waves:

- restart of `u5.1` at t = 7000 continues for 100 time units without a jump
- time step stays the same and the flux along the orbit is as expected
- start of `u5.3` agrees with `u2.1` within 2 percent beyond 10 gravitational radii
- disk further in is up to 11 percent thicker after 75 time units

### Predictions

All were written down before the runs started or got that far:

- **`u6.2`** Friction Without Density
  - swing from 8 to 12 gravitational radii falls from about 100 to between 12 and 24 percent
  - swing from 12 to 16 gravitational radii falls from about 60 to between 12 and 33 percent
  - density rises by 16 to 27 percent and the height falls by 10 to 14 percent
  - run agrees on the loss of the waves, which is even stronger than in the model
  - its swing falls from 72 to 10 percent and further out from 31 to 7 percent
  - its density rises by 10 percent and its height falls by 11 percent
- **`u5.3`** Moving Radiation
  - one period of about 190 from 8 to 16 gravitational radii
  - swing of 102 and 65 percent at 8 and 10 gravitational radii
  - swing of 25 and 5 percent at 12 and 14 gravitational radii, hardly any waves beyond
  - run agrees with a period of 195 from 8 to 14 gravitational radii and no steps
  - its swing is 84 and 58 percent at 8 and 10 gravitational radii, a bit less than expected
  - its swing is 23 and 5 percent at 12 and 14 gravitational radii, hardly any waves beyond
- **`u5.4`** Moving Radiation with Low Viscosity
  - same as `u5.2` but radiation moves with the gas
  - one period of about 180 from 8 to 14 gravitational radii, without the steps of `u5.2`
  - swing of 63 to 78 and 35 to 39 percent at 8 and 10 gravitational radii
  - swing of 12 to 17 and 1 to 3 percent at 12 and 14 gravitational radii
  - run agrees with a period of 183 from 8 to 14 gravitational radii and no steps
  - its swing is 56 and 26 percent at 8 and 10 gravitational radii, weaker than expected
  - its swing is 10 and 2 percent at 12 and 14 gravitational radii without the slow drift
- **`u6.3`** to **`u6.6`** Wave Cause
  - radiation moves with the gas, changes start at t = 7000 and act from 7 to 25 gravitational radii
  - torque ignores the density in `u6.4` but the heating by friction still follows it
  - torque follows the density in `u6.5` but all other friction ignores the waves
  - torque only follows half of the density in `u6.6` while all other friction stays the same

Swing in percent, averaged over a range of radii and the last 1000 time units:

| Run | Source | 6.5 to 8 | 8 to 12 | 12 to 16 |
|---|---|---|---|---|
| `u6.3` | model | 96 to 98 | 68 to 71 | 8 to 10 |
| | simulation | 87 | 59 | 8 |
| `u6.4` | model | 11 to 16 | 2 | 0 |
| | simulation | 11 | 4 | 8 |
| `u6.5` | model | 59 to 77 | 42 to 63 | 23 to 26 |
| | simulation | 99 | 60 | 49 |
| `u6.6` | model | 58 to 62 | 36 to 42 | 1 to 2 |
| | simulation | 55 | 33 | 4 |

- waves need the density in the torque, as they fade within about 1000 time units in `u6.4`
- rest of its swing from 12 to 16 is a slow drift, waves only make up 0.5 percent
- density in the torque is enough to keep the waves, as they stay as strong in `u6.5`
- waves of `u6.5` run in both directions and cross, further out they are twice as strong as expected
- other friction therefore damps the waves and keeps them regular, but does not feed them
- waves of `u6.6` stay regular and are about half as strong, a bit weaker than expected
- slow drift adds to its swing from 12 to 16 as well, waves only make up 1 percent
- density and height from 8 to 12 change by 13 percent in `u6.4` and by up to 18 percent in `u6.5`
- gas piles up within 8 gravitational radii in `u6.4` to more than twice the density

### Plans

- density that falls with height, as it is 2 to 3 times higher in the midplane of strong waves
- predictions for new runs with other viscosity and gas supply, to find where the model holds

### Usage

The model is started in the main directory. It needs the outputs of the runs, prints the periods and
swings and draws the plot above:

<pre>
python u6.0/model.py
</pre>
