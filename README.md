## Black Hole Accretion Disks

This repository follows the accretion of gas onto a supermassive black hole with radiation
hydrodynamics in the PLUTO code. It continues my internship work at CAMK, which is documented
[here](https://github.com/fritzali/notes/tree/main/CAMK) and ends with the setup this project
starts to iterate from.

**`v1.0`** Reference

![mean density and gas temperature in the steady state](v1.0/plots/maps.png)

**`v1.1`** Resolution

![mean density and gas temperature in the steady state](v1.1/plots/maps.png)

**`v1.2`** Initial State

![mean density and gas temperature in the steady state](v1.2/plots/maps.png)

**`v1.3`** Radial Resolution

![mean density and gas temperature in the steady state](v1.3/plots/maps.png)

**`v1.4`** Outer Boundary

![mean density and gas temperature in the steady state](v1.4/plots/maps.png)

**`v1.5`** Domain Size

![mean density and gas temperature in the steady state](v1.5/plots/maps.png)

**`v1.6`** Low Viscosity

![mean density and gas temperature in the steady state](v1.6/plots/maps.png)

**`v1.7`** Thin Disk

![mean density and gas temperature in the steady state](v1.7/plots/maps.png)

**`v2.0`** Both Hemispheres

![mean density and gas temperature in the steady state](v2.0/plots/maps.png)

**`v2.1`** Moving Radiation

![mean density and gas temperature in the steady state](v2.1/plots/maps.png)

**`v3.0`** Equatorial Plane

![mean density and gas temperature in the steady state](v3.0/plots/maps.png)

**`v4.0`** Magnetic Fields

![mean density and gas temperature at the end of the run](v4.0/plots/maps.png)

### Setup

The runs evolve the inner part of a radiation pressure dominated disk around the black hole:

- **Gravity:** Paczyński and Wiita potential, gas crossing the inner edge is lost to the black hole
- **Disk:** thin disk that is fed from further out and accretes through viscosity
- **Corona:** thin hot gas around the disk, with a density floor in case it empties
- **Radiation:** evolved together with the gas, with absorption, scattering and Compton exchange
- **Tracer:** moves with the gas and marks the disk material, which viscosity and absorption act on

Grid, boundaries and initial state depend on the version and are described below.

### Versions

Each version has its own directory with the setup, logs and results. A change of the setup raises
the increment by one decimal, a fundamental change like a different symmetry or dimensionality
starts a new major version. Every version is compared with an earlier one in the `comparison`
directory, so the effect of each change stays visible.

> *Radiation does not move with the gas in `v1.0` to `v2.0` and most studies, as PLUTO skips the
> terms for it by mistake. Corrected files move it in `u5.3` to `u5.4` and `u6.3` to `u6.6` and in
> `v2.1` as well as later versions.*

#### Implemented

- **`v1.0`** Reference
  - final setup of the internship, black hole of 100 million solar masses
  - quarter plane from 2.1 to 30 gravitational radii with both symmetries
  - 120 logarithmic cells in radius, 90 uniform cells of 1 degree in angle
  - starts from a thin disk after Kluźniak and Kita and a corona at rest
  - new disk material enters through a fixed profile at the outer edge
  - steady state at about 7 percent of the Eddington rate, with disk waves
- **`v1.1`** Resolution
  - 30 uniform cells of 0.4 degrees in the disk, 40 widening to the axis
  - about 4 cells per scale height of the disk instead of at most 2 before
  - harmonic instead of arithmetic mean of the density in the viscous flux
  - prevents dense gas from driving thin neighbors to runaway speeds
  - accretion rate, luminosity and wave period within 2 percent of `v1.0`
  - disk is 5 to 8 percent thinner, steady state is reached earlier
- **`v1.2`** Initial State
  - disk and outer supply match the Paczyński and Wiita potential
  - corona starts as thin Bondi inflow instead of dense gas at rest
  - density floor falls outwards instead of being constant everywhere
  - budget also counts the disk material that enters the black hole
  - floor adds below 2 percent of the accreted gas instead of 8 before
  - accretion rate is 12 percent lower, wave period stays the same
- **`v1.3`** Radial Resolution
  - 180 logarithmic cells in radius instead of 120 before
  - density floor is a fixed fraction of the Bondi inflow at every radius
  - adds less gas close to the black hole, where the old floor was too dense
  - floor adds below 1 percent of the accreted gas instead of 2 before
  - accretion rate is 13 percent lower, as the outer supply depends on the cells
  - wave period and efficiency stay the same, so the grid does not cause the waves
- **`v1.4`** Outer Boundary
  - domain extends to 100 gravitational radii instead of 30 before
  - initial disk fades out before the edge, new gas enters in a ring around 65
  - gas leaves freely and corona flows in, so the density floor is never needed
  - slow waves of the outer disk are gone, so they came from the old boundary
  - inner waves remain, with a period within 5 percent of `v1.3`
  - accretion rate is about 8 percent of the Eddington rate and still falls slowly
- **`v1.5`** Domain Size
  - domain ends at 60 gravitational radii instead of 100 before
  - initial disk and gas source move inwards by the same factor
  - efficiency within 30 and wave period agree with `v1.4` within 1 percent
  - accretion rate is 4 percent lower and does not change any more
  - reaches a steady state, while the outer disk of `v1.4` still drains
  - smaller domain leaves the inner disk unchanged, so later versions keep it
- **`v1.6`** Low Viscosity
  - viscosity parameter is 0.1 instead of 0.5 before
  - initial disk already has the expected steady density, height and flow
  - cells of 0.2 instead of 0.4 degrees in the disk, as it becomes thinner
  - waves stay about as strong and very regular, but their period is 22 percent shorter
  - accretion rate agrees with `v1.5` within 2 percent, efficiency within 30 is 30 percent lower
  - radiation energy still falls slowly at the end, so it is not completely steady
- **`v1.7`** Thin Disk
  - viscosity parameter is 0.5 again, but for the expected height of the thin disk
  - initial disk has the matching height and density, its inner edge is drained
  - finer cells of 0.1 degrees, but only free fall within 3 gravitational radii
  - disk keeps its height and most of its mass, accretion rate is 13 percent higher
  - waves survive and reach further out, but are irregular and have a 12 percent shorter period
  - rings of the waves are only about 2 cells wide, so `u2` tests a finer grid
- **`v2.0`** Both Hemispheres
  - drops the equatorial symmetry of `v1.7` and uses the finer cells of `u2.1`
  - gas can cross the equatorial plane and the disk can bend
  - waves are the same above and below the plane and agree with `u5.1` in strength and period
  - accretion rate, efficiency, density and height agree with `u5.1` within 1 percent
  - bending stays below 1 percent of the height, but grows slowly in the last third of the run
  - setup follows from short tests of the first part, compared with `u2.1` and between the halves
    - PLUTO takes the width of one cell at each face, so the halves differed by up to 4 percent
    - both cells at a face count now and the halves agree, apart from a little at the inner edge
    - waves become strong as in `u2.1` but the disk stays symmetric, as nothing disturbs it
    - one push of the disk is added when the waves are strong, up in some rings and down in others
    - pushes of 1 and 0.01 percent of the sound speed act alike, so the weaker one is used
    - bending fades slowly further out, but the test is too short to tell for the inner edge
    - more density above than below the plane fades as well, so the push alone is enough
    - second tracer marks the disk gas above the plane at the push, to see how much of it crosses
    - gas is the same to the last digit with and without the second tracer
- **`v2.1`** Moving Radiation
  - same as `v2.0` but with the corrected files for the radiation from `u5.3`
  - same push and markers as before, so only the radiation differs
  - replaces `v2.0` as the start of the later versions and of `u7`
  - waves and density from 8 to 14 gravitational radii agree with `u5.3` within 3 percent
  - bending grows to about 5 percent of the height and then slows down, but stays weak in `v2.0`
  - narrow columns of gas rise and sink through the whole disk from 11 to 18 gravitational radii
    - they mix both halves, so half of the gas from 12 to 16 is from the other side at the end
    - they are only 2 to 4 cells wide, but `u7` shows that the grid does not set their width
- **`v3.0`** Equatorial Plane
  - drops the axial symmetry of `v2.1` but has no vertical direction
    - full circle with the same radial cells and 576 nearly square cells around it
    - evolves the surface density and the pressure summed over the height
    - height has its own equation, as the waves are as fast as its breathing at 14
    - pressure of the gas is left out, which only matters within 7 gravitational radii
  - viscosity, gas source, initial disk and free fall within 3 are taken from `v2.1`
  - radiation moves with the gas, diffuses in the plane and cools the disk through both surfaces
  - small push at t = 1000 tests whether the rings survive or turn into spirals
    - rings survive from 8 gravitational radii outwards and stay nearly round until the end
    - density within 8 varies by about half around the circle, mostly as a single arm
    - many weak arms from 8 to 14 stop growing at t = 4000 and average 1 to 7 percent
  - waves have a 3 percent shorter period than in `v2.1` and are a little weaker
    - swing of 78, 48 and 18 instead of 84, 58 and 22 percent at 8, 10 and 12
  - accretion rate agrees with `v2.1` within the errors, but the disk is 8 percent dimmer
- **`v4.0`** Magnetic Fields
  - adds a vertical field at t = 3000 to the setup of `v2.1` with a viscosity parameter of 0.1
    - inner disk has relaxed by then, so later changes come from the field
    - initial disk has 7000 times more total than magnetic pressure in the plane
    - `u5.4` is the same disk without the field and agrees until then, so it is the reference
  - viscosity stays and stands in for small turbulence, which would fade without the third dimension
    - field diffuses as fast as the viscosity acts, so only the large ordered field is followed
    - density floor rises with the field, so magnetic waves stay below 0.7 of the speed of light
  - radiation takes fewer steps, which makes the run about twice as fast but a little less accurate
    - gas pressure of single cells in the disk is off by 1.2 instead of 0.4 percent
    - thin layers that heat up quickly can have larger errors
  - two limits keep nearly empty cells stable, which the field makes more common
    - radiation never flows faster than light and no cell loses over 99 percent of its gas in a step
    - accreted gas is counted at 3 instead of the inner edge, as this floor adds some further in
  - disk survives the field, which the rotation winds up until it dominates the inner part
    - field is stronger than the pressure out to 12.5 gravitational radii and still spreads slowly
    - disk is 4.8 and 2.6 times as high at 8 and 10 but holds 10 percent less gas there
    - height stays nearly level from t = 6500 on, while the disk from 12 to 15 still thickens
  - waves survive as well, but become weaker and slower
    - swing of 44, 18 and 12 instead of 57, 40 and 27 percent at 8, 9 and 10
    - period of 190 and 205 instead of 185 time units at 8 and 10
  - inflow of disk gas is 1.6 times higher and exceeds the supply, so the inner disk slowly drains
  - disk is twice as bright at the end and still gets brighter, so the run is not completely steady
    - density floor adds 9 percent of the accreted gas and about 5 percent of the light
  - tests up to t = 4500 show that the outer edge strengthens the field, so results may change
    - azimuthal field goes on beyond the edge without a decrease and pulls in thin gas from t = 3500
    - with a decrease this gas almost vanishes and the field at 8 stays much weaker
    - disk at 8 is then 1.4 instead of 2.2 times as high as before the field was added
    - waves at 8 stay as strong, and `v4.1` repeats the run with a corrected edge

#### Planned

- **`v4.1`** Corrected Edge
  - continues `v4.0` from t = 3000 to 10000 and only changes the outer edge
    - azimuthal field falls off with the radius beyond the edge, so it no longer pulls gas inward
    - gas that flows in keeps its rotation instead of losing it
  - both changes were only tested one at a time and for a short time so far
  - shows whether the field still thickens the inner disk without the gas that falls in
  - is compared with `v4.0` and with `u5.4` as the same disk without the field
- **`v5.0`** Three Dimensions
  - coarse grid that starts from the steady state of `v2.1`
  - leaves out the axis, where narrow cells would force tiny steps
  - covers only a part of the circle if the spirals of `v3.0` allow it
  - tests rings and spirals together with the vertical structure

Order and details may change with the results.

### Studies

Some questions need their own short runs, which are not versions themselves, but can decide the
setup of later ones. The first number stands for the question and the second for a run, both in the
order they are started. Each study starts from a run of the versions above or of another study and
only changes what the question needs. Its first run has the number 0 and repeats this starting point
over the same time as a reference. A second starting point within a study gets its own reference.

#### Implemented

- **`u1`** Thermal Collapse
  - starts from `v1.7` but the viscosity fully follows the height of the disk
  - thinner disks are heated less, which makes them even thinner
  - `u1.0` is the first tenth of `v1.7` and `u1.1` has the full response for the same time
  - disk loses more than 90 percent of its height, but keeps its surface density
  - collapse spreads from the inner and outer edge and covers the whole disk before the end
  - accretion rate falls below 1 percent of the Eddington rate, so the full response is ruled out
- **`u2`** Radial Resolution
  - starts from `v1.7` where the rings of the waves are only about 2 cells wide
  - `u2.0` is the first tenth of `v1.7` with its 151 logarithmic cells in radius
  - `u2.1` has 302 and `u2.2` 604 cells for the same time, as the waves appear early
  - accretion rate and efficiency agree within the errors, so they do not depend on the grid
  - from 302 cells on, rings around 10 gravitational radii keep their width, closer ones do not
  - regular rings of `u2.1` break up in `u2.2` after half of the time, which is not explained yet
- **`u3`** Adaptive Viscosity
  - starts from `u2.1` but the viscosity follows the actual height of the disk
  - `u3.0` is the same as `u2.1` and `u3.1` has a weakened response to avoid the collapse of `u1`
  - `u3.2` has half the response of `u3.1` and the same average strength of the viscosity
  - accretion rate and waves within 10 gravitational radii are the same in all three runs
  - waves further out become weaker with the response, so they depend on the viscosity
  - density becomes uneven from cell to cell in `u3.1` and long runs need a smoother response
- **`u4`** Weaker Viscosity
  - starts from `u2.1` but the viscosity parameter is 0.1 instead of 0.5
  - `u4.0` is the same as `u2.1` while `u4.1` has 302 and `u4.2` 604 cells
  - waves survive with similar periods, but are weaker close to the hole and less regular
  - accretion rate stays the same within the errors, as the disk holds about 5 times more gas
  - rings of `u4.1` are only 2 to 3 cells wide and its waves clearly weaker than in `u4.2`
  - 302 cells are enough for averages and periods, but too coarse for the rings of this viscosity
- **`u5`** Longer Evolution
  - compares the first fifth of `v1.7` with longer runs of `u2.1` and `u4.1`
  - `u5.0` is this part of `v1.7` and `u5.1` has 302 instead of 151 cells
  - `u5.2` has 302 cells too, but a viscosity parameter of 0.1 instead of 0.5
  - rings of `u5.1` stay regular until the end and do not break up as in the finer `u2.2`
  - waves of `u5.1` beyond 12 gravitational radii take about a third longer than the inner ones
  - broken rings of `u5.2` become regular again, while new waves further out are still growing
  - `u5.3` is the same as `u5.1` but with corrected files that move the radiation with the gas
    - PLUTO has terms that move the radiation, but a wrong condition skips them
    - waves have the same period from 8 to 14 gravitational radii, without the steps of `u5.1`
    - waves are weaker and fade beyond 14 gravitational radii, as the model of `u6` predicted
    - density and height beyond 8 gravitational radii agree with `u5.1` within 8 percent
    - disk is 11 percent brighter, mostly as light now takes orbital energy from the gas
  - `u5.4` is the same as `u5.2` but with the corrected files
    - waves have the same period from 8 to 14 gravitational radii and nearly vanish beyond
    - model of `u6` predicted this, but the waves are up to a third weaker than expected
    - density further out is uneven from cell to cell by up to 10 percent
- **`u6`** Wave Origin
  - starts from `u5.1` and finds what feeds the waves, with `u6.0` as the same run for reference
  - friction rises with the density and feeds the waves in all six runs tested
  - `u6.1` marks two rings of gas and the waves spread them about twice as far as in `u6.2`
  - `u6.2` has friction that no longer follows the density beyond 8 gravitational radii
  - waves of `u6.2` lose 90 percent of their strength there, but survive closer to the hole
  - model of rings with layers only knows the inputs and gives the wave periods within 9 percent
  - `u6.3` to `u6.6` start from `u5.3` with moving radiation, `u6.3` is the same run for reference
    - `u6.4` takes the density out of the torque, but the heating by friction still follows it
    - waves of `u6.4` fade, so they need the density in the torque
    - `u6.5` only keeps the density in the torque and takes the waves out of all other friction
    - waves of `u6.5` stay as strong, reach further out and cross each other
    - other friction therefore only weakens and orders the waves, but does not feed them
    - `u6.6` keeps half of the density in the torque and its waves are about half as strong
    - strength of the waves therefore follows how much the torque depends on the density
- **`u7`** Disturbed Disk
  - starts from `v2.1` and finds why its disk begins to bend
  - `u7.0` is the first half of `v2.1` as a reference, all others change one thing
  - `u7.1` gets a push of 1 instead of 0.01 percent, to see if the growth depends on it
    - bending grows at the same rate and levels off at 5 to 7 percent of the height as in `v2.1`
    - push therefore only sets when this happens, but not how strong the bending becomes
  - `u7.2` stops moving the radiation after 3000 time units, to see if this is the cause
    - bending has grown steadily for 1000 time units then, but is still small
    - growth beyond 8 gravitational radii stops at once, so the bending needs moving radiation
  - `u7.3` has 604 cells in radius, to see if the columns are an effect of the grid
    - columns are as wide as in `u7.0` with a wavelength of about 4 heights, so they are real
    - they grow faster, become about 3 times stronger and then stay steady
    - bending is 4 to 16 times weaker from 12 to 20 gravitational radii, so it depends on the grid
  - only covers bending up and down, as a tilted disk needs the third dimension
- **`u8`** Rings and Spirals
  - tests how much the outcome of `v3.0` depends on its setup, all runs end at t = 5000
    - growth in the test with 128 cells ends at about t = 3500 within 8 and at 5000 near 14
  - `u8.0` is the first half of `v3.0` as a reference, all others change one thing
  - `u8.1` only has rings, to see if spirals change their waves
    - period and swing of the waves from 8 to 12 agree, so the spirals hardly affect them
  - `u8.2` has 1152 instead of 576 cells around the circle, to see if the grid sets the spirals
    - spirals grow in the same way and reach the same strength
    - weak arms from 8 to 14 are there as well, so the cells around the circle do not cause them
  - `u8.3` gets a push of 1 instead of 0.01 percent, to see if the outcome depends on it
    - outcome is the same but reached about 1000 time units earlier
  - `u8.4` includes the pressure of the gas with its own temperature
    - gas is 8 percent hotter than the radiation at 10, but rings and spirals stay the same
  - `u8.5` gets the push at the start, so that the rings have no lead over the spirals
    - spirals are full after 900 instead of 2500 time units, but end up equally strong
  - `u8.6` has a viscosity parameter of 0.1 instead of 0.5, to see if weaker friction matters
    - only one weak arm of at most 0.5 percent appears and then fades, so no spirals form
    - waves remain, with a swing of 49, 23 and 6 instead of 77, 49 and 19 percent
  - `u8.7` has a viscosity parameter of 0.25 to find out where the spirals begin
    - spirals do form, but reach 35 percent within 8 and below 1 percent further out by the end
    - they are still growing then, and the swing of the waves is 66, 38 and 12 percent
    - limit for spirals therefore lies between a viscosity parameter of 0.1 and 0.25
  - cells, push and gas pressure do not change the outcome of `v3.0` but the viscosity does
  - strongest pattern is a single arm within 8 which only fits on the full circle
- **`u9`** Field Diffusion
  - starts from `v4.0` and tests how much its outcome depends on how fast the field diffuses
  - `u9.0` is the part of `v4.0` up to t = 6500 as a reference, all others change one thing
  - field of `u9.1` diffuses half as fast from the time it is added
    - field builds up sooner and is 1.6 and 1.4 times stronger against the pressure at 8 and 10
    - disk is 5.9 and 2.4 instead of 4.1 and 2.1 times as high there as without the field
    - waves lose most of their strength in the last 600 time units, which may not last
  - field of `u9.2` diffuses twice as fast
    - field decays at first and only grows after thin gas falls in from above and below the disk
    - disk is 2.5 and 1.6 times as high at 8 and 10 and the waves stay as strong as in `u9.0`
    - falling gas mostly comes from the outer edge as in `v4.0` and not from the diffusion alone
  - field thickens the inner disk in all three runs, but the outer edge adds to this as in `v4.0`
  - height and waves depend on the diffusion, and no run is steady as the field still grows

#### Planned

- **`u10`** Atlas of Disks
  - combines four viscosity parameters with four gas supplies, each run ends at t = 6000
    - `u10.0` to `u10.3` have a viscosity parameter of 0.5 and 1 to 4 times the supply of `u5.3`
    - next groups of four have 0.3 and 0.2 and 0.1 with the same supplies in the same order
    - `u10.0` and `u10.12` are the first part of `u5.3` and `u5.4` and serve as references
  - same grid for all runs, as the thicker disks still have about 8 cells per height
  - same equations as `u5.3`, but without repeated work, which only changes rounding
  - model of `u6` expects no waves for weak viscosity and a supply 3 or more times higher

### Usage

The makefiles expect PLUTO 4.4 Patch 4 in the main directory, which can be a link:

<pre>
ln -s <i>path</i>/PLUTO PLUTO
</pre>

Each run is built and started in the directory of its version:

<pre>
make
mpirun --bind-to none -np <i>processes</i> ./bind.sh ./pluto
</pre>

The full outputs are not part of the repository. The analysis is started in the main directory for
one or several versions:

<pre>
python analysis.py <i>version</i>
python analysis.py <i>version</i> <i>version</i>
</pre>

All runs with outputs are analyzed at once, on their own, as every combination of two, or each run
with the next one. The last two only combine runs with the same name before the dot:

<pre>
python analysis.py --all
python analysis.py --pairs
python analysis.py --steps
</pre>

The options can be limited to one or several of these groups:

<pre>
python analysis.py --all --steps <i>group</i>
</pre>

Some plots need certain data or settings and are only drawn if at least one of the runs has them.
Runs with special questions can have their own `analysis.py` in their directory, which replaces the
main one when they are analyzed alone. Comparisons always use the main one.

> *The columns of the budget output files and the options of the analysis are described with the
> [baseline](https://github.com/fritzali/notes/tree/main/CAMK/PLUTO/BASELINE) of the internship.
> This description covers the first version and may not include later additions. The comments in
> `modifications.h` and `analysis.py` are always up to date.*
