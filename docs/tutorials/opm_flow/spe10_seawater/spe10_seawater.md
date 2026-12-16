# Seawater Injection in a Channelized Reservoir

This tutorial shows how to set up and run a 3D field case with geochemistry in OPM Flow. Seawater is injected into ten
layers of [SPE10 model 2](https://www.spe.org/web/csp/datasets/set02.htm), a benchmark from the Tenth SPE Comparative
Solution Project ([Christie and Blunt, 2001](https://doi.org/10.2118/72469-PA)). The reservoir is channelized, with large
contrasts in permeability.

The reservoir is initially filled with formation water, in equilibrium with calcite and an ion exchanger. The channel sand
has less calcite and fewer exchange sites than the rock around it. Seawater is injected in a well in the center for 1000
days, and water is produced from a well in each corner. The flow is single phase, so the case shows the transport and the
chemistry without the effects of oil or gas.

Three processes take place when the seawater enters the reservoir:

- **Precipitation**: sulphate in the seawater meets barium in the formation water and forms barite, a common type of scale.
- **Cation exchange**: the cations in the two waters compete for the sites of the ion exchanger, which delays some of them.
- **Calcite reactions**: calcite dissolves or precipitates to stay in equilibrium with the water, and buffers the pH.

The case is a modified version of SPE10, and this is not the benchmark study as it was given. We only use ten of the 85
layers, and inject seawater in a reservoir filled with water, while the original study is a waterflood of an oil reservoir
used to compare upscaling methods. The results can therefore not be compared with published SPE10 results.

The tutorial has two parts:

- [Part 1](#part-1-setting-up-and-running-the-case) is a walkthrough of how to prepare, run and check an OPM Flow deck with
  geochemistry.
- [Part 2](#part-2-results) shows the results: fronts in 3D, scale formation, cation exchange and the performance of the
  transport solvers.

> **NOTE**: New to the geochemistry keywords? The tutorials [PHREEQC example 11](../phreeqc_ex_11/PHREEQC_ex_11.md) (ion
> exchange) and [Mineral reactions](../mineral_interaction/magnesite_calcite_example.md) introduce them in 1D.

<div align="center">
    <img src="./figures/seawater_barite_3d.gif" alt="seawater_barite_3d" style="max-width: 100%;">
</div>

*Cells with more than half seawater (left) and cells with barite (right).*

<div align="center">
    <img src="./figures/spe10_setup.png" alt="setup" style="max-width: 100%;">
</div>

*The reservoir and the wells, colored by horizontal permeability: the whole model (left), only the channel sand in the top
three layers (middle), and the model without the top five layers (right). The vertical direction is exaggerated 15 times.*

The reservoir has winding channels with high permeability in a background that is almost tight. The channels are few and
narrow in the top layer, and wider and better connected further down. They control where the seawater goes.

| Property | Value |
|---|---|
| Grid | SPE10 model 2, layers 36-45 (Upper Ness): 60 x 220 x 10 cells, about 125 000 active |
| Size | 366 m x 671 m x 6 m |
| Permeability | about 10<sup>-3</sup> to 2 x 10<sup>4</sup> mD |
| Flow | single phase water at 90 &deg;C |
| Wells | one injector in the center, one producer in each corner |
| Injection | 300 m<sup>3</sup>/day of seawater for 1000 days, about 1.5 pore volumes |
| Chemistry | 10 species, 2 minerals and 1 ion exchanger |

The two waters have the following compositions, in mol/L:

| Species | Formation water | Seawater |
|---|---|---|
| `NA` (Na<sup>+</sup>) | 0.45 | 0.47 |
| `K` (K<sup>+</sup>) | 0.005 | 0.0102 |
| `CA` (Ca<sup>2+</sup>) | 0.02 | 0.0103 |
| `MG` (Mg<sup>2+</sup>) | 0.004 | 0.053 |
| `BA` (Ba<sup>2+</sup>) | 0.0005 | 0 |
| `SR` (Sr<sup>2+</sup>) | 0.001 | 0.00009 |
| `CL` (Cl<sup>-</sup>) | 0.502 | 0.54828 |
| `SO4` (SO<sub>4</sub><sup>2-</sup>) | 0 | 0.0282 |
| `HCO3` (HCO<sub>3</sub><sup>-</sup>) | 0.004 | 0.0023 |

Barium is only found in the formation water and sulphate only in the seawater. Barite (BaSO<sub>4</sub>) can therefore only
form where the two waters mix.

> **NOTE**: The grid and the petrophysics are from SPE10. The water compositions and the amounts of calcite and ion exchanger
> are illustrative values chosen for this tutorial, and do not describe a specific field.

## Part 1: Setting up and running the case

### Step 1: Prepare the input files

The grid properties are taken from the SPE10 files in [opm-data](https://github.com/OPM/opm-data). They are too large to be a
part of this tutorial, so the include file `GRID.INC` is written by the Python script
[prepare_case.py](./opm/prepare_case.py):

```bash
git clone https://github.com/OPM/opm-data.git
python prepare_case.py opm-data/spe10model2
```

`GRID.INC` has the cell sizes, porosity and permeability of layers 36-45, and is written next to the script, where the
[deck](./opm/SPE10_SEAWATER.DATA) is. The second include file, [CALCITE_IONEX.INC](./opm/CALCITE_IONEX.INC), has the amounts of
calcite and ion exchanger in each cell, and is a part of this tutorial.

### Step 2: Define the chemistry

We only point out the keywords for the reactive transport here, and refer to the [OPM Flow
manual](https://opm-project.org/?page_id=955) for the other keywords in the [full deck](./opm/SPE10_SEAWATER.DATA).

Geochemistry is activated with `GEOCHEM` in the `RUNSPEC` section:

```
RUNSPEC

[...]

GEOCHEM
    1* 1e-7 1e-8 CHARGE    /
```

The first item is a JSON file with additional input to the geochemistry solver, which is not needed here. The second and
third items are the material balance and pH convergence tolerances. With `CHARGE`, the pH is calculated from charge balance.

The species, minerals and ion exchanger are defined in the `PROPS` section:

```
PROPS

[...]

SPECIES
    NA K CA MG BA SR CL SO4 HCO3 H    /

MINERAL
    CAL BRT    /

IONEX
    X    /
```

The minerals are given by their nicknames, `CAL` for calcite and `BRT` for barite. Lists of what can be used are found in
the appendices of two of the geochemistry solver tutorials:

- `SPECIES`: [list of basis species](../../geochemx/solution/notebook/main_solution.ipynb)
- `MINERAL`: [list of minerals](../../geochemx/equilibrium_phases/notebook/main_equilibrium_phases.ipynb)

> **NOTE**: Since the pH is calculated from charge balance, any charge imbalance in the input ends up in the pH. Check that
> the positive and negative charges in each water sum to (nearly) the same value before running. Here, the chloride
> concentrations are adjusted to balance the two waters.

### Step 3: Set the initial state

The formation water is the same in all cells, and is given with `SBLK<name>` for each species in the `SOLUTION` section:

```
SOLUTION

[...]

SBLKNA
    132000*0.45    /
SBLKBA
    132000*0.0005    /

[...]
```

The rock is not the same everywhere. Cells with a horizontal permeability above 10 mD are defined as channel sand and the
rest as background, with different amounts of calcite and ion exchanger:

| | Channel sand | Background |
|---|---|---|
| Share of the pore volume | 66 % | 34 % |
| Calcite, `MBLKCAL` (weight fraction of the rock) | 0.005 | 0.03 |
| Ion exchanger, `IBLKX` (mol/L pore volume) | 0.05 | 0.2 |

<div align="center">
    <img src="./figures/rock_types.png" alt="rock_types" style="max-width: 100%;">
</div>

*The rock types in the top, middle and bottom part of the model, seen from above. Inactive cells have almost no pore volume.*

`CALCITE_IONEX.INC` has one value per cell for these two keywords. There is no barite initially:

```
INCLUDE
    'CALCITE_IONEX.INC'    /

MBLKBRT
    132000*0.0    /
```

The simulator equilibrates the water with the minerals and the exchanger before the first time step. The water at the start
of the simulation is therefore not exactly the one given in the deck. Here, the pH is about 6.4 after this step, and the
calcium and bicarbonate concentrations are slightly lower than the input. The output at day 0 is written before this step,
and shows the input values and a pH of 7.

### Step 4: Inject seawater

Wells are defined with the standard keywords, and the composition of the injected water with `WSPECIES`:

```
SCHEDULE

[...]

WSPECIES
    INJ NA   0.47     /
    INJ K    0.0102   /
    INJ CA   0.0103   /
    INJ MG   0.053    /
    INJ SR   9e-05    /
    INJ CL   0.54828  /
    INJ SO4  0.0282   /
    INJ HCO3 0.0023   /
/

TSTEP
    100*10.0    /
```

Species that are not listed, here barium, are not injected.

To follow the produced water over time, the concentrations in the wells are requested in the `SUMMARY` section with
`WTPC<name>`:

```
SUMMARY

[...]

WTPCBA
/
WTPCSO4
/
```

### Step 5: Run the simulation

The case is run in parallel, where `<N>` is the number of processes, for example 4 as in the runs shown in Part 2:

```bash
mpirun -np <N> flow_onephase_geochemistry --enable-opm-rst-file=true SPE10_SEAWATER.DATA
```

> **NOTE**: The command assumes that the folder with `flow_onephase_geochemistry` is in your `PATH`. Otherwise, use the full
> path to the binary, which is in the `bin` folder of the opm-geochemistry build folder, for example
> `/path/to/opm-geochemistry/build/bin/flow_onephase_geochemistry`.

The species and minerals are only written to the restart file with `--enable-opm-rst-file=true`.

The solver for the reactive transport can be chosen with `--geochemistry-transport-solver`:

- `reorder` (default): implicit, the cells are solved one by one in the order of the flow
- `istl`: implicit, all cells are solved together with a linear solver
- `explicit`: limited by the Courant number, with many small substeps in the cells with the highest flow

In a model like this, the flow rate varies by orders of magnitude between the channels and the background. An explicit
scheme needs very small steps because of the cells with the highest flow, while the implicit solvers can use steps of
several days.

### Step 6: Check the run

The end of the terminal output has a summary of the geochemistry:

```
Geochemistry (part of pre/post step)
Simulation time:              1282.37 s
  Transport:                    12.64 s
    Setup:                       2.54 s
    Assembly:                    0.44 s
    Linear solve:                9.66 s
  Chemistry:                  1269.33 s
Overall rank iterations:       717 (avg 7.0, max 7 per time step)
Max. reorder flow loops:         0 (avg 0.0 per solve)
Reorder largest loop:            0 cells
Overall GS iterations:           0 (avg 0.0, max 0 per solve)
ISTL fallbacks:                  0
```

Things to look for:

- **ISTL fallbacks** should be 0. Otherwise, the `reorder` solver failed in some steps and `istl` was used instead.
- **Mass balance**: what is injected minus what is produced should equal the change in the reservoir, in water and minerals.
  For this case, chloride, sulphate and carbonate all balance to within 0.003 % of the injected amount.

## Part 2: Results

### Viewing the results

The results are written to the same folder as the deck, and can be opened in a viewer such as
[ResInsight](https://resinsight.org):

- `SPE10_SEAWATER.UNRST` has the values in each cell at each report step: the species and minerals with the names from the
  deck, for example `SO4` and `BRT`, and the pH as `PH`. Open the grid file `SPE10_SEAWATER.EGRID` to see them in 3D.
- `SPE10_SEAWATER.SMSPEC` and `SPE10_SEAWATER.UNSMRY` have the values over time for the wells, for example `WTPCSO4`.

Species are in mol/L of water and minerals in mol/L of pore volume. The amounts on the ion exchanger are not written to the
files.

### Seawater and barite fronts

<div align="center">
    <img src="./figures/fronts.png" alt="fronts" style="max-width: 100%;">
</div>

*Chloride, sulphate, barium and barite after 100, 400 and 1000 days, seen from above. The values are the mean of the ten
layers, weighted by pore volume.*

Chloride does not react and shows where the seawater has reached. It follows the channels, and after 1000 days 78 % of the
water in the channel sand is seawater, compared to 13 % in the background. Large parts of the background still have
formation water, even though 1.5 pore volumes have been injected. Sulphate follows the same pattern, since only a small part
of it is used to form barite.

Barite forms ahead of the main seawater front. The seawater has over 50 times more sulphate than the formation water has
barium, so a few percent seawater is enough to precipitate most of the barium. Barium is therefore almost gone in the
channels before the seawater has replaced the formation water.

The total amount of barite is 40 kmol after 100 days and 93 kmol after 1000 days. It forms fast in the beginning, when the
seawater spreads through the channels, and slower later on, when it has to enter the background. At day 100, about 90 % of
the barite is in the channel sand. At day 1000, this has decreased to about three quarters.

The pH, which is not shown here, increases from about 6.4 in the formation water to 6.8 where the seawater has taken over.
The water is in equilibrium with calcite, and the seawater has less calcium and bicarbonate, which gives a higher pH.

### Produced water

<div align="center">
    <img src="./figures/produced_water.png" alt="produced_water" style="max-width: 100%;">
</div>

*Produced concentrations in the four producers.*

The four producers see the seawater at different times, depending on how well they are connected to the injector through the
channels. In P2, half of the produced water is seawater after 200 days, while it takes 690 days in P1. The curves rise
gradually, since each well produces a mix of water from fast channels and slower parts of the reservoir.

Barium drops early in all wells, and long before the water has become seawater. It is halved when only 3-5 % of the produced
water is seawater.

### Cation exchange

<div align="center">
    <img src="./figures/cation_exchange.png" alt="cation_exchange" style="max-width: 100%;">
</div>

*Produced concentrations on a scale from formation water (0) to seawater (1).*

Magnesium and potassium arrive later than chloride, since the exchanger takes them up and releases other cations, mainly
sodium and calcium. In P2, chloride is halfway to the seawater value after 200 days, magnesium after 220 days and potassium
after 250 days. Sulphate is not exchanged and almost follows chloride.

The exchanger also affects the barite. It holds barium from the formation water, which is released when the seawater
arrives and then precipitates. Without the exchanger, about 40 % less barite is formed.

### Transport solvers

<div align="center">
    <img src="./figures/timing.png" alt="timing" style="max-width: 75%;">
</div>

*Time spent on the geochemistry with the two implicit solvers.*

The summary of the geochemistry at the end of the terminal output with the two solvers:

<table>
<tr><th><code>reorder</code></th><th><code>istl</code></th></tr>
<tr>
<td valign="top">

```
Geochemistry (part of pre/post step)
Simulation time:              1282.37 s
  Transport:                    12.64 s
    Setup:                       2.54 s
    Assembly:                    0.44 s
    Linear solve:                9.66 s
  Chemistry:                  1269.33 s
Overall rank iterations:       717 (avg 7.0, max 7 per time step)
Max. reorder flow loops:         0 (avg 0.0 per solve)
Reorder largest loop:            0 cells
Overall GS iterations:           0 (avg 0.0, max 0 per solve)
ISTL fallbacks:                  0
```

</td>
<td valign="top">

```
Geochemistry (part of pre/post step)
Simulation time:              1451.04 s
  Transport:                   216.04 s
    Setup:                       2.53 s
    Assembly:                    0.43 s
    Linear solve:              213.08 s
  Chemistry:                  1234.60 s
Overall rank iterations:       717 (avg 7.0, max 7 per time step)
Overall ISTL iterations:     73403 (avg 10.2, max 13 per species)
```

</td>
</tr>
</table>

The lines have the following meaning:

- **Simulation time**: time spent on the geochemistry, split into transport and chemistry. The flow calculations are not
  included.
- **Setup**: collects the water volumes, flow rates and well rates from the flow solution.
- **Assembly**: builds the transport matrix, which is shared by all species.
- **Linear solve**: solves the transport of all species. This is the only part that depends on the solver.
- **Chemistry**: calculates the chemical equilibrium in every cell after the transport.
- **Overall rank iterations**: each process (rank) solves its own part of the reservoir. The solve is repeated until the
  concentrations at the borders between the parts no longer change, here about 7 times per time step.
- **Max. reorder flow loops** and **Reorder largest loop**: the `reorder` solver goes through the cells in the order of the
  flow. Cells where the water flows in a loop have no such order and are solved together. There are no loops in this case.
- **Overall GS iterations**: Gauss-Seidel iterations, which are used for large flow loops.
- **ISTL fallbacks**: number of times the `reorder` solver failed and `istl` was used instead.
- **Overall ISTL iterations**: iterations of the linear solver in `istl`, here about 10 each time a species is solved.

The two solvers give the same results to within the precision of the output files, and need the same number of rank
iterations. The difference is in the linear solve: without flow loops, `reorder` finds the solution by going through the
cells once, while `istl` has to iterate. This makes the transport about 17 times faster with `reorder`. The total run time,
1308 s with `reorder` and 1477 s with `istl`, is still dominated by the chemistry, which is solved in every cell and time
step.

### How long can the time steps be?

The implicit solvers are stable for any step length, but the results still depend on it. Longer steps smear out the fronts,
and the chemistry is only solved once per step, after the transport.

<div align="center">
    <img src="./figures/step_length.png" alt="step_length" style="max-width: 100%;">
</div>

*Produced sulphate in P2 (left) and the total amount of barite (right) with 20-, 10- and 5-day steps. Only the first 600 days
are shown, since the curves are almost the same after that.*

The deck uses 10-day steps. Compared to a run with 5-day steps, the differences are:

| Result | 20-day steps | 10-day steps |
|---|---|---|
| Produced chloride, largest difference | 0.3 % | 0.1 % |
| Produced sulphate, largest difference | 3.6 % | 1.3 % |
| Total barite, day 40 | 38 % | 18 % |
| Total barite, day 100 | 19 % | 8 % |
| Total barite, day 1000 | 0.5 % | 0.3 % |
| Run time | 12 min | 22 min |

The run with 5-day steps takes 42 minutes. The run time is almost proportional to the number of steps, since the chemistry
is solved in every step.

The seawater front and the total barite at the end are not sensitive to the step length. The amount of barite early in the
simulation, the highest barite concentration in single cells, and low barium concentrations in the producers are, and they
still change from 10-day to 5-day steps. Test the step length if such results are important.

### What is not included

The model is simplified, and the following should be kept in mind when the results are used:

- The chemistry is assumed to be in equilibrium in every cell and time step. Reactions that are slow in reality are
  therefore too fast here.
- Barite and calcite do not change the porosity or permeability. The amounts are small here: on average, the barite fills
  about 0.002 % of the pore volume after 1000 days.
- The fronts are smeared out by the size of the grid cells and time steps. Some seawater therefore gets further ahead than
  it should, and barite starts to form too early in some cells.

## Try it yourself

- Run with `--geochemistry-transport-solver=istl` and compare the timings.
- Remove the `IONEX` keyword and see how the breakthrough of magnesium and potassium changes.
- Double the barium in the formation water, `SBLKBA`, to 0.001 mol/L and see how much more barite forms. Increase chloride,
  `SBLKCL`, to 0.503 mol/L to keep the charge balance.
