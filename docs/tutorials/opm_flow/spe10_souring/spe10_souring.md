# Reservoir Souring during Water Injection

This tutorial shows how to model reservoir souring in a 3D field case with geochemistry in OPM Flow. Souring means that
hydrogen sulphide (H<sub>2</sub>S) forms in the reservoir after water injection has started. H<sub>2</sub>S is toxic and
corrosive, so it matters when it reaches the producers and how much there is.

The H<sub>2</sub>S is made by bacteria that live on sulphate and organic acids. Seawater has a lot of sulphate, and
water produced from an oil reservoir often has organic acids, mostly acetate. If the two are mixed and injected, the
bacteria get both. The rock can slow the H<sub>2</sub>S down: if it has iron minerals such as siderite
(FeCO<sub>3</sub>), the H<sub>2</sub>S reacts with the iron and is left behind as iron sulphide (FeS).

In this case, seawater is injected in a water-filled reservoir for 400 days. After that, half of the injected water is
produced water with acetate, and H<sub>2</sub>S starts to form. We look at two questions:

- When does H<sub>2</sub>S reach the producers, and how much is produced?
- How much does a small amount of siderite delay it?

The reservoir is the ten uppermost layers of [SPE10 model 2](https://www.spe.org/web/csp/datasets/set02.htm), a
benchmark from the Tenth SPE Comparative Solution Project ([Christie and Blunt,
2001](https://doi.org/10.2118/72469-PA)). The case is a modified version of SPE10, and this is not the benchmark study
as it was given. The results can therefore not be compared with published SPE10 results.

The tutorial has two parts:

- [Part 1](#part-1-setting-up-and-running-the-case) is a walkthrough of the deck, with focus on how the souring
  reactions are added to the geochemistry solver.
- [Part 2](#part-2-results) shows the results: where H<sub>2</sub>S forms, when it is produced, how siderite delays it,
  and how the chemistry can be calculated faster with a splay tree.

> **NOTE**: New to 3D cases with geochemistry? The tutorial [Seawater injection in a channelized
> reservoir](../spe10_seawater/spe10_seawater.md) explains the steps we only mention briefly here.

<div align="center">
    <img src="./figures/h2s_3d.gif" alt="h2s_3d" style="max-width: 100%;">
</div>

*Cells with more than 1 mmol/L H<sub>2</sub>S, without siderite (left) and with siderite (right).*

<div align="center">
    <img src="./figures/souring_setup.png" alt="setup" style="max-width: 70%;">
</div>

*The reservoir and the wells, colored by horizontal permeability: the whole model (left) and without the top five layers
(right). The vertical direction is exaggerated 15 times.*

The layers are from the Tarbert formation. The permeability varies a lot, but more gradually than in a channelized
reservoir, so the water reaches most of the reservoir.

| Property | Value |
|---|---|
| Grid | SPE10 model 2, layers 1-10 (Tarbert): 60 x 220 x 10 cells, about 130 000 active |
| Size | 366 m x 671 m x 6 m |
| Permeability | about 3 x 10<sup>-3</sup> to 2 x 10<sup>4</sup> mD |
| Flow | single phase water at 60 &deg;C |
| Wells | one injector in the center, one producer in each corner |
| Injection | 300 m<sup>3</sup>/day for 3000 days, about 3.3 pore volumes |
| Chemistry | 9 species and 2 minerals |

The waters have the following compositions, in mol/L:

| Species | Formation water | Seawater, day 0-400 | Mixed water, day 400-3000 |
|---|---|---|---|
| `NA` (Na<sup>+</sup>) | 0.45 | 0.47 | 0.46 |
| `CA` (Ca<sup>2+</sup>) | 0.02 | 0.0103 | 0.01515 |
| `MG` (Mg<sup>2+</sup>) | 0.004 | 0.053 | 0.0285 |
| `CL` (Cl<sup>-</sup>) | 0.494 | 0.5379 | 0.51095 |
| `SO4` (SO<sub>4</sub><sup>2-</sup>) | 0 | 0.0282 | 0.0141 |
| `HCO3` (HCO<sub>3</sub><sup>-</sup>) | 0.004 | 0.0023 | 0.00315 |
| `ACT-` (acetate, CH<sub>3</sub>COO<sup>-</sup>) | 0 | 0 | 0.005 |
| `FD+2` (Fe<sup>2+</sup>) | 0 | 0 | 0 |

The mixed water is half seawater and half produced water. The produced water comes from another part of the field and
has 10 mmol/L acetate. The compositions do not describe a specific field, but the two values that matter most for the
souring are in line with the literature:

- **Acetate**: up to 18 mmol/L has been measured in North Sea formation waters, and [Hubbard et al.
  (2014)](https://doi.org/10.3389/fmicb.2014.00480) use 10 mmol/kg in a similar souring model.
- **Siderite**: we use 0.01 % of the rock weight, the same in all cells. Sandstones often have more. [Lawan et al.
  (2021)](https://doi.org/10.1016/j.marpetgeo.2021.104993) found nearly 1 % on average in one type of sandstone in the
  Brent Group, which the Tarbert formation is a part of. However, most of it is not in contact with the water. [Alkan et
  al. (2024)](https://doi.org/10.3390/en17112681) assume that 1 % of it can react, and 1 % of 1 % is 0.01 %.

The amount of siderite in the deck should therefore be seen as the siderite that can react, not all of it.

## Part 1: Setting up and running the case

### Step 1: Prepare the input files

The grid properties are taken from the SPE10 files in [opm-data](https://github.com/OPM/opm-data). The include file
`GRID.INC` is written by the Python script [prepare_case.py](./opm/prepare_case.py):

```bash
git clone https://github.com/OPM/opm-data.git
python prepare_case.py opm-data/spe10model2
```

`GRID.INC` is written next to the script, where the [deck](./opm/SPE10_SOURING.DATA) and the [JSON
file](./opm/souring.json) with the souring reactions are.

### Step 2: Add the souring reactions

Geochemistry is activated with `GEOCHEM` in the `RUNSPEC` section:

```
RUNSPEC

[...]

GEOCHEM
    souring.json 1e-7 1e-8 CHARGE    /
```

The first item is a JSON file with additional input to the geochemistry solver. The second and third items are the
material balance and pH convergence tolerances. With `CHARGE`, the pH is calculated from charge balance.

The geochemistry solver has both sulphate and sulphide in its database, but as two separate species that do not react
with each other. This is fine in most cases, since the reaction does not happen without bacteria. For souring we have to
add it. The bacteria use acetate to turn sulphate into sulphide:

CH<sub>3</sub>COO<sup>-</sup> + SO<sub>4</sub><sup>2-</sup> &rarr; HS<sup>-</sup> + 2 HCO<sub>3</sub><sup>-</sup>

We do this in [souring.json](./opm/souring.json):

```json
{
    "BASIS_SPECIES": [
        "FD+2 4 55.847 / HKF -21870 -22050 -25.3 -0.7867 -9.6969 9.5479 -2.378 14.786 -4.6437 1.4382 /",
        "ACT- 4 59.044 / HKF -88270 -116160 20.6 7.7525 8.6996 7.5825 -3.1385 26.3 -3.86 1.3182 /"
    ],
    "SECONDARY_SPECIES": [
        "HACT = ACT- + H+ / HKF -94760 -116100 42.7 11.6198 5.218 2.5088 -2.9946 42.076 -1.5417 -0.15 /",
        "HSm- = ACT- + SO4-2 - 2HCO3- / HKF 2860 -3850 16.3 5.0119 4.9799 3.4765 -2.9849 3.42 -6.27 1.441 /",
        "H2Sm = ACT- + SO4-2 - 2HCO3- + H+ / HKF -6673 -9001 30 6.5097 6.7724 5.9646 -3.059 32.3 4.73 -0.1 /"
    ],
    "MINERAL_PHASES": [
        "SIDD = FD+2 + HCO3- - H+ / HKF 29.378 -162414 -179173 25.1 11.63 26.8 0 885 /",
        "FESD = FD+2 + ACT- + SO4-2 - 2HCO3- - H+ / HKF 18.2 -24084 -24000 14.41 5.19 26.4 0 411 /"
    ]
}
```

- `BASIS_SPECIES`: iron (`FD+2`) and acetate (`ACT-`). These are transported with the water, like the other species in
  the deck.
- `SECONDARY_SPECIES`: species that are made from the basis species. `HSm-` is the reaction above, and `H2Sm` is the
  same with one more H<sup>+</sup>. `HACT` is acetic acid.
- `MINERAL_PHASES`: siderite (`SIDD`) and iron sulphide (`FESD`). Iron sulphide is also written with acetate and
  sulphate, since these are what the sulphide is made from.

The numbers after `HKF` are thermodynamic data, explained in [this
tutorial](../../geochemx/transport/notebook/main_transport.ipynb). They are the standard values for these species and
minerals. Only the way the reactions are written is new. The new names keep the species apart from iron, sulphide and
siderite in the database.

With these reactions, sulphate and acetate react until one of them is used up. If there is siderite, it removes the
sulphide:

FeCO<sub>3</sub> + HS<sup>-</sup> &rarr; FeS + HCO<sub>3</sub><sup>-</sup>

The species and minerals are then listed in the `PROPS` section. The secondary species are not included, since the
solver finds them itself:

```
PROPS

[...]

SPECIES
    NA CA MG CL SO4 HCO3 ACT- FD+2 H    /

MINERAL
    SIDD FESD    /
```

> **NOTE**: The output has the total concentration of each basis species, and H<sub>2</sub>S is not written as a species
> of its own. The acetate and sulphate that have turned into H<sub>2</sub>S are still counted in `ACT-` and `SO4`. Since
> they react until one of them is used up, the H<sub>2</sub>S concentration is the smaller of `ACT-` and `SO4`. In this
> tutorial, H<sub>2</sub>S means the sum of H<sub>2</sub>S and HS<sup>-</sup> in the water.

### Step 3: Set the initial state

The reservoir is filled with formation water without sulphate and acetate, given with `SBLK<name>`. The minerals are
given as weight fractions of the rock with `MBLK<name>`:

```
SOLUTION

[...]

MBLKSIDD
    132000*0.0001    /
MBLKFESD
    132000*0.0    /
```

This corresponds to about 10 mmol siderite per liter of pore volume on average. One mole of siderite removes one mole of
H<sub>2</sub>S.

To run the case without siderite, remove `MBLKSIDD` and `MBLKFESD` here and the `MINERAL` keyword in the `PROPS`
section.

### Step 4: Inject seawater and mixed water

The composition of the injected water is given with `WSPECIES`, and is changed after 400 days:

```
SCHEDULE

[...]

-- Seawater, mol/L
WSPECIES
    INJ SO4 0.0282    /
    INJ ACT- 0.0    /
    [...]
/

TSTEP
    20*20.0    /

-- Half seawater and half produced water, mol/L
WSPECIES
    INJ SO4 0.0141    /
    INJ ACT- 0.005    /
    [...]
/

TSTEP
    130*20.0    /
```

There is more sulphate than acetate in the mixed water, so the acetate limits the souring. The injected water can give
at most 5 mmol/L H<sub>2</sub>S, which is about 170 mg per liter of water.

To follow the H<sub>2</sub>S in the producers, we need both `WTPCACT-` and `WTPCSO4` in the `SUMMARY` section.

### Step 5: Run the simulation

The case is run in parallel, where `<N>` is the number of processes, for example 4 as in the runs shown in Part 2:

```bash
mpirun -np <N> flow_onephase_geochemistry --enable-opm-rst-file=true SPE10_SOURING.DATA
```

> **NOTE**: The command assumes that the folder with `flow_onephase_geochemistry` is in your `PATH`. Otherwise, use the
> full path to the binary. Run it from the folder with the deck, since the path to `souring.json` is relative to where
> the simulation is started.

The species and minerals are only written to the restart file with `--enable-opm-rst-file=true`.

### Step 6: Check the run

The summary at the end of the terminal output shows the time spent on the geochemistry. The lines are explained in the
[seawater tutorial](../spe10_seawater/spe10_seawater.md#transport-solvers):

```
Geochemistry (part of pre/post step)
Simulation time:              1052.54 s
  Transport:                    20.84 s
    Setup:                       4.15 s
    Assembly:                    0.63 s
    Linear solve:               16.07 s
  Chemistry:                  1031.05 s
Overall rank iterations:      1210 (avg 7.9, max 8 per time step)
Max. reorder flow loops:         0 (avg 0.0 per solve)
Reorder largest loop:            0 cells
Overall GS iterations:           0 (avg 0.0, max 0 per solve)
ISTL fallbacks:                  0
```

Two things are worth checking in a case like this:

- **Mass balance**: what is injected minus what is produced should equal the change in the reservoir, in water and
  minerals. Here, chloride, sulphate and acetate balance to within 0.005 % of the injected amount.
- **Minerals**: the amounts should not be negative. This is most likely to happen when a mineral is used up, as siderite
  is here.

## Part 2: Results

### Where H<sub>2</sub>S forms

<div align="center">
    <img src="./figures/h2s_siderite_maps.png" alt="h2s_siderite_maps" style="max-width: 100%;">
</div>

*H<sub>2</sub>S without siderite (top), H<sub>2</sub>S with siderite (middle) and siderite left (bottom) after 800, 1600
and 3000 days, seen from above. The values are the mean of the ten layers, weighted by pore volume.*

No H<sub>2</sub>S forms in the first 400 days, since there is no acetate. After that, it forms as soon as the mixed
water enters the reservoir, and is carried with the water towards the producers.

Without siderite, the H<sub>2</sub>S moves as fast as the water. After 1600 days, 84 % of the pore volume has more than
1 mmol/L. With siderite, it is only 49 %. The H<sub>2</sub>S can only move on when the siderite behind it is used up, so
the area with H<sub>2</sub>S in the middle row matches the area without siderite in the bottom row.

### When H<sub>2</sub>S reaches the producers

<div align="center">
    <img src="./figures/h2s_producers.png" alt="h2s_producers" style="max-width: 100%;">
</div>

*H<sub>2</sub>S in the produced water. The dotted line shows when the injection of acetate starts.*

The table shows when the H<sub>2</sub>S in the produced water passes 1 mmol/L:

| | P1 | P2 | P3 | P4 |
|---|---|---|---|---|
| Without siderite | day 796 | day 636 | day 840 | day 1238 |
| With siderite | day 1691 | day 1076 | day 1654 | day 2988 |
| Delay | 895 days | 440 days | 814 days | 1750 days |

P2 is best connected to the injector. It produces half of the water and gets H<sub>2</sub>S first, while P4 only
produces 9 % of the water and gets it last.

Counted from day 400, when the acetate injection starts, it takes about three times as long with siderite in all four
wells. This can be explained with a simple calculation: each liter of pore volume has about 10 mmol siderite, and each
liter of injected water brings 5 mmol H<sub>2</sub>S. It takes two liters of water to use up the siderite, and one more
to fill the pore volume with water with H<sub>2</sub>S, so three in total.

The siderite only delays the H<sub>2</sub>S. When it is used up along the path to a well, the concentration rises
towards the same 5 mmol/L as without siderite. This is also why a small error in the amount of reactive siderite has a
large effect on the time of arrival.

### Where the H<sub>2</sub>S ends up

In total, 3900 kmol of acetate is injected, and all of it turns into H<sub>2</sub>S. After 3000 days it is found here:

| kmol | Without siderite | With siderite |
|---|---|---|
| Produced | 2690 | 1390 |
| In the water in the reservoir | 1210 | 877 |
| Iron sulphide | 0 | 1634 |

The siderite has removed 42 % of the H<sub>2</sub>S, and the amount that is produced is almost halved. About 60 % of the
siderite is used up. The rest is mostly in parts of the reservoir where little of the injected water has been.

### Faster chemistry with a splay tree

Almost all of the run time is spent on the chemistry, which is solved in every cell in every time step. Many of the
cells have nearly the same water, and it is a waste of time to solve the same problem over and over. The geochemistry
solver can therefore store its solutions in a *splay tree*, a search tree where the latest solutions are the fastest to
find. When a cell has nearly the same water as one that has already been solved, the stored solution is used.

The splay tree is switched on with the fifth item of `GEOCHEM`, the resolution:

```
GEOCHEM
    souring.json 1e-7 1e-8 CHARGE 100    /
```

The resolution decides how similar two waters must be. With 100, the concentrations must be within about 2 % of each
other, and with 1000 within about 0.2 %. A lower number gives more reuse, but less accurate results. The default is 0,
which means that the splay tree is not used.

<div align="center">
    <img src="./figures/splay_tree_timing.png" alt="splay_tree_timing" style="max-width: 75%;">
</div>

*Time spent on the geochemistry without splay tree (normal) and with a resolution of 1000 and 100.*

With a resolution of 100, 78 % of the chemistry solves are skipped, and the total run time goes from 18 to 7 minutes.
With 1000, almost half of the solves are skipped, but the run is only 12 % faster. The number of skipped solves is shown
in the summary at the end of the terminal output:

```
Splay tree lookups:        5517097 (78.1 % of chemistry solves skipped)
```

<div align="center">
    <img src="./figures/splay_tree_producers.png" alt="splay_tree_producers" style="max-width: 100%;">
</div>

*Difference in produced H<sub>2</sub>S from the run without splay tree.*

| Largest difference from the normal run | Resolution 1000 | Resolution 100 |
|---|---|---|
| H<sub>2</sub>S in the producers (mmol/L) | 0.0003 | 0.003 |
| H<sub>2</sub>S, 99 % of the cells (mmol/L) | 0.0003 | 0.008 |
| H<sub>2</sub>S, all cells (mmol/L) | 0.04 | 0.5 |
| Siderite, all cells (% of initial) | 0.3 | 1.6 |

The differences in the producers are far too small to matter. Single cells can have larger differences when the
H<sub>2</sub>S front passes, since the concentration then rises from 0 to 5 mmol/L in a few time steps. A small shift in
time gives a large difference, but it is gone a step or two later.

How much faster it gets, and how accurate it is, depends on the case. Compare with a normal run, for example over a
shorter period, before using the splay tree in a new case.

### How long can the time steps be?

The deck uses 20-day steps. To see how much the step length matters, the case with siderite was also run with 40- and
10-day steps:

<div align="center">
    <img src="./figures/step_length.png" alt="step_length" style="max-width: 100%;">
</div>

*H<sub>2</sub>S in the produced water with 40-, 20- and 10-day steps.*

| | 40-day steps | 20-day steps | 10-day steps |
|---|---|---|---|
| H<sub>2</sub>S above 0.1 mmol/L in P1 | day 1119 | day 1280 | day 1376 |
| H<sub>2</sub>S above 0.1 mmol/L in P2 | day 674 | day 800 | day 866 |
| H<sub>2</sub>S above 0.1 mmol/L in P3 | day 1233 | day 1311 | day 1355 |
| H<sub>2</sub>S above 0.1 mmol/L in P4 | day 2261 | day 2412 | day 2476 |
| H<sub>2</sub>S above 1 mmol/L in P1 | day 1727 | day 1691 | day 1659 |
| H<sub>2</sub>S above 1 mmol/L in P2 | day 1090 | day 1076 | day 1069 |
| H<sub>2</sub>S above 1 mmol/L in P3 | day 1667 | day 1654 | day 1647 |
| H<sub>2</sub>S above 1 mmol/L in P4 | day 2965 | day 2988 | day 2996 |
| H<sub>2</sub>S produced (kmol) | 1398 | 1390 | 1386 |
| Run time | 9 min | 18 min | 35 min |

The total amount of H<sub>2</sub>S is almost the same in all three runs. The time it passes 1 mmol/L is also similar,
within about two months of the run with 10-day steps. This is little compared to the delay from the siderite, which is
more than a year in all wells.

The first traces are more sensitive. Longer steps smear out the front, so a little H<sub>2</sub>S gets ahead of it and
arrives too early. Compared to 10-day steps, it passes 0.1 mmol/L 1-3 months earlier with 20-day steps, and 4-8 months
earlier with 40-day steps. Even 10-day steps may not be short enough for an exact value, since the time still changes
when the steps get shorter.

The run time is almost proportional to the number of steps, so the choice depends on what the results are used for:

- **40-day steps** are fine for a quick look at the main results.
- **20-day steps** are a good balance in this case.
- **10-day steps** or shorter should be used if the first traces are important, for example if the limit for
  H<sub>2</sub>S is very low.

With 20-day steps, the error from the step length is more than 20 times larger in the producers than the error from a
splay tree with a resolution of 100. Spending the saved time on shorter steps should therefore give more accurate
results than solving everything.

### What is not included

Souring in a real reservoir is more complicated than in this model. Keep the following in mind when the results are
used:

- **The bacteria are not modeled.** All the acetate turns into H<sub>2</sub>S at once, as long as there is sulphate. In
  reality, the bacteria need time to grow, only live at certain temperatures, and may not use all of it. This
  assumption alone gives the worst case for how much and how early H<sub>2</sub>S forms.
- **The reaction with siderite is also instant.** If it is slow compared to the flow, some H<sub>2</sub>S gets past the
  siderite and arrives earlier.
- **The formation water has no acetate.** Real formation water often has, and H<sub>2</sub>S will then also form where
  it mixes with the seawater, before any produced water is injected.
- **There is only water.** In an oil reservoir, some of the H<sub>2</sub>S goes into the oil and gas, which changes when
  and where it is produced.
- **The minerals do not change the porosity or permeability.** The amounts are very small here.

## Try it yourself

- Switch on the splay tree with a resolution of 100, and see how much faster the case runs on your computer.
- Double the siderite, `MBLKSIDD`, to 0.0002. How long does it take before H<sub>2</sub>S reaches P2? Use the simple
  calculation above to guess first.
- Remove the sulphate from the injected water, as some fields do to avoid souring. Set `SO4` to 0.001 mol/L in both
  `WSPECIES` keywords, and increase `CL` by 0.0544 mol/L in the seawater and 0.0262 mol/L in the mixed water to keep the
  charge balance. What limits the H<sub>2</sub>S now?

## References

- Alkan, H., K&ouml;gler, F., Namazova, G., Hatscher, S., Jelinek, W. and Amro, M. (2024). Assessment of the Biogenic
  Souring in Oil Reservoirs under Secondary and Tertiary Oil Recovery. *Energies*, 17(11), 2681.
- Christie, M. A. and Blunt, M. J. (2001). Tenth SPE Comparative Solution Project: A Comparison of Upscaling Techniques.
  *SPE Reservoir Evaluation & Engineering*, 4(4), 308-317.
- Hubbard, C. G., et al. (2014). Isotopic insights into microbial sulfur cycling in oil reservoirs. *Frontiers in
  Microbiology*, 5, 480. The North Sea values are from Warren and Smalley (1994), North Sea Formation Waters Atlas.
- Lawan, A. Y., Worden, R. H., Utley, J. E. P. and Crowley, S. F. (2021). Sedimentological and diagenetic controls on
  the reservoir quality of marginal marine sandstones buried to moderate depths and temperatures: Brent Province, UK
  North Sea. *Marine and Petroleum Geology*, 128, 104993.
