# Stress error bounds for intermittent equilibrium solves in thermo-elastoplasticity with material activation

A full step and two half steps can agree at an anchor while sharing the same plastic strain error. These files test a single predicted stress history against equilibrium at every node of a prescribed thermal grid. Separate Abaqus analyses compare observations on S550 welds with three and seven passes.

## Start with the data

In MATLAB R2024b, open the directory containing this file and run the following commands. The output folder must be new. The saved data support this calculation without running a finite element solver.

```matlab
repo = pwd;
addpath(fullfile(repo,'Companion'),'-begin');
cfg = run_supplementary('configuration');
out = tempname;
r = run_supplementary('history-summary',out);
disp(r)
t = readtable(fullfile(out,'Resolution.csv'),'TextType','string');
disp(t(t.Group=="Blocks" & t.Scope=="Terminal" & t.Level==2,:))
```

For the fixed-mesh block and weld series the expected totals are 20 configurations, 107 terminal comparisons and 91 comparisons on aligned histories. In the block group, 67 predictions share ten inputs. At a force tolerance of 0.0001 N and a component threshold of 17.5 MPa, the projected estimate accepts 23 terminal predictions and rejects 44. Each result refers to its specified thermal grid.

The [computational guide](Companion/Run_Guide.md) gives the inputs and commands for the full calculations. The [native weld guide](Companion/Portable_Weld_Replay/README.md) gives the Abaqus cases and the extraction procedure. The [figure index](Companion/Figure_Data.csv) identifies plotted data by article figure. The [table index](Companion/Table_Data.csv) gives numerical inputs to the tables.

## Decision thresholds and constrained strips

Run the Python calculations below from the directory containing this file. The output paths must be new. The Python analyses use Python 3.12, NumPy 2.3.5 and pandas 3.0.1.

    python Companion/DecisionStudy/decisions.py decision_tables
    python Companion/DecisionStudy/contrasts.py paired_contrasts
    python Companion/Strip/strip.py strip_results
    python Companion/Strip/summarize.py strip_results
    python Companion/Outputs/compare.py hydrostatic_results
    python Companion/Outputs/summary.py hydrostatic_results
    python Companion/Batch/benchmark.py batches
    python Companion/Batch/summary.py batches

The [decision study](Companion/DecisionStudy/README.md) uses existing results to compute threshold sensitivity, time ratios and marker errors for Table 2 and Table S28. The [strip model](Companion/Strip/README.md) integrates its own equilibrium paths from the prescribed input in Section S23. Its 24 configurations provide 216 predictions for Table S29. These counts are separate from the block and weld comparisons above.

The [hydrostatic stress comparison](Companion/Outputs/README.md) uses the same 216 strip predictions. Table 3 reports the median uncertainty at the outermost integration points. Table S30 counts unresolved decisions across six outputs per prediction. The four output tables separate the section weights, force tolerances, time windows and conversion factors.

The [shared comparison study](Companion/Batch/README.md) in Section 5.10 and Table S31 uses two additional inputs. Each has eight predictions with six hydrostatic outputs. Its 96 distinct comparisons are separate from the 1,296 comparisons in Section 5.9. One tight solve is shared by the same predictions as the loose solve. Total times include all predictions and any second solve needed to resolve an open decision. The [paired contrasts](Companion/DecisionStudy/README.md) group the original decisions by input, report timing pairs and separate the two root observations from the remaining 86 observations.

## Tolerance selection and weld stress differences

The [tolerance study](Companion/Tolerance/README.md) follows the batch experiment. Table S32 pairs six strategies on paths A and B. Table S33 adds one tight history for each of the 24 strip configurations with at least one open decision. Its overall counts include the same predictions for every strategy. The calculation below summarizes the recorded times. The optional timing mode measures a new set of paired runs.

    python Companion/Tolerance/tolerance.py tolerance_results

The [deposition analysis](Companion/Deposition/README.md) reconstructs the temperature drops in Section S18.1 and the signed stress differences at coincident peaks in Section 6.4. It uses the common cooling samples and the 173-, 243- and 383-increment histories in the seven-pass plate.

    python Companion/Deposition/compare.py deposition_results

## Incremental compatibility, computational work and the temperature-dependent plate

The [two elastic increments](Companion/Compatibility/README.md) in Section S16.1 test how a new restraint affects the work identity. The [strip and plate comparisons](Companion/Comparisons/README.md) give the 11-tolerance study in Table S34, paired elapsed times for the plate and the separate effects of marker offsets and ordinate spans.

The [single-sample weld calculations](Companion/ThermalPair/README.md) in Section 7.3 and Table 4 use two grids and three displacement histories on each grid. Each grid contains numeric frame arrays, histories of stress differences, the elementwise dilatation calculation and the signed lines that determine the best common weight. The temperature-dependent calculations use the original temperature scale. The error bounds in Section 6 use constant elastic moduli and a separate material law.

## Scientific data

All paths in the table start in `Companion`. The main stress results are in `Enclosure/Complement/Results`. This folder contains primary calculation outputs and summaries that can be regenerated with the entry above.

| Question | Inputs and code | Results |
| --- | --- | --- |
| How can two estimates share a stress error? | `Computation/02_Code/matlab` and `Computation/10_Extension_Theory` | Exact fibre histories, branch conditions and state corrections |
| Where does an error originate? | `Computation/09_Extension_3D` and `Computation/10_Extension_Theory/three_dimensional_diagnostic` | Same-entry replays, signed transport and paired refinements |
| What does a stationary insertion test? | `Computation/09_Extension_3D/Results` | Equivalent inputs and aligned schedules |
| Which controls transfer to different load paths? | `Computation/11_Extension_Control` | Development, selection and evaluation by history |
| Which estimates resolve a stress decision? | `Enclosure` and `Enclosure/Complement` | Intervals, force screens, linear transport, nonlinear replay, optimal corrections and paired costs |
| What changes as weld metal is added? | `Enclosure/Complement/Growth` and `Portable_Weld_Replay` | Activation, thermal interpolation, plastic memory and released fields |
| What can surface observations distinguish? | `Enclosure/Complement/Physical` and `Enclosure/Complement/Released` | Thermal and stress profiles, contact balance, observation operators and joint uncertainty in spatial sampling |
| Which physical inputs control the computed response? | `Computation/12_Extension_Weld` through `Computation/15_Extension_Table_Contact` | Element, heat source, expansion, gravity and support contrasts |

The fibre examples use normalized scales. Dimensional calculations use N, mm, s, MPa and °C. The weld observations are coordinates extracted from the published vector plots of [Wang and Qian](https://doi.org/10.1016/j.ijfatigue.2022.106992). Numerical targets, measured profiles and computed fields have separate identifiers. A spatial marker or a time sample belongs to its parent record.

MATLAB runs the constitutive models, solves the discrete equilibrium problems and analyses the data. Native reconstruction requires licensed Abaqus/Standard and its Python environment. No user subroutine is required. Keep the supplied file structure and preserve binary files and line endings. Use a short local path on Windows.

