# Native weld reconstruction

This package calculates heat transfer and the associated mechanical response for 19 base cases and 17 contact variants. The catalogue includes the strict control experiment that stopped during deposition. Seven paired mechanical runs are also generated directly from the base inputs. It contains Abaqus inputs, model and mesh metadata, material data and extraction programs. Abaqus generates the thermal and mechanical ODB files during execution.

## Environment

Use MATLAB R2024b and a licensed Abaqus/Standard 2025 installation. Extraction uses Abaqus Python and NumPy. The supplied cases use built-in material models. Select the Abaqus launcher on the receiving workstation and use fresh absolute ASCII directories for native runtime files.

Each case uses two CPUs. The `plate20_C3D8R`, `plate20_C3D8` and `plate20_C3D20R` cases use 4 GB job memory. Other cases use 2 GB. The values for every case are stored in `cases.json`.

## MATLAB entry

The primary repository entry exposes all replay actions

```matlab
repositoryRoot = pwd;
addpath(fullfile(repositoryRoot,'Companion'),'-begin');
abq = 'C:/SIMULIA/Commands/abaqus.bat';
r = run_supplementary('weld','plate20_C3D8','',abq,'verify');
r = run_supplementary('weld','plate20_C3D8', ...
    'C:/weld_runtime/plate20_prepare',abq,'prepare');
```

The verify action checks the packaged inputs. The prepare action creates a new runtime and its executable `replay_commands.cmd`. Both use the `Assets` files named by content hash and the destination filenames specified in `cases.json`.

A full reconstruction requires a separate fresh directory

```matlab
r = run_supplementary('weld','plate20_C3D8', ...
    'C:/weld_runtime/plate20_run',abq,'run');
```

The run action executes thermal and mechanical jobs in sequence, checks successful completion and exports their results. A thermal-only case performs only the heat-transfer calculation and the associated extraction.

Re-export a completed case with unchanged inputs

```matlab
r = run_supplementary('weld','plate20_C3D8', ...
    'C:/weld_runtime/plate20_run',abq,'export');
```

The direct entry `weld_replay(caseId,outputDir,abaqusCommand,mode)` exposes the same four actions when this directory is on the MATLAB path.

## Base cases and outputs

| Case identifier | Calculation | Principal exported quantities |
| --- | --- | --- |
| `plate20_C3D8R` | Heat transfer and reduced-integration mechanics | Surface and centroid stresses, energy histories |
| `plate20_C3D8` | Heat transfer and full-integration mechanics | Surface and centroid stresses |
| `plate20_C3D20R` | Heat transfer and quadratic mechanics | Surface and centroid stresses with midside temperature transfer |
| `plate20_expansion` | Integrated thermal expansion interpretation | Surface stresses |
| `plate20_contact` | Unilateral table support with gravity | Surface stresses, contact and bottom-surface histories |
| `plate20_bilateral_gravity` | Bilateral support with gravity | Surface stresses and balance quantities |
| `plate10_frozen` | Fixed-parameter three-pass transfer | Temperature histories and surface stresses |
| `ETA20_GAP45` | Temperature-selected coarse case | Temperature histories and surface stresses |
| `ETA20_GAP25`, `ETA20_GAP65` | Absorption 0.20 selection cases | Temperature histories |
| `ETA28_GAP25`, `ETA28_GAP45`, `ETA28_GAP65` | Absorption 0.28 selection cases | Temperature histories |
| `ETA36_GAP25`, `ETA36_GAP45`, `ETA36_GAP65` | Absorption 0.36 selection cases | Temperature histories |
| `SOURCE_B08_C04` | Fine broad source | Temperature histories and surface and centroid stresses |
| `SOURCE_B06_C03` | Fine intermediate source | Temperature histories |
| `SOURCE_B04_C02` | Fine narrow source | Temperature histories and surface and centroid stresses |

The `plate20` inputs identify their mechanical job in each native filename. Their exported files include the corresponding job prefix. The `plate10`, `ETA` and `SOURCE` cases use `temperature_history.csv`, `surface_stress.csv` and `summary.json` as applicable. Inspect each case's exporter definitions in `cases.json` for exact names.

## Contact cases and prescribed increment sizes

Every suffix below follows `plate20_contact_` in `cases.json`. The heating divisor gives the duration of one heating segment divided by the maximum allowed increment. Section S20 defines solver controls and force comparisons.

| Suffix | Integration and support |
| --- | --- |
| `cap32`, `cap64` | Change the heating divisor for the first pass |
| `full32`, `full64` | Change the divisor for every pass |
| `spring2`, `spring3` | Vertical springs of 0.01 or 0.001 N/mm |
| `double` | Full nodal output precision |
| `tight`, `tightWeak`, `tightFine` | Moderate force controls with standard support, 0.01 N/mm springs or divisor 32 throughout |
| `tightExtreme` | Strict controls throughout |
| `tightSwitch2`, `tightSwitch32`, `tightSwitch64` | Strict controls to step 22 and moderate controls from step 23, without springs |
| `tightSupport2`, `tightSupport32`, `tightSupport64` | Same changes with 0.01 N/mm springs |

Use the following names to rebuild the physical comparison. `native` must be an empty ASCII working directory outside the repository. `weld-increments` reuses the thermal database of `contact` and excludes the strict experiment that stopped in step 94. `paired-increments` constructs the bilateral, wide and narrow jobs from their base decks and copies the paired temperature histories. The wide and narrow base cases already supply divisor 2. The contact base case supplies divisor 2 and the two `full` cases supply divisors 32 and 64.

```matlab
native = 'C:/weld_runtime/Physical';
mkdir(native)
id = {'plate20_contact','SOURCE_B08_C04','SOURCE_B04_C02'};
folder = {'contact','SOURCE_B08_C04','SOURCE_B04_C02'};
for k = 1:3
    run_supplementary('weld',id{k},fullfile(native,folder{k}),abq,'run');
end
run_supplementary('weld-increments',fullfile(native,'contact'),native,abq);
run_supplementary('paired-increments',native,abq,'Bilateral',[2 32 64],'run');
run_supplementary('paired-increments',native,abq,'Wide',[32 64],'run');
run_supplementary('paired-increments',native,abq,'Narrow',[32 64],'run');
```

For a separate strict-control experiment use `plate20_contact_tightExtreme` in a fresh folder named `tightExtreme` under `native`. The published calculation reached the minimum time increment at the addition of segment 5 in pass 5. Its output contributes only the activation event and the residual at the final attempt. The extraction reads this case if its status file is present. No stress field from the halted run enters a comparison.

### Extracting all physical fields

Call the following command in a Windows terminal with the Abaqus launcher on the search path. Match the input path to `native`. The output directory must be new. For native jobs use short paths and a working copy of the entire repository. The extractor locates the bilateral reference field by its relative path.

```text
abaqus python "C:/study/Companion/Enclosure/Complement/extract_weld_fields.py" C:/weld_runtime/Physical C:/weld_runtime/Fields
```

The command opens the databases read only. It compares fields on common step ends, tracks active material and writes the following four data sets.

| Folder | Content and order |
| --- | --- |
| `Thermal` | Parent-metal node locations, step times and nodal temperatures for the seven-pass, wide and narrow cases |
| `Growth` | All 5049 nodal temperatures in °C for each of 383 samples, with consecutive node labels within each sample, stored as little-endian single precision |
| `Physical` | Thermocouples, surface stresses, force and moment balances, and contact histories at the original solver increments |
| `Released` | Paired step-end differences and released stresses for 18 fields in little-endian double precision, with the six physical stress components contiguous at each point |

For the released stresses the component order is 11, 22, 33, 12, 13, 23. Point numbers increase within each element and elements follow the native labels. The seven-pass mesh has eight integration points per brick and the three-pass mesh has one. The binary representation preserves the values available from the output database.

To run the MATLAB workflow on regenerated inputs, copy these four folders into `Companion/Enclosure/Complement` in a separate working copy, then start MATLAB in that copy. Keep the complete directory structure. The bilateral reference values used at the base divisor come from `Computation/15_Extension_Table_Contact/Runs/Bilateral_Gravity`. The extractor checks the same coordinates and stresses against the new `Bilateral2` solve. Use `weld-observations` to regenerate surface values, marker pairs and registration intervals. Recompute both `history-analysis` and `deposition` in fresh destinations for a new thermal extraction.

## Direct native execution

After preparation, run `replay_commands.cmd` from its generated case directory. For `plate20_C3D8`, the central native commands are

```bat
call "C:\SIMULIA\Commands\abaqus.bat" job=heat input=heat.inp cpus=2 interactive
call "C:\SIMULIA\Commands\abaqus.bat" job=order_C3D8 input=order_C3D8.inp cpus=2 interactive
call "C:\SIMULIA\Commands\abaqus.bat" python export_order_variant.py order_C3D8
```

The prepared command file uses the configured launcher and case-specific memory environment. It includes all required exporters and stops if a command fails.

## Quantities and comparison

Surface stress exports use averaged element-nodal extrapolations at the physical coordinates used for the article comparisons. Temperatures use degrees Celsius, spatial coordinates use mm and stresses use MPa. Heat-input and energy outputs carry their W and J units in the corresponding fields.

Compare reconstructions at common coordinates and times using the processing definitions in Supplementary Information Sections S8 to S12. The absolute force-balance and scaled balance quantities remain separate. Thermal input, activation sensible enthalpy and temperature-threshold volumes are also reported as distinct quantities.

The native numerical outputs supplied with the article provide reference data for comparisons. Reconstructing a case creates new solver outputs. Numerical differences depend on floating point precision and the time increments accepted by the solver.

The contact case reports the physical and absolute balance criteria in `table_C3D8_contact_audit.json`. The `contact` field of the MATLAB result lists the unmet criteria and the separate scaled balance result. Execution status describes completion of the solves and data extraction. Read `contact.all_criteria_met` for the combined decision. The six entries in `contact.absolute_balance` follow Table S17. At the saved step ends, the absolute criteria are 0.0002 N for force and 0.03 N mm for moment. The pressure integral and the three history comparisons use 0.0002 N. In the base case the pressure integral meets its criterion and the other five comparisons exceed their thresholds. The six cases with a change of controls after the first dwell meet all six absolute criteria. The extraction retains the measured discrepancies, evaluates force and moment components against their reaction scales and writes the kinematic and strain fields. Missing inputs, nonfinite balance measures, other failed contact conditions and failed scaled balances stop execution.

## Additional fields from the saved databases

The four cases `ETA20_GAP45`, `SOURCE_B08_C04`, `SOURCE_B06_C03` and `SOURCE_B04_C02` evaluate activation states and the volumes that reach 1400 and 1500 degrees Celsius. The two source scales at the extremes also include the mechanical response. For the coarse geometry, the matched mechanical case is `ETA20_GAP45`. Use `gauss_maximum_temperature.csv` for each element and integration point and `threshold_volumes.csv` for each pass and the full history. The activation enthalpy uses temperatures on the newly active volume and the material specific heat relative to 36 degrees Celsius.

The three fully integrated linear brick cases `plate20_C3D8`, `plate20_bilateral_gravity` and `plate20_contact` supply the reaction and moment components, their absolute scales and the gravity term in files ending in `_scaled_balance.csv`. The support comparison uses the same gravity on the second and third cases. The first two isolate gravity. Each of the three jobs exports a table ending in `_strain.csv` for the last frames before and after release. The contact case also exports displacement gradients at integration points at peak uplift, final cooling and release. The integration point labels follow the C3D8 convention. In the standard eight-node brick geometry, the corresponding signs have local node order 1, 2, 4, 3, 5, 6, 8, 7. The thermal exposure calculation in the three-pass model uses its own geometric quadrature, with points ordered by the eight corner signs and identified by the reported coordinates.

To extract these quantities again after a completed calculation, specify `export` with that case identifier and its prepared directory. The databases are opened read only. The exports replace the corresponding derived tables in the runtime directory.

