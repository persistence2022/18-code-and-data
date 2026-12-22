# Computational guide

## Setup

Start MATLAB R2024b in the directory containing `README.md`. MATLAB's JVM supplies SHA-256 hashing. Native runs use Abaqus/Standard 2025 on Windows and its Python interpreter with NumPy. Standalone Python scripts use NumPy. Regenerating the artwork coordinates also uses pandas. Extraction from published vector paths also requires pdfplumber. The Python dependencies are listed in `requirements.txt`. The supplied observation tables serve as input to the analyses.

```matlab
repo = pwd;
addpath(fullfile(repo,'Companion'),'-begin');
out = tempname;
mkdir(out);
target = @(name) fullfile(out,name);
cfg = run_supplementary('configuration');
run_supplementary('help');
```

Set an existing ASCII runtime directory in `WELD_ASCII_RUNTIME_ROOT` before configuration if the system temporary path contains non-ASCII characters. Set the installed launcher in `WELD_ABAQUS_LAUNCHER` for native work. Each calculation uses a new absolute destination outside `Companion`. The entry restores the MATLAB path, working directory and random state on exit. Use separate destinations when repeating a calculation. Inputs, code and cached solution records must stay together. Scalar control records carry parameter, source, method and environment signatures.

## Definitions

Mechanical calculations use N, mm, s and MPa. Strain and accumulated plastic strain are dimensionless. Temperatures use °C. Power and energy tables label W and J explicitly. The normalized fibre cases use the scales of Section 3 even where a numerical field name ends in `_MPa`. Tensor arrays in Mandel coordinates use square-root-of-two shear scaling. Convert the three shear entries to physical components before taking a maximum. Physical components and weighted tensor norms answer different questions.

The local and inherited fields use the volume-weighted Mandel product. Their signed inner product remains defined at zero norm. A unit direction requires a weighted tensor norm greater than the initial yield stress multiplied by the square root of double-precision machine epsilon. For the block this is approximately 5.2154 × 10⁻⁶ MPa. This scale separates roundoff in a stress difference from a resolved field direction. Missing cosines and unit-vector projections indicate that a required direction falls below or at this floor. Each row retains its field magnitudes. The terminal transport vectors in the block diagnostics give the reference stress minus the supplied stress. The plate decomposition in Section 6 uses prediction minus target.

Each controller comparison uses the input history as the grouping unit. The methods on that history, hold insertions, paired controls and refined references share inputs. An X-ray diffraction marker denotes the plotted value. The two sides of a path, the two plate faces and time samples within a channel remain associated with their specimen.

## Quick calculations

```matlab
run_supplementary('verify_modules',target('modules'));
decisions = run_supplementary('intervals',target('decisions'));
run_supplementary('power',target('work_identity'));
run_supplementary('replay',target('modal_replay'));
run_supplementary('absorption',target('source_fit'));
run_supplementary('sampling',target('surface_contrast'));
```

The first action evaluates constitutive and assembled derivatives, the affine strain patch, rollback and exact fibre histories. The two-fibre test changes the active branch and rejects recovery on the assumed branch. Seed 114 selects the tensor test directions and the work-identity samples.

`intervals` reads `Enclosure/Results` and writes `decisions.csv`. Each of 67 predictions appears at three auxiliary tolerances. For a tolerance of 17.5 MPa, P means the upper bound meets the target, F means the lower bound exceeds it, and U denotes an interval spanning the target. NA marks the 16 comparisons with inserted holds for which unequal time grids preclude pointwise comparison. At level 2, select `Force_N == 1e-4` for Table S19. `OwnDecision` uses the prediction as its own auxiliary path. `NormDecision` changes the shift while keeping the auxiliary displacements fixed.

`replay` reads the supplied modal histories and independently accumulates plastic strain using the backstress relation in Section S7. Its output `replayed_metrics.csv` gives the largest absolute resultant on accepted anchors, the terminal stress and metric differences, the final state differences and the number of accepted steps. `absorption` fits two seven-pass thermocouple histories from the saved thermal design responses. `sampling` interpolates the two source predictions at the plotted positions and integrates their piecewise linear profiles using the rule in Table S15.

## Stress intervals and their cost

The primary scripts are in `Enclosure/Complement`. The folder `Results` holds 118 assembled tables and 32 summaries. Use the saved fields to reproduce the observations and the 32 summaries in new destinations. The external Abaqus jobs are optional for these steps.

```matlab
ext = fullfile(repo,'Companion','Enclosure','Complement');
saved = fullfile(ext,'Results');
run_supplementary('weld-observations',target('Observations'));
r = run_supplementary('history-summary',target('Summaries'),saved);
assert(r.configurations==20 && r.terminal==107 && r.histories==91)
res = readtable(target(fullfile('Summaries','Resolution.csv')),'TextType','string');
disp(res(res.Level==2 & res.Group=="Blocks" & res.Scope=="Terminal",:))
run_supplementary('history-figures',target('Figures'),saved);
```

The observation action also computes `support_increments.csv` and `support_modes.csv`. The first retains positive local times at fixed weight. Each weight residual adds the signed spring force to the corresponding upward force and subtracts the active weight. The second identifies increments for which the table reaction and the normal resultant agree within 0.0002 N although at least one weight residual exceeds that tolerance in magnitude.

The last action produces the 29 quantitative figures constructed by `history_figures.m`. It writes FIG, PDF, EMF and a source list. Select individual figures by passing an additional argument such as `["Decisions","Blends","Visibility"]`. The figure index identifies the other panels and diagrams.

### Calculating the trajectories

Use absolute output paths. For a small model, run the two pilot calls first. The calculations in this subsection use a single numerical thread for timing. Run MATLAB with `-singleCompThread` to match this setting.

```matlab
run_supplementary('history-analysis',target('Pilot'),0,'all');
run_supplementary('history-timing',target('PilotTime'),0,1);
run_supplementary('history-analysis',target('History'),1:20,'all');
run_supplementary('history-timing',target('Timing'),[6 7 11 14],6);
```

The actions `solve`, `screen`, `transport`, `controls`, `optimal`, `budget`, `grids` and `mechanisms` can replace `all`. Configuration 0 has six bricks. Configurations 1 to 10 use block temperatures. Cases 11 and 12 transfer measured temperature changes. Cases 13 to 15 transfer computed parent-metal temperatures. Cases 16 to 20 refine the preceding five grids. The five input pairs reuse their thermal records. Hold insertions in case 8 contribute 16 terminal comparisons. Their time coordinates differ, so they do not enter the pointwise history count. The fresh-tangent reference also has a nonzero radius.

The individual cases can run in the same work folder in successive calls with disjoint identifiers. The grid action also constructs the paired grids required by each selected input. Reuse a destination only to resume the same entry action with the same code, data and environment. The entry checks ownership. The trajectory routines check signatures and file digests. Start in a new directory after changing any dependency.

### Seven passes with a growing domain

```matlab
run_supplementary('deposition',target('PilotPlate'),"Reference",7);
run_supplementary('plate-timing',target('PilotClock'),1,7);
run_supplementary('deposition',target('Plate'),[],384,target('Observations'));
run_supplementary('deposition-control',target('Policies'),1:12,384);
run_supplementary('deposition-control',target('Policies'),'analyse',384,target('Plate'));
run_supplementary('transport-stalls',target('Carry'),1:6);
run_supplementary('release-observations',target('Channels'),target('Plate'),'both');
run_supplementary('plate-timing',target('Durations'),1:6,384);
```

A directory with the eight plate schedules receives a `Deposition` subdirectory and material states at active samples. Event 1 is the initial state. The thermal extraction supplies 383 records and event 384 releases the restraints at the last temperature. Step counts exclude the initial state. `Reference` and `Fine` solve all 243 and 383 increments on their respective grids. `Auxiliary` uses the first grid with a looser force tolerance. `Endpoint` uses 173 increments. `Grouped` and `GroupedFine` use linear displacement interpolation at the added samples. `Thermal` and `ThermalFine` add the elastic response to the temperature departure from that interpolant. For a resumed calculation supply any subset of these labels as a string array. After all eight schedules, use `'analyse'` in place of the labels to recompute the joint comparisons.

The twelve stopping policies are two grids, three budgets and two ways of treating the compatible correction. The analysis step adds the local transport test and uses the common forecasts. For the virtual observation, `'select'` and `'transfer'` can replace `'both'` in successive calls to the same destination. A transferred row retains its element and direction. Running all plate calculations and the prescribed-grid histories can require tens of gigabytes of temporary storage. The timed runs charge a common prediction once to each assessment.

### Native comparisons and assembled tables

Use a fresh, short ASCII work parent for native jobs. Set `scratch` and `abq` to local absolute paths. The five temperature inputs and the growing-domain comparison have separate run directories. The plate comparison reads the saved MATLAB reference states.

```matlab
abq = 'C:/SIMULIA/Commands/abaqus.bat';
scratch = 'C:/weld_runtime';
run_supplementary('weld-bridge',fullfile(scratch,'Mapped'),abq,11:15,'run');
run_supplementary('deposition-native',fullfile(scratch,'Growing'),abq,target('Plate'),'run',384);
disp(out)
```

The two regression targets are 2289 matched increments on fixed meshes and 7,442,880 active point records over 243 increments during deposition. The postprocessor checks maximum stress differences below 0.001 MPa. The active point comparison also requires a maximum accumulated plastic strain difference below 0.000001. The bounds are defined on a common thermal grid. In the assembled tables, different integration grids carry separate labels.

From a terminal in the directory printed by `disp(out)`, run the following single command. Replace the script and native directory paths with local ones. `Tables` must be new. The source tables for the physical field histories default to `Released` beside the script. Pass `--field` followed by the exported directory to use reconstructed histories as described in the weld guide.

```text
python "C:/study/Companion/Enclosure/Complement/assemble_results.py" History Observations C:/weld_runtime/Mapped Tables --timing Timing --deposition Plate --growing C:/weld_runtime/Growing --plate Policies --carry Carry --slices Channels --gauges Channels --durations Durations
```

To create an independent collection of all 150 tables and their quantitative figures, return to the original MATLAB session.

```matlab
run_supplementary('history-summary',target('Derived'),target('Tables'));
copyfile(fullfile(target('Derived'),'*.csv'),target('Tables'));
d = dir(fullfile(target('Tables'),'*.csv'));
assert(numel(d)==150)
run_supplementary('history-figures',target('RebuiltFigures'),target('Tables'));
```

The processing checks force levels, admissibility, interval intersections, paired work and sampled histories. Algebraic consistency checks generally allow 0.0000001 in the recorded units. The interval decisions compare unrounded endpoints with the threshold without this slack. Timing ratios use paired totals in each repetition. Factorizations, triangular solves, material updates and applications of the observation operator have distinct costs. Elapsed times depend on machine load.

## Variation estimates and displacement controls

Use case 0 for a six-brick calculation. These actions calculate the variation estimates in Section S14 and the matched-displacement tests. The full set uses cases 1 through 10 from Table S19. The displacement controls share time coordinates and omit case 8.

```matlab
run_supplementary('enclosure',target('small'),0);
run_supplementary('direct',target('small_own'),0);
run_supplementary('controls',target('small_controls'),0);
run_supplementary('enclosure',target('bounds'),1:10);
run_supplementary('direct',target('own'),1:10);
run_supplementary('controls',target('resets'),[1:7 9 10]);
D = run_supplementary('intervals',target('computed'),target('bounds'),target('own'));
run_supplementary('draw-bounds',target('stress_plots'),target('bounds'));
run_supplementary('draw-controls',target('control_plots'),target('resets'));
```

An individual case writes `intervals.csv`, `work.csv`, `radii.csv` and terminal arrays. Cases 1–6 span three hardening splits and two restraints on 96 bricks. Case 7 uses 768 bricks. Case 8 varies holds in a single physical history. Cases 9 and 10 use oblique paths on 150 bricks. The auxiliary force tolerances are 0.01, 0.0001 and 0.000001 N. The fresh-tangent calculation uses 0.00000001 N. The three work ratios count factorizations, linear solves and material updates separately. Timing depends on the machine and process load.

For interrupted calculations, run the remaining identifiers in a fresh destination. Combine distinct `case01` through `case10` directories for `intervals` and supply the folder of the matching `direct01.csv` through `direct10.csv`. Combine cases only with the same input definitions, source files, numerical environment and settings. The plot actions accept saved results by default when the final argument is absent.

## Scalar parameter selection and transfer

```matlab
run_supplementary('scalar-study',target('modal'));
run_supplementary('scalar-selection',target('selection'));
run_supplementary('scalar-sensitivity',target('sensitivity'));
run_supplementary('frozen-control',target('evaluate'),'accuracy');
run_supplementary('frozen-control',target('refine'),'refinement');
run_supplementary('frozen-control',target('time'),'timing');
```

`scalar-study` builds the quadrature pilot and refinement, 336 development runs, selection, 168 evaluations, reference changes and paired histories from source. `scalar-selection` repeats development and selection alone. `scalar-sensitivity` computes the paired and spatial comparisons from the supplied settings and evaluation data. The files are under `Work/11_Extension_Control/results` in the corresponding destination. The supplied numerical inputs are under `Computation/11_Extension_Control/results`.

`frozen-control` uses the specified evaluation design. The modes `prepare` and `verify_dependencies` copy and check the required source files and settings. The accuracy mode can reuse matching cached records. The timing mode computes three repeats of 14 methods on V01, V06 and V12 using cyclic ordering. Use `scalar-study` to regenerate numerical states from the governing equations without the supplied caches.

## Three-dimensional histories and native calculations

```matlab
blockDir = run_supplementary('blocks',target('blocks'));
run_supplementary('transport',target('transport'),blockDir);
run_supplementary('holds',target('holds'),blockDir);
run_supplementary('branches',target('branches'));
```

The block action copies the model code and reference exports into `Computation` in the chosen directory. The `Calculation` subtree receives the prescribed-temperature block solutions, local and inherited defects, interventions, spatial transfer, time refinement, equivalent histories, tangent reuse and event alignment. The 768-brick histories dominate storage and elapsed time.

`transport` reads the controller, saved state and intervention histories. It evaluates the equilibrium equation over the selected interval from 8 to 16 s using nine initial guesses (seed 90417 for the three random directions), propagates the five signed sources and computes the terminal interaction. `holds` reads the stationary-insertion and alignment histories. It compares the numerical paths, saved states and variable segments. Both actions check the supplied block source against the current model files. The reference tables for the hold comparisons are in `Computation/10_Extension_Theory/stationary_paths` and `Computation/10_Extension_Theory/segment_alignment`. `branches` calculates the fibre corrections and the quadrature-path comparison. It can run separately.

For native calculations use a local launcher and an existing ASCII work parent. Replace the example paths with the installation paths on the receiving machine.

```matlab
abq = 'C:/SIMULIA/Commands/abaqus.bat';
scratch = 'C:/weld_runtime';
setenv('WELD_ABAQUS_LAUNCHER',abq);
setenv('WELD_ASCII_RUNTIME_ROOT',scratch);
cfg = run_supplementary('configuration');
run_supplementary('native-smoke',target('native'),'checkpoint');
run_supplementary('native-smoke',target('native'),'run');
run_supplementary('native-blocks',target('native_blocks'));
run_supplementary('native-hardening',target('hardening'));
for i = 1:numel(cfg.weld_case_ids)
    run_supplementary('weld',cfg.weld_case_ids{i},'',abq,'verify');
end
run_supplementary('weld','plate20_C3D8',fullfile(scratch,'full_brick'),abq,'run');
```

The checkpoint calculates the MATLAB histories of the uniaxial and 24-brick tests. The run action resumes that same case and extracts the native results. The native block action recomputes the 96-brick comparison on both temperature grids. The hardening action makes the two single-element comparisons at the purely isotropic and purely kinematic limits. The stress, displacement, plastic strain and deviatoric backstress tolerances are 0.01 MPa, 0.000001 mm, 0.0000001 and 0.01 MPa, respectively. The [weld guide](Portable_Weld_Replay/README.md) lists the 36 case identifiers and describes the paired mechanical solves. The verify mode checks input integrity. The run mode generates the databases.

## Accumulated strain at common material points

```matlab
h = run_supplementary('support-history',target('support_profiles'));
before = h.contrast=="support" & h.state=="cooled";
metal = before & h.region=="weld";
plate = before & h.region=="whole";
fraction = h.volume_mm3(metal)/h.volume_mm3(plate);
squaredShare = fraction*(h.volume_RMS(metal)/h.volume_RMS(plate))^2;
fprintf('Volume %.4f%%   Squared difference %.4f%%\n',100*fraction,100*squaredShare);
```

This action reads the three `*_strain.csv` tables under `Computation/15_Extension_Table_Contact/Results/Strain`. The last saved frames of COOL_FINAL and RELEASE supply the accumulated equivalent plastic strain (PEEQ) and temperature in °C. Each comparison matches the same 32,000 pairs of element and integration point identifiers. The RMS column assigns equal weight to each point. The volume_RMS column uses positive Jacobian determinants at the eight integration points of each undeformed brick. The weights sum to the volume of the corresponding region in mm³. The full plate measures 340 by 40 by 20 mm. The deposited metal comprises elements assigned to the seven passes. Its squared share is the integral of the squared pointwise difference over these elements divided by the integral over the plate. The support contrast subtracts the bilateral solution with gravity from the contact solution with gravity. The gravity contrast subtracts the bilateral solution without gravity from the bilateral solution with gravity. The increment is the difference between the two states on each trajectory, evaluated before forming the contrast. The storage scale is twice the single precision unit roundoff times the sum of the two peak strain magnitudes. For increments it adds the two endpoint scales.

To evaluate newly computed fields, pass three complete native directories as additional absolute paths, in this order.

```matlab
ids = {'plate20_C3D8','plate20_bilateral_gravity','plate20_contact'};
dirs = cellfun(@(s) fullfile(scratch,s),ids,'UniformOutput',false);
for j = 1:3
    run_supplementary('weld',ids{j},dirs{j},abq,'run');
end
run_supplementary('support-history',target('native_profiles'),dirs{:});
```

## Saved fields and figures

```matlab
run_supplementary('fields',target('weld_fields'));
run_supplementary('plots',target('model_plots'));
```

The field actions use copies of the exported responses. The first evaluates element order, surface discrepancies, thermal calibration, source extent, expansion and support. The second generates numerical diagnostic plots for the block, exact solutions and scalar histories. Files are written under `Companion/Computation` within each destination.

[Figure_Data.csv](Figure_Data.csv) locates the quantitative panel data. The case and array identifiers in the calculation directories are local to each model. Use the figure column of the index for article numbering. The editable publication artwork is supplied separately in `Figures`. To export a native MATLAB drawing on Windows, pass the full path of its FIG file and a new destination to `export_native_figure`. The function produces a vector PDF and EMF. The diagrams use editable PowerPoint elements. To recover the section, stress histories and surface markers in the graphical abstract and method diagram, run the following command from the directory containing this guide. The final argument names a new output folder.

```text
python Enclosure/Complement/artwork_data.py ../Illustrations
```

The stress history uses the projection estimate for the secant forecast on the 243-increment target. The diagram uses the first heated segment of pass four. The visible faces are projected from the active bricks within 20 mm of the centreline over the first 20 mm of travel. The 20 mm plate geometry is given in `Computation/Plot_Data/method_workflow/weld_pass_polygons.json`.

## Observations and inputs

`Computation/thick_plate_study/data` contains extracted surface measurements and material inputs. The seven-pass fit uses the five thermal records in `Computation/12_Extension_Weld/Absorption`. The three-pass fields and sampling data are under `Computation/13_Extension_Second_Geometry/Source_Scale_Study`. Geometry and side conventions follow Sections S8–S10. Marker locations preserve graph coordinates before display rounding. Thermal observations are paired on their shared time range. Surface errors use equal marker weights except where Table S15 explicitly changes the sampling measure.

## Scientific diagram data

Run the following commands from the directory that contains this guide. The new output directories may be replaced with absolute paths. The two exact-solution scripts share one directory. The first creates the rational and numeric histories and the second tabulates them. The separate source directories for the error transport, specimen and heat source diagrams contain the resulting values, section coordinates and response pairs.

```text
python Computation/10_Extension_Theory/verify_rational_counterexamples.py ../exact
python Computation/10_Extension_Theory/export_exact_evidence.py ../exact
python Computation/17_Extension_Mechanism_Diagrams/Error_Transport/Code/prepare_scientific_sources.py ../transport_data
python Computation/16_Extension_Specimen_Diagram/Code/prepare_geometry.py ../sections
python Computation/17_Extension_Mechanism_Diagrams/Observability/Code/prepare_diagram_data.py ../weld_curves
python Computation/09_Extension_3D/Code/audit_stress_csv.py
```

Fibre stresses in the exact-solution table use the sign of the fine solution minus the compressed solution. The last command constructs symmetric tensors from the six physical components and evaluates the largest principal stress and the component errors for each mesh and method.

## Recovering the published observations

The five observation and material tables are included. To regenerate them, use the vector PDF of [Wang and Qian](https://doi.org/10.1016/j.ijfatigue.2022.106992) with the original page layout. Figure 5(a) is on physical page 6. Pages 7 and 8 give the 10 mm observations and page 12 gives the 20 mm observations. The file digest and page geometry are in `Computation/thick_plate_study/data/exp_wang_surface_stress.provenance.json`. The parser uses graphics paths and marker coordinates. Reflowing the pages or printing to a raster PDF changes these inputs.

Run these commands from the directory containing this guide. Replace `article.pdf` with the local source path. Use a fresh destination for each command.

```text
python Computation/thick_plate_study/data/extract_wang_material.py --pdf article.pdf --output-dir ../material
python Computation/thick_plate_study/data/extract_wang_temperature.py --pdf article.pdf --output-dir ../thermal20
python Computation/thick_plate_study/data/extract_wang_surface_stress.py --pdf article.pdf --output-dir ../stress20
python Computation/13_Extension_Second_Geometry/Code/extract_second_geometry.py --pdf article.pdf --output-dir ../plate10
```

The outputs contain 12 material rows, 6304 and 2469 temperature coordinates, and 88 and 62 surface stress markers for the 20 mm and 10 mm plates, respectively. Each temperature path is one correlated record. The coordinates have the precision of the vector drawing. Stress bar endpoints are retained separately because the source gives no statistical definition for the bars.
