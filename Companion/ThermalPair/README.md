# One interpolated displacement in a seven-pass plate

The two grids contain 243 and 383 updates after initial removal. Each comparison uses a separate equilibrated reference, an intervention at event 166 and a control that prescribes the reference displacement at that same event. The archived frames and summaries use units of mm, N, MPa, s and °C. Positive normal stress denotes tension.

## Numerical input

The case plate20_bilateral_gravity in Portable_Weld_Replay supplies the S550 material, mesh, restraints and sets. The files heating_events.csv and nodal_temperatures.bin in Enclosure/Complement/Growth supply the event numbers, physical times and nodal temperatures. The starting temperature is 36 °C. Grid 243 keeps within-step samples 2 and 4 during heating. Grid 383 retains every sample. Event 384 releases the plate at the last temperature. One unit of solver time represents one update in this rate-independent calculation. Gravity acts until release. The tabulated temperature-dependent elastic, plastic, hardening and secant expansion parameters are used without rescaling. The mechanical model uses small strains, C3D8 elements, 70 strain-free additions, bilateral bottom restraints and two top restraints per clamped node.

The reference satisfies equilibrium at every event. At event 166 the midpoint branch prescribes the half-sum of the reference nodal displacements at events 164 and 168 or at 165 and 167. The control prescribes the reference field at 166. All three components at all 4,903 active nodes are prescribed in the two interventions. The next increment restores the original restraints and solves for its own endpoint. Each history retains the resulting plastic states. A single uncoupled unit spring at an additional unloaded node leaves one independent equation when all plate degrees of freedom are prescribed. It has no shared nodes, loads or output entries with the plate. Node 5050 and element 4001 are outside the plate arrays.

## Recompute the comparisons from archived fields

Run these commands in this folder with Python 3.12 and NumPy 2.3.5. Each destination is a new directory. For the denser grid replace 243 with 383 in both path names.

    python -B summarize.py .. grid243 calculated243
    python -B dilatation.py .. grid243 calculated243
    python -B blend.py .. grid243 calculated243

Each frames directory contains the numeric grid, displacement U, nodal temperature NT11, nodal reaction RF, stress S, equivalent plastic strain PEEQ and material temperature TEMP at the selected states. For a node label n use row n−1. For element e and local integration point p use row 8(e−1)+p−1. Inactive points have NaN values. The six stress columns are 11, 22, 33, 12, 13 and 23 in physical components. Reference, midpoint and control use identical ordering.

The history table covers every retained event. Each peak is a maximum absolute physical component difference over active integration points. The signed column is the midpoint path minus the equilibrated path at the peak. Zero differences have no assigned peak location. The control columns compare the prescribed reference displacement path with the equilibrated path. The contrasts table supplies the signed changes in Table 4. The hotspots table follows selected elements and their integration points. Equivalent plastic strain is dimensionless. The final thermal time is also used for release.

The dilatation table evaluates the volume-averaged divergence of the displacement perturbation and its product with the local bulk modulus at event 166. The corresponding difference of element means uses the eight Jacobian determinants as weights. The lines table stores each affine mean stress difference at right-end weights zero and one. The witness table lists the active signed lines at the minimizing common weight. Each line equals its intercept plus its slope times the weight. Opposite signed slopes at the maximum establish the minimum. The separate local minimum is computed element by element before taking the maximum. These quantities use the computed reference fields.

## Repeat the mechanical solves

Use Abaqus/Standard 2025 with its Python environment for the output databases. Use ordinary Python for input assembly and numerical summaries. Start in a new working directory on a local disk. In the commands below, C is the absolute path to Companion and P is the absolute path to this folder. Substitute the actual quoted paths for C and P. Keep the databases in the working directory. The supplied calculations used six CPU threads and full output precision. Allocate at least 12 GB of temporary space per grid.

    python -B P/replay.py C . reference
    abaqus job=reference cpus=6 output_precision=full interactive
    abaqus python P/extract.py reference
    python -B P/replay.py C . midpoint
    python -B P/replay.py C . control
    abaqus job=midpoint cpus=6 output_precision=full interactive
    abaqus job=control cpus=6 output_precision=full interactive
    abaqus python P/fields.py reference
    abaqus python P/fields.py midpoint
    abaqus python P/fields.py control
    abaqus python P/history.py
    python -B P/summarize.py C . calculated
    python -B P/dilatation.py C . calculated
    python -B P/blend.py C . calculated

For grid 383 use another empty working directory and append the argument dense to every invocation of replay.py, extract.py and fields.py. The other commands remain the same. Field extraction uses the last frame at each requested event. The comparison requires one converged increment per retained event. The grid tables contain these increment counts. The three mechanical histories, their input decks and the displacement anchors can be reconstructed locally. The archive retains the selected numeric fields and full time histories of the comparisons.
