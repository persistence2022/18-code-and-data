# Shared equilibrium histories for batches of strip predictions

## Calculation

Use Python 3.12, NumPy 2.3.5 and pandas 3.0.1. Keep this directory beside `Strip` inside `Companion`. From `Batch`, run

```text
python benchmark.py calculated
python summary.py calculated
```

The first command creates a new output directory. The second summarizes its measurements. The archived results are under `results`. To recompute only the numerical intervals, run `python benchmark.py bounds_only --cycles 0` with a new destination. For a shorter timing experiment, use `--cycles 1` for eight batches per input and batch size. The full design uses five cycles. The timing summaries require at least one cycle.

## Inputs and outputs

`design.json` contains two additional three-pulse inputs, A and B. For each pulse the seven entries give the start time and duration in seconds, peak temperature rise in K, initial and final dimensionless positions, dimensionless width and engineering shear amplitude. The functions for the temperature and shear fields, the material update and the displacement iteration are in `../Strip/strip.py`. The two inputs are distinct from the two in `../Strip/inputs.json`. All four have the same form of thermal loading.

Both inputs use the 10 mm strip with unit square section, 24 layers, free bending, kinematic hardening modulus 600 MPa and isotropic hardening modulus 100 MPa. Each record contains 480 increments of 0.25 s. Eight predictions per input use strides 2, 3, 4, 5, 6, 8, 12 and 16. All candidate endpoint solves use a force tolerance of 10⁻¹⁰ N. For each stride, test the maximum over time of the absolute error in each of six signed hydrostatic stress outputs as defined in `../Outputs/README.md`. Each path therefore supplies 48 distinct comparisons. Outputs share trajectories.

## Methods

Each batch uses a single input and one to eight candidate schedules. Each method builds a fresh comparison history shared by all candidates in the batch. The direct baseline also shares its history. Every method tests bounds at 17.5 MPa, with an upper endpoint at or below the threshold for a pass, a lower endpoint above it for a failure and all other cases open.

| Method | Force tolerance (N) | Plastic cost | Hydrostatic factor | Centre and radius |
|---|---:|---|---|---|
| tight | 10⁻¹⁰ | Quadratic | Direct | Auxiliary stress and full radius |
| quadratic | 0.1 | Quadratic | Direct | Auxiliary stress and full radius |
| projection | 0.1 | Projected | Direct | Auxiliary stress and full radius |
| shift_quadratic | 0.1 | Quadratic | Kinematic | Balanced centre and cumulative reduction |
| shift_projection | 0.1 | Projected | Kinematic | Balanced centre and cumulative reduction |

For an axial stiffness correction with strain magnitude a and deviatoric coefficient d as in Section 5.8, the elastic cost density is (κ + d²/(3G))a². The quadratic cost adds d²a²/(C + H). Projection replaces this last term with the density in Eq. (22). The two shifted methods apply Eqs. (29) and (30) to the same six outputs, with the squared cost of the compatible stress shift deducted at each increment. The forward material state remains unchanged by the shift.

When any output remains open, the loose method computes one additional tight trajectory from the initial state for the entire batch. The candidate fields are retained. The tight bounds are evaluated for each affected candidate and replace only open decisions. This fallback is included in the measured time and work. The baseline uses a tight solution with its own error bound. All methods deliver a decision for every output.

## Batches and timing

The machine used an Intel Core i9-14900KF, Windows 11, Python 3.12.16, NumPy 2.3.5 and pandas 3.0.1. The solver requests one numerical thread. Elapsed time uses `perf_counter`. The initial calculation of intervals for all eight strides precedes the timed measurements. During timing, no comparison solution from that calculation or from a previous batch is reused.

For each path and batch size, take the first k entries of each cyclic rotation of the stride list. Repeat each of these eight starts under all five cyclic orderings of the methods. Thus there are 40 paired timings per path and size, with each method occupying every position equally often. Repetitions and overlapping sets of strides do not add independent loading paths. The two paths are interleaved. For k = 8 the rotations change only the order of the predictions.

Each timed batch first assembles the geometry, temperature field and output operators, computes the k predictions and extracts their outputs. All five methods are charged this same measured time. Each then separately solves its comparison trajectory, evaluates its chosen intervals and completes any fallback. File operations, checks across methods and the final statistical summary are outside the timers. Each total time ratio uses the tight solution in the same batch. Quartiles use linear interpolation. Elapsed times depend on the machine and concurrent load.

## Work accounting

Let T and L denote the material-point updates in one tight and one loose comparison solve. The average comparison count of a loose method with fallback fraction p is L + pT. The mean candidate count is identical for this method and the direct baseline. The loose method therefore uses fewer updates if p < 1 − L/T. The count includes trial returns. It does not price the relative cost of a material update, a linear solve or processing an output.

For h of the eight strides with at least one open output, a uniformly chosen subset of size k would require fallback with probability 1 − binom(8 − h,k)/binom(8,k). The numerator is zero if k > 8 − h. This calculation considers every subset. Timings use the cyclic subsets above.

## Files

* `intervals.csv` contains the initial lower and upper endpoints in MPa, the initial classification and the final classification after any fallback for every path, method, stride and output.
* `times.csv` contains one row per method and batch. The key is path, size, stride rotation, method rotation and method. Rotations start at zero. Position starts at one. The columns open and fallback give the number of initially unresolved outputs and the indicator of a second solve. Passes and failures are final counts. Solves are Newton corrections. Returns are material-point updates. Times are seconds.
* `summary.csv` reports counts for all eight predictions on each input, the fraction of timed batches with fallback, the exact uniform-subset calculation, paired time ratios and work. The median total time ratio is the median of the paired ratios. Ratios for returns and solves are ratios of totals across all repetitions including candidate costs. Faster batches count strict elapsed-time reductions relative to the tight baseline.
