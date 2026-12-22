# Force tolerances, paired plate timings and marker rankings

Place this folder under `Companion`. From this folder, use Python 3.12.16 with NumPy 2.3.5 and pandas 3.0.1. Choose a new output directory.

```text
python -B comparisons.py calculated
```

The optional argument `--source PATH` points to a different copy of `Companion`. The script requests one thread for OpenMP, OpenBLAS and MKL. It solves the strip histories and processes the recorded plate timings and released surface stresses. The supplied tables are in `results`.

## Strip histories

`Strip/inputs.json`, `Strip/strip.py` and `Outputs/compare.py` specify the 24 configurations, nine candidate strides, six hydrostatic stress outputs and the common solver. Case numbers follow `Outputs/results/bounds.csv`. Each decision concerns the maximum absolute candidate discrepancy over the sampled history. The 1,296 decisions at each tolerance share histories within each configuration. A decision passes if the upper bound is at most 17.5 MPa and fails if the lower bound exceeds 17.5 MPa. The remaining decisions are open. Stride one at 10⁻¹⁰ N supplies the tight comparison. The candidates use the same force tolerance.

Q and P denote quadratic and projected energy bounds. The factors b₀, b₁ and b₂ and the squared compliance norm s of the correction are defined in `Outputs/README.md`.

| Method suffix | Centre | Deduction from squared radius | Factor |
|---|---|---|---|
| Direct | Auxiliary | Zero | b₀ |
| Balance | Shifted | Current s | b₁ |
| KinNode | Shifted | Current s | b₂ |
| KinCumulative | Shifted | Sum of s through the current sample | b₂ |

Both energy bounds use Direct, KinNode and KinCumulative. Balance uses P. In Q_KinNode the centre and the output factor coincide with those of Q_KinCumulative. Only the energy deduction changes. The unshifted state advances in both calculations.

- `strip_by_case.csv` reports counts before fallback. An open schedule has at least one open output. The margin is the minimum over the 54 decisions of max(17.5 − upper, lower − 17.5) in MPa. The last four columns identify one minimizing stride, output and interval. Ties follow the loop order.
- `strip_totals.csv` sums counts and takes the smallest margin across cases. The update count for comparison is the first solve plus one full tight solve per configuration with any open decision. All outputs and strides reuse that solve. The comparison saving uses the tight total as denominator. The overall saving adds the same candidate update count to both totals before computing the percentage reduction. Each force tolerance is evaluated separately. The costs of searching across tolerances are excluded.
- `prediction_ratios.csv` divides each candidate's material updates and Newton solves by their respective stride-one counts at the tight tolerance. These are operation counts. The grid search compares the eleven listed force tolerances in N.

## Plate timing pairs

`Enclosure/Complement/Results/PlateDurations.csv` records six repetitions per target grid. The setup and prediction are common to the six methods within a repetition. `plate_pairs.csv` divides the elapsed time of After by each comparator within the same target and repetition, then summarizes those ratios. A strict ratio below one counts as faster. Total wall and CPU times include the common work. The evaluation ratio uses only the elapsed assessment time.

After uses a 10⁻³ N equilibrium tolerance and computes transferred bounds on the accepted states. Direct uses 10⁻⁶ N and reports a point estimate, leaving the radius field empty. Reset, Interface, Projection and Residual use a 0.175 MPa budget during the solution. The radius columns report medians of the final component radius. The two assessment grids contain 243 and 383 time nodes and share 173 nodes with the prediction.

## Released surface stresses

The D01 and D03 stress observation tables in `weld_data` give the plotted coordinates, stress centres and bar endpoints. The following surface files are relative to `Enclosure/Complement/Physical`. The increment cap is half the segment heating time.

| Plate | A | B |
|---|---|---|
| 20 mm | `Bilateral2/increment_surface.csv` | `contact/table_C3D8_surface_stress.csv` |
| 10 mm | `SOURCE_B08_C04/surface_stress.csv` | `SOURCE_B04_C02/surface_stress.csv` |

`ranking.csv` gives extrema of MSE(B) − MSE(A) in MPa² with equal weight per marker. A positive difference favours A. Each released profile is interpolated linearly at the marker coordinate plus a common offset within ±limit_mm. Centre fixes the plotted ordinates. Span varies the ordinates independently between the plotted endpoints, with the same ordinate for both predictions at each marker.

For predictions a and b and ordinate y, the squared-error difference is (b − a)(b + a − 2y). The extrema over y occur at the endpoints. Splitting the offset range at interpolation knots and at sign changes of b − a leaves a quadratic envelope on each subinterval. The calculation evaluates each endpoint and interior stationary point. The last two columns identify offsets attaining the extrema. The single-schedule rows of `Enclosure/Complement/Results/pooled_envelopes.csv` use the labels Markers and Centre or Bar for the corresponding comparisons.

`marker_errors.csv` gives equal-weight RMSE, mean absolute error and mean signed prediction error at the plotted centres with zero offset. Zero denotes a constant zero-stress prediction. The reduced sets omit the two markers with the largest signed contributions to the nominal B minus A squared-error sum. Their identifiers and combined percentage of the full signed sum are reported for each model.

