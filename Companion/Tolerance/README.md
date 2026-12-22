# Comparison tolerance and shared fallback

Keep this directory alongside Batch, Strip and Outputs in Companion. The calculation uses Python 3.12.16, NumPy 2.3.5 and pandas 3.0.1. From this directory, choose a destination that does not yet exist.

```
python tolerance.py calculated
```

This command solves the two thermal paths, aggregates the 24 strip configurations and computes paired statistics from `results/paired_times.csv`. It writes three tables to `calculated`. To repeat the timing experiment and produce all four tables in a separate directory, run

```
python tolerance.py retimed --timing
```

The script sets the OpenMP, MKL and OpenBLAS thread counts to one. Elapsed times depend on the machine and system load.

## Eight predictions per thermal path

`Batch/design.json` defines paths A and B and strides 2, 3, 4, 5, 6, 8, 12 and 16. The solver and output operators are in `Strip/strip.py` and `Batch/benchmark.py`. Each prediction gives six hydrostatic stress histories covering the full section, two half sections, their difference and the top and bottom sampling points. A maximum absolute error interval passes if its upper bound is at most 17.5 MPa and fails if its lower bound exceeds 17.5 MPa. Other intervals remain open.

`sensitivity.csv` reports decisions before fallback at nine force tolerances in N. Q and P use the quadratic and projection estimates. SQ and SP additionally shift the centre and use the kinematic factor. Each row gives the comparison solve and material update counts, the numbers of open outputs and affected schedules, pass and fail counts, the largest passing upper bound and the smallest failing lower bound in MPa.

## Paired elapsed times

`paired_times.csv` records wall times in seconds measured with perf_counter. T uses a single shared quadratic comparison at 1e-10 N. The numerical suffix k in Q3, Q2, SQ2, SP2 and SP1 denotes 10^(-k) N. One warm-up per input precedes 12 repetitions. Input order alternates. The six methods rotate by one position each repetition so each occupies every position twice.

Within an input and repetition, all methods share the measured assembly and prediction time (`candidate`). Each fresh comparison (`compare`) includes one new tight history if any outputs remain open. Only open decisions are replaced. The sum gives `total`. The field `open` counts outputs before fallback. The fields `solves` and `updates` include fallback and exclude prediction work. The field `pred_updates` counts prediction material updates.

`timing_summary.csv` divides each total by T for the same input and repetition. Quartiles use linear interpolation. The field `faster` counts ratios below one and `pooled` divides the sum of method times by the sum of T times. Repetitions measure timing variability on the same two paths.

## Material updates across 24 configurations

`configuration_costs.csv` combines `Outputs/results/bounds.csv` and `Strip/results/work.csv`. For each tolerance in N and method, 24 configurations with nine predictions and six outputs give 1,296 history decisions. Each configuration with any open decision incurs one tight comparison. The fields `open` and `cases` count open outputs and affected configurations. Initial and fallback comparison updates sum to `total`. The comparison ratio is `total / tight`. The overall ratio is `(total + pred) / (tight + pred)`, where `pred` is the common prediction cost. Both ratios use material update counts.
