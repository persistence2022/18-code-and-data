# Thermo-elastoplastic strip

The strip has a 10 mm length and a 1 mm by 1 mm section. Midpoint integration on equal thickness layers has weight L A / n. The axial force and the generalized force conjugate to the curvature coordinate are in N. The latter is the axial moment times 2/h. The straight variant sets the curvature to zero and imposes no moment equation.

## Calculation

Use Python 3.12 with NumPy 2.3.5. From this directory, run

```text
python strip.py trajectories
python summarize.py trajectories
```

The first command requires a new destination. The second reads its two output tables. To examine the supplied tables, use `python summarize.py results`. No other files or finite element software are needed.

## Input

The common temperature grid starts at zero and ends at 120 s with a 0.25 s increment. The entries in each pulse array of `inputs.json` are the start (s), duration (s), temperature amplitude (K), initial and terminal centre coordinates (dimensionless), width (dimensionless) and engineering shear amplitude. A normalized time s runs from zero to one over that pulse. Its temperature rise above ambient is A sin²(πs) exp(−[(ξ−ξ₀−s(ξ₁−ξ₀))/w]²). The prescribed shear is Γ sin²(πs) sin(2πs). The source and shear are zero between pulses.

The hardening arrays specify C and H in MPa. Normal strains in directions 2 and 3 and shear strains in planes 13 and 23 are zero. The free axial strain is uniform in the straight strip and affine in ξ = 2x₃/h in the bending strip. The matrix B maps free displacement coordinates to axial strain. The four nonzero Mandel entries have order 11, 22, 33, 12. The return map uses backstress (2C/3) times plastic strain. The displacement derivative through successive updates retains the dependence of the incoming plastic strain and accumulated plastic strain on the trial endpoint. The history error uses physical shear.

## Results

The case number identifies one combination of heating, restraint, hardening and layer count. Each candidate updates the material at every temperature and solves for equilibrium only at multiples of its stride. The auxiliary and reference histories solve at all nodes. The two estimates use the same auxiliary stress and equilibrating correction, with zero centre shift.

- `intervals.csv` reports each candidate, time window and auxiliary force tolerance. The column measured_MPa is the maximum error against a numerical reference. It contains no experimental observations. Tight lower and upper bounds include the projected radius of that reference. The other bound pairs use quadratic or projected accumulation and all stress values are in MPa. An upper bound at or below 17.5 MPa gives a pass. A lower bound above it gives a failure. Other intervals remain open. The band from 14 to 21 MPa identifies cases near the decision.
- `work.csv` gives Newton linear solves, material point evaluations including trials, elapsed times and terminal maximum component radii. The primary trajectory time includes state and derivative updates at all retained thermal samples. Correction time covers the common force reconstruction and quadratic radius. The extra projection time covers the incremental projected plastic work calculation. The final component conversion, interval comparison, file access and thermal field preparation fall outside these timers. Blank fields mark calculations that do not use a bound. Each trajectory was timed once on a shared machine with single-threaded linear algebra. Timings are descriptive and vary across machines.
