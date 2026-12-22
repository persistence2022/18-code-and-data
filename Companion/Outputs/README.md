# Hydrostatic stress outputs in the constrained strips

## Calculation

Keep this directory next to `Strip` under `Companion`. Use Python 3.12 and NumPy 2.3.5. From this directory run

```text
python compare.py calculated
python summary.py calculated
```

The first command requires a new destination. It imports the strip solver, material law and input data from `../Strip` and computes all trajectories. The second command generates the two summary tables from the two detailed tables. The supplied tables are in `results`. All stresses and stress radii are in MPa. The force tolerances are in N.

## Design

The 24 configurations combine two loading paths, two restraints, two pairs of positive hardening moduli and three layer counts. Each has nine candidate strides, three auxiliary force tolerances and one tighter reference. The candidate endpoints and the reference use a tolerance of 10⁻¹⁰ N. Every output uses the same histories and return updates within a configuration. No nonlinear solve depends on the choice of output.

The signed hydrostatic stress is one third of the stress trace, positive in tension. The six outputs are the mean over the section (`whole`), the means over the two halves (`upper`, `lower`), their signed difference (`difference`, upper minus lower), and the outermost layer values (`top_point`, `bottom_point`). The upper half has positive thickness coordinate. The points are layer midpoints and change position when the quadrature changes.

Candidate and target outputs are subtracted at each sampled time. The quantity tested is the absolute difference at the last sample or the maximum absolute difference over all samples. The upper endpoint must be at most 17.5 MPa to pass. A lower endpoint above that value gives a failure. All other intervals remain open. The six outputs of each candidate are dependent.

## Output factors

Let V be the volume, n the number of layers and w = V/n. Write (f,g) = Σᵢ w fᵢgᵢ. A layer weight a acts on the hydrostatic field through this product. The whole-section weight is 1/V. Each half has weight 2/V on its own layers. A single point has weight 1/w on that layer.

The orthogonal projector Π maps scalar layer fields onto the free axial strain space. The straight strip has one free coordinate u₀ and a constant strain mode. The bending strip has two free coordinates u₀ and u₁, giving constant and linear modes. Let M = κ + 4G/3 and D = 1/κ + 3/(4G). The direct, equilibrium and kinematic squared factors are

```text
b₀² = κ ‖a‖²
b₁² = κ ‖a‖² − (κ²/M) ‖Πa‖²
b₂² = ‖Πa‖² / D
```

The equilibrium factor removes the compatible projection of the compliance representative κma, where m is the tensor identity in Mandel coordinates. The hydrostatic error lies in the axial strain space because both paths have the same transverse strains and temperatures and plastic strain has zero trace. Hence replacing a by Πa leaves that output error unchanged and gives b₂. At an outer layer b₀² grows as κn/V. For the straight strip b₂² = 1/(VD). For the bending strip b₂² = [1 + 3(n−1)/(n+1)]/(VD). These identities use a fixed displacement space.

For the straight strip the error of the upper mean minus the lower mean is identically zero. The calculation uses this identity for the centre discrepancy after evaluating both means. A direct factor can still give a positive uncertainty radius.

## Energy accumulation

The common unshifted quadratic and projected energy radii L come from the strip calculation, before multiplying by the point component factor. Let σ₁₁ᵃ be the auxiliary axial stress field at the current sample. The generalized external forces vanish. Subtracting the compatible stress Cₑ e₁₁ Πσ₁₁ᵃ/M from the auxiliary stress gives the shifted comparison centre. Its correction has squared compliance norm s = M‖Πσ₁₁ᵃ/M‖². The centre of the hydrostatic output therefore changes by −(κ/M)(a,Πσ₁₁ᵃ). The compatible increment at each step permits cumulative subtraction on this fixed domain. The auxiliary state itself always advances without a shift.

| Method | Energy radius before reduction | Squared energy deducted | Output factor | Centre |
|---|---|---|---|---|
| quadratic | Quadratic | 0 | b₀ | Auxiliary |
| projection | Projected | 0 | b₀ | Auxiliary |
| balance | Projected | Current s | b₁ | Shifted |
| kinematics | Projected | Current s | b₂ | Shifted |
| shift_quadratic | Quadratic | Cumulative s | b₂ | Shifted |
| shift_projection | Projected | Cumulative s | b₂ | Shifted |
| hardening | Projected | Cumulative s | b₂ / √(1 + 4CD/9) | Shifted |

At each sample the output radius is the indicated factor times the square root of the remaining squared energy. For the last row the linear backstress law b = (2C/3)e provides the extra restriction. After shifting, let z denote the hydrostatic error. Force balance gives the projected axial deviatoric stress error −z. The projected axial plastic strain error is 2Dz/3. The backstress contribution to the energy is at least (4C/9)D²‖z‖², in addition to the stress contribution D‖z‖². This estimate is specific to the strain constraints and linear hardening model. The equilibrium and kinematic estimates compare output restrictions on a common energy inequality.

## Tables

- `bounds.csv` gives the lower and upper error endpoints for every prediction, tolerance, method, output and time window. The reference columns include the uncertainty of the tight solution using the direct projected radius. A history bound takes separate maxima of the lower and upper endpoints over time.
- `radii.csv` gives the conversion factor, terminal output radius and largest output radius over time. The conversion factor has units MPa/√(N mm). These radii are shared by all nine predictions on the same input.
- `decisions.csv` counts passes, failures and open intervals by output, window, method and force tolerance. Each row covers 216 candidates.
- `medians.csv` gives median terminal radii over the four auxiliary paths at each restraint, layer count and force tolerance.

The inequalities concern exact arithmetic on the prescribed discrete problem. The calculations use double precision. Numerical comparison with the tighter solution is separate from any claim of physical accuracy.

