# Incremental compatibility in two elastic updates

From Companion, choose a destination that does not yet exist and run

    python -B Compatibility/increments.py elastic_steps

The calculation uses Python 3.12.16 and NumPy 2.3.5. The output in `results/increments.csv` uses the parameters below.

## Free modes and states

Two points of volume 1 mm³ each have independent axial displacement modes of unit gauge length (1 mm) and zero lateral strain. All stresses and strains start at zero. There is no applied force or temperature change. With Young’s modulus 200000 MPa, Poisson’s ratio 0.3 and initial yield stress 350 MPa, both updates are elastic. The target and the tested prediction are zero throughout.

At the first update the auxiliary axial strain is 0.0001 at point 1 and zero at point 2. At the second it returns to zero at both points. In the free case both modes remain available. In the restrained case the first displacement is set to zero at the second update, leaving only the second mode free. This imposes the same boundary value on both histories. The strain increment at point 1 then lies outside the current free strain space.

## Columns

- `free_modes` counts free axial modes. `strain_remainder` is the Euclidean norm of the strain increment difference after subtracting its elastic projection onto the current free strain space.
- `max_q_MPa` is the maximum von Mises stress over the two points and the auxiliary and comparison fields.
- `shift11_MPa` is the axial stress correction at point 1 from Eq. (26). The centre shift equals this stress correction. `centre11_MPa` is the corrected axial stress there.
- `work_N_mm` is the left side of Eq. (16) in N mm. The plastic work gap and the formal square sum in Eq. (18) vanish throughout.
- `formal_distance_MPa` is the distance from the predicted axial stress to the centre at point 1. The square sum has zero radius here. `actual_error_MPa` is the distance from the prediction to the target at that point. At the second restrained update, applying the formula outside its hypotheses would give an interval with both endpoints at 26.9231 MPa, excluding the actual error of zero.

