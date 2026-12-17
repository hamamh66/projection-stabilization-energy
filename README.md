# Energy stability of one-sided projection stabilization

**H. Hamam** · Version 1.0.0 · MIT · [Zenodo archive](https://doi.org/10.5281/zenodo.25315276)

These tests isolate the stabilization term in Theorem 2 and Eq. (46) of [Blanco-Casares et al.](https://doi.org/10.1016/j.jcp.2026.115629). A periodic quadratic field on two unequal intervals and a divergence-free shear on four equal squares test the same projection with two different sources of variable weights. No solver time step or external dataset is involved.

## Reproduce the results

Run these commands from the repository directory with Python 3.12 in a fresh virtual environment.

    python -m pip install -r requirements.txt
    python Hamam_JCP_Projection.py

Alternatively, open Hamam_JCP_Projection.ipynb in Jupyter and run all cells with the same dependencies. The script writes beside itself. The notebook writes in its working directory. Both regenerate contributions.csv and result.pdf.

## Expected energy rates

| Periodic problem | Original projection | Weighted projection |
|---|---:|---:|
| Unit-speed advection | +1/18 | −1/15 |
| Shear on the full square | +1/768 | −5/3456 |

Positive rates indicate energy input from stabilization alone. The tests check the assembled form D, which is the negative of the rate, with an absolute tolerance of 1e-13. Group rows by shear, GLL and weighted before summing over cells. GLL selects nodal quadrature instead of the consistent mass matrix. R is the weighted squared residual and C is the cross term, so D = R + C. The streamwise cell index varies fastest. Small variations in the final digits are expected across platforms.

The sign test does not establish the net energy change of a full flow solver. Cite the archived software version using CITATION.cff.
