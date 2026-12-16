# Supplementary material

**Sharp Face Theorems for Robust Stability of Quaternionic Polynomials and Polynomial Matrices**  
Michael Sebek

## Reproduce the results

Extract the ZIP into one directory. Use Python 3.10 or later with its standard
library and assertions enabled. Run the following commands there. No network
access, external solver, MATLAB installation or third-party package is needed
for these checks. Use `python3` in place of `python` if appropriate.

| Command | Scope |
| --- | --- |
| `python reproduce.py` | Verify both witnesses, the affine minor, the gain calculation and the summary against all 13 files. This is a quick consistency test. |
| `python reproduce.py --verify` | Also verify the complete rational certificates. This step may take several minutes. |
| `python reproduce.py --rerun` | Repeat all searches, including unsuccessful trials, in temporary directories. Compare subdivision trees, weights, separators, failed terminal intervals and operation counts against the archive. |
| `python verify.py certificates/s79-100_d8_triangles.json` | Check only the twenty triangular faces at the higher rate. |
| `python witnesses.py` | Verify the two explicit witnesses in Section 5.2. |
| `python gain.py` | Check the exact gain threshold from Section 5.1 and compare all coefficients with the CSV. |

The full verification and rerun options can be combined. Run in an extracted
folder and omit Python's -O and -OO switches. To reproduce a single search
in a working copy, use e.g. `python generate.py faces 3/4` or
`python generate.py triangles 79/100 --depth 8`. These commands write the
corresponding JSON file in that copy. The files include machine-dependent
timings. Use a fresh copy for an independent comparison. The normal
`reproduce.py` checks leave the archived data intact.

## Section 5.1

The rows of (29) define the four homogeneous linear forms d, b, g2 and g3
with the gain added in column one. In gain_coefficients.csv the first five
columns give monomial exponents in the barycentric weights. The last five
columns give coefficients in increasing powers of u = k_D − 137/100 for G,
the homogeneous quartic equal to Δ3/8 when the weights sum to one.
These are ordinary monomial coefficients, without multinomial scaling.
The exceptional row (0,0,0,4,0) equals H(k_D + 1/5)/8. All 345 coefficients
on the remaining 69 rows are strictly positive. gain.py checks the identity
of the two quartics at five distinct arguments and brackets the unique
positive-root threshold for k_D between 1.3738654350605 and 1.3738654350606.
The fixed-gain MATLAB example is documented separately in the paper.

## Section 5.2

comparison.csv lists the 13 computations. The four rows for rates 0 and
3/4 reproduce Table 1. The other matched pairs use the same search settings.
The relative saving is 100 times (1 − faces/full) for processed controls.
An attempted interval costs one conversion per control, including unsuccessful
tests. Accepted intervals determine the count of certificate expansions.
The row for 79/100 is a separate two-skeleton test with frequency depth 8.
It covers all 20 triangles and makes no stability claim for their convex hull.

Each JSON filename gives the shift (a hyphen separates numerator and
denominator), frequency depth and route. The vertices are shifted cubics
in ascending powers, with quaternion components in the order (1,i,j,k).
The JSON indices for vertices and edges start at zero. The manuscript
and witness descriptions number generators from one. The roots field
lists initial simplex domains and their midpoint subdivisions. A leaf
refers to barycentric vertex weights and a contiguous cover of [0,30].
Each accepted interval supplies a normal h and a strictly positive
minimum epsilon. Intervals starting at zero use the scaled imaginary
coordinate. The separate affine endpoint check covers zero itself.

verify.py checks the shifted coefficients, the reference vertices by the
Hurwitz criterion, the Cauchy bound, the affine endpoint separator and
the subdivision cover. It recovers the polarizations using quaternion
multiplication, converts each projected Bernstein expansion back to the
power basis and checks all coefficient inequalities. To audit the cost
of rejected trials as well, use the rerun option. rational_separator.py
selects a rational separating direction from the convex polygon.

witnesses.json gives the signed affine minor, the positive-frequency
combination in (37) and the interior witness on the face with vertices
2, 3, 4 and 6. The latter uses the shifted norm at 79/100 and an exact
negative fifth Hurwitz determinant. No grid search is used in the proof.
