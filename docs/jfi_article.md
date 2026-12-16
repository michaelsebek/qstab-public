# Reproduce the JFI polytope article

This chapter accompanies **qstab 0.20.1** and Michael Šebek's *Sharp Face Theorems for Robust Stability of Quaternionic Polynomials and Polynomial Matrices*, author preprint version 2.0, submitted to the *Journal of the Franklin Institute*: [doi:10.5281/zenodo.25250141](https://doi.org/10.5281/zenodo.25250141). The study covers the scalar computations in Section 5. Theorem 6 for uncertain polynomial matrices is outside the implemented robust family scope.

## Start in MATLAB

From the directory containing `qstab_setup.m`, run:

```matlab
qstab_setup('Examples',true);
run_qstab_jfi('list');
R = run_qstab_jfi('all','Plots',true);
R.status
R.export.status
R.files.zip
assert(R.ok && R.numericalArticleComplete);
assert(R.export.ok && isfile(R.files.zip));
```

The catalogue describes the available selections. Run the study in the public qstab environment; the article calculations use ordinary real component arrays and public qstab functions. The user's internal polynomial and quaternion classes are not required. MATLAB does not launch Python.

| Selection | Work performed | Completes the numerical article study? |
|---|---|---|
| `'all'` | Gain and witness calculations, all thirteen fresh subdivision runs, nine public qstab member checks and a test of all five mechanical facets | Yes, when all required checks pass |
| `'quick'` | Gain and witness calculations and the twenty triangles at `sigma=0.79` | No |
| `'qstab'` | Nine public qstab member checks and the five-facet mechanical family test | No |
| `'list'` | Print the selections without calculating or exporting results | No |

Options are `Plots=false`, `Visible='off'`, `Verbose=true`, and `OutputDirectory` set by default to `qstab_jfi_results` beside the launcher. Each calculation uses a new run directory. The successfully rebuilt archive is `qstab_jfi_results.zip` beside the launcher. The output directory and ZIP path are reported in `R.outputDirectory` and `R.files.zip`.

For a short run without figure export:

```matlab
R = run_qstab_jfi('quick','Plots',false);
assert(R.ok);
assert(R.export.ok && isfile(R.files.zip));
```

For the public qstab checks alone:

```matlab
R = run_qstab_jfi('qstab','Plots',false);
R.qstab.familyStatus
R.qstab.familyDecision
R.qstab.processedFacets
```

`R.ok` concerns the selected numerical checks and restoration of the MATLAB path, current folder and random-number state. `R.numericalArticleComplete` requires the full `'all'` selection, all thirteen numerical rows and the public qstab checks. `R.export.ok` concerns the saved files and ZIP. A successful numerical result does not imply a successful export. If export fails, `R.files.zip` is empty rather than pointing to an older archive.

## What is reproduced

| Manuscript location | Computation | Meaning |
|---|---|---|
| Section 5.1, fixed controller | Five correlated mechanical vertices, the open-loop example, the independent-box witness and the full correlated family at `k_D=1.5` | Public qstab nominal checks and a separate full-family decision |
| Section 5.1, variable gain | Critical gain, independent-box threshold and the 69-by-5 nonexceptional coefficients | New gain analysis, with double-precision and exact rational evidence distinguished |
| Section 5.2, equation (35) | Revised six-generator cubic family and the specified interior witness | The actual JFI family, retaining the order of quaternion multiplication |
| Section 5.2, Table 1 | Direct full-simplex and fifteen-face subdivision at shifts `sigma=0` and `sigma=3/4` | Recomputed operation counts under the article's prescribed subdivision rules |
| Section 5.2, intermediate rates | Both subdivision choices at `sigma=1/4, 1/2, 5/8, 7/10` | Four further matched comparisons |
| Section 5.2, two-dimensional faces | All twenty triangles at `sigma=79/100`, together with an admissible interior counterexample | Stable two-dimensional subfamilies do not establish the stricter requirement on the whole family |

The thirteen subdivision runs comprise six full-simplex/three-face pairs and one twenty-triangle study. They are article calculations. Their operation counts are not the counters of `qstab.zeroexclude`, whose numerical algorithm has its own choices and budgets.

## The polynomial data and the shift

Coefficients are stored in ascending powers. A four-row real component array records the `1`, `i`, `j`, `k` components of a scalar quaternionic polynomial; its rows are coordinates, not four separate scalar uncertainty parameters. Real convex weights are shared by every polynomial coefficient.

For the cubic example, set `phi=s+1+i`, `psi=s+3+k` and `c_j=2+3*u_j`, with the four tetrahedral directions given in the paper. The first four generators are `p_j=phi*(s+c_j)*psi`. The last two are

```text
p_5 = p_1 + (j*s+k)/5
p_6 = p_1 + 2*j*s^2
```

The multiplication order is part of the definition. For a required decay rate `sigma`, the study forms `q_j(s)=p_j(s-sigma)`. Thus strict Hurwitz stability of every shifted member means that every original root satisfies `Re(lambda)<-sigma`.

The old `G07` example and `reproducibility/qb03` use different fifth and sixth generators. Their original certificate remains a valid reproduction of [preprint version 1.0](https://doi.org/10.5281/zenodo.24136448); it is not the certificate for the present example.

## Numerical calculations and exact certificates

The MATLAB article calculation constructs the polynomial data and repeats the specified subdivision searches in double precision. It compares newly computed results with separately stored article reference values. It does not obtain the operation counts by reading a certificate. A successful comparison establishes numerical reproduction in the reported environment.

The exact rational workflow independently checks the gain identities and the stored certificates. Its coverage includes the initial parameter domains, bisection coverage, the affine constant-coefficient condition at zero frequency, strict Bernstein separation on positive-frequency intervals, coverage through the cutoff and the all-frequency tail bound. An exact replay is verification of the supplied certificates, not a fresh search for those certificates.

The public qstab family test is a third, numerical calculation. `qstab.zeroexclude` applies its own adaptive algorithm and returns its own assurance and budget information. Its counters are not required to equal Table 1. A nominal unstable member is a counterexample; inability to certify a whole family within a budget is an unresolved result.

## Read the MATLAB results

| Report field | Contents |
|---|---|
| `R.paper.mechanical` | Fresh gain and mechanical calculations |
| `R.paper.cubic` | Fresh cubic-family and witness calculations |
| `R.paper.search.counts` | Fresh operation counts for the selected subdivision runs |
| `R.paper.search.fields` | Names of the eight operation counters |
| `R.paper.search.sigma`, `R.paper.search.generators` | Shift and number of generators for each numerical row |
| `R.reference.counts` | The thirteen article target rows, kept separate from calculated data |
| `R.qstab` | Public qstab nominal checks and the mechanical family decision, when selected |
| `R.exact` | `NOT_RUN_BY_MATLAB`; no exact Python proof is claimed by this runner |

`Plots=true` exports illustrations based on the calculated data. Numerical operation-count agreement, a numerical qstab decision and an exact rational replay retain their distinct meanings.

## Recorded native MATLAB run

The complete `run_qstab_jfi('all','Plots',true)` study passed on **16 December 2026** in MATLAB **R2024b Update 2**, Windows PCWIN64. All thirteen numerical rows matched all eight article reference counters. The separate public qstab calculation passed nine nominal member checks and returned `stable` for all five mechanical facets, using 411 cells.

The run returned `NATIVE_MATLAB_JFI_OK`, `R.numericalArticleComplete=true` and `EXPORTED_SAVED_JFI_RESULTS`. Both figures were saved as PNG and PDF together with MAT, JSON, TXT and CSV results. The MATLAB path, current folder and random-number state were restored. All 223 recorded MATLAB source hashes match the package used for the run; subsequent release finalization changes only descriptive validation text, documentation and evidence.

The native runner reports `R.exact.status='NOT_RUN_BY_MATLAB'`, as intended. The successful exact rational verification of all thirteen certificates is a separate recorded computation. See the [JFI validation record](../verification/JFI_VALIDATION.md) and [portable native report](../verification/native-matlab-jfi-0.20.1.json) for the numerical results and source identity.

## Run the exact rational verification

From the repository root, in a terminal:

```text
python reproducibility/qb03_jfi/replay.py --selection all --verify --output qstab_jfi_exact_results
```

The checker requires **Python 3.10 or later** and uses only the standard library; no `pip` installation is needed. Use `python3` if `python` does not select Python 3. This command verifies all thirteen stored rational certificates in addition to the gain identities and witnesses. The option `--verify` is required for the full certificate replay. Without it, the quick check covers the algebraic identities, witnesses and stored run summaries; it does not establish that all certificate leaves have been rechecked.

The selected output directory contains `report.json`, `report.txt` and `certificate_summary.csv`. A successful full replay has `report.ok=true`, status `EXACT_CERTIFICATES_OK`, `report.scope.completeCertificatesVerified=13` and `report.scope.all13ProofsVerified=true`. The process exits with code zero on success and a nonzero code on failure. The default quick check reports `QUICK_CONSISTENCY_OK`, which has a narrower scope.

The optional `--rerun` mode reconstructs the exact searches. It is separate from verifying the supplied certificates and is unnecessary for ordinary replay. Use `--verify --rerun --selection all` when both fresh searches and certificate verification are intended. The corresponding successful status is `EXACT_CERTIFICATES_AND_SEARCHES_OK`. `report.scope.freshSearches` records how many searches were rebuilt; it is zero for ordinary verification. Keep the exact report with the MATLAB results when recording both kinds of evidence.

## Reference values from the article

These are comparison targets, not substitutes for calculated results.

The mechanical simplex is robustly Hurwitz exactly when `k_D > k_crit`, where `k_crit=t_0-1/5` and `t_0` is the unique positive zero of `8*t^4-4*t^3-10*t^2-3*t-4`. Numerically, `k_crit` is approximately **1.3738654350605**. The independent-box threshold is approximately **1.5861406616345**. The interval between these thresholds quantifies the benefit of retaining the prescribed correlations.

| Table 1 quantity | `sigma=0`, full simplex | `sigma=0`, fifteen faces | `sigma=3/4`, full simplex | `sigma=3/4`, fifteen faces |
|---|---:|---:|---:|---:|
| Final parameter cells | 1 | 15 | 1,008 | 426 |
| Parameter splits | 0 | 0 | 1,007 | 411 |
| Attempted frequency intervals | 25 | 333 | 24,571 | 9,945 |
| Accepted frequency intervals | 13 | 174 | 7,898 | 3,243 |
| Processed control polynomials | 525 | 3,330 | 515,991 | 99,450 |
| Certificate expansions | 273 | 1,740 | 165,858 | 32,430 |
| Maximum parameter depth | 0 | 0 | 19 | 11 |

At `sigma=3/4`, the face computation uses approximately **81% fewer processed controls** and **80% fewer certificate expansions**. At `sigma=0`, the full-simplex calculation is cheaper. These are counts for this example and algorithm; they are not elapsed-time measurements or a general speed guarantee.

At `sigma=79/100`, the twenty triangular subfamilies pass, but the weights `(0,1,2,2,0,5)/10` give a member whose shifted fifth Hurwitz determinant lies between **-43408 and -43407**. The witness invalidates the stricter requirement for the full family even though all two-dimensional faces pass.

## Relation to the general qstab functions

The general scalar polytope test can use the existing complete four-generator reduction:

```matlab
F = qstab.family('polytope',{[1 1],[2 1]});
[tf,Info] = qstab.robuststable(F, ...
    'Method','zeroexclusion','Reduction','four-generator');
tf
Info.status
```

The reduction checks complete generator hulls, including interiors; it does not merely test the listed polynomials. A fixed-degree condition is checked on the full family before the reduced tests. Values `tf=1`, `tf=0` and `isnan(tf)` distinguish a sufficient numerical stability decision, a demonstrated failure of strict stability, and an unresolved result or unmet assumptions. Inspect `Info.status` and the witness or assurance fields.

Theorem 2's root-region statements and Corollary 5's extrema explain why low-dimensional subfamilies suffice for the covered questions. They do not make a sampled plot a complete root-region computation or turn the stability test into a global spectral-abscissa optimizer. Proposition 7 bounds local enclosure error quadratically in the coefficient diameter. Proposition 8 concerns refinement with vanishing parameter and frequency meshes; finite time, depth or cell limits still allow an unresolved return.

Nominal quaternion state matrices and the experimental nominal square polynomial-matrix companion are documented elsewhere. The robust matrix-family extension of Theorem 6 is not part of this study.

## Citation and source identity

The JFI manuscript itself cites [qstab 0.18.0](https://doi.org/10.5281/zenodo.24086085) for the fixed-gain mechanical calculation. That citation describes the software actually used for that calculation. The new scalar study accompanies qstab 0.20.1; a new calculation should cite its own software version, the JFI preprint and any exact certificate material used.

The software version and the preprint version have separate identifiers. [CITATION.cff](../CITATION.cff) and [CITATION.bib](../CITATION.bib) contain the current references. The earlier G07 and `reproducibility/qb03` source inventory retain their original manuscript identity. See [the validation record](../verification/VALIDATION.md) for the scope of the available computational evidence.

## Acknowledgements

This work was co-funded by the European Union under the project ROBOPROX (reg. no. CZ.02.01.01/00/22_008/0004590).
