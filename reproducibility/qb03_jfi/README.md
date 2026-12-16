# Scalar reproduction for the JFI polytope preprint

**Michael Šebek, _Sharp Face Theorems for Robust Stability of Quaternionic
Polynomials and Polynomial Matrices_, author preprint version 2.0, submitted
to the Journal of the Franklin Institute.**
[doi:10.5281/zenodo.25250141](https://doi.org/10.5281/zenodo.25250141).

This directory contains the original exact-rational scripts and certificates
for the scalar examples in Sections 5.1 and 5.2. The public MATLAB study is
started with `run_qstab_jfi`; see the [article guide](../../docs/jfi_article.md).
The Python checks below can be run separately without MATLAB, qstab on the
MATLAB path, or a quaternion package.

## Requirements and commands

Use **Python 3.10 or later** with its standard library. No `pip` installation
is needed. Keep assertions enabled: omit Python's `-O` and `-OO` switches.
Run the following commands from the qstab repository root. Use `python3`
instead of `python` if that is the Python 3 command on your system.

```text
python reproducibility/qb03_jfi/replay.py
python reproducibility/qb03_jfi/replay.py --verify --output qstab_jfi_exact_results
```

The first command performs a quick consistency check. The second additionally
verifies all thirteen complete rational certificates and saves portable
results. The source scripts and certificate files are copied to a temporary
directory for execution; their distributed originals remain intact.

| Command option | Fresh work performed |
| --- | --- |
| No options | Recompute the exact gain coefficients and witnesses; check all thirteen stored certificate summaries against the article CSV. |
| `--verify` | Also reconstruct and check the selected complete certificates in rational arithmetic: domain coverage, polynomial identities, endpoint and tail conditions, stable references and strict Bernstein inequalities. |
| `--rerun` | Also repeat the selected exact searches, including unsuccessful trials; compare subdivision trees, vertex weights, separators, terminal failures and operation counts with the archive. |
| `--selection table1` | Select the four runs at rates 0 and 3/4 for `--verify` and/or `--rerun`. |
| `--selection triangles` | Select the twenty-triangle calculation at rate 79/100. |
| `--selection all` | Select all thirteen runs; this is the default selection. |
| `--output DIRECTORY` | Save `report.json`, `report.txt` and `certificate_summary.csv` in the given directory. Existing files of these names are replaced. |

The exact gain and witness calculations and the thirteen summary comparisons
are always performed, whatever the selection. For example:

```text
python reproducibility/qb03_jfi/replay.py --selection table1 --verify
python reproducibility/qb03_jfi/replay.py --selection triangles --verify --rerun
```

To reproduce the costs of **every** search, including rejected trials, run:

```text
python reproducibility/qb03_jfi/replay.py --verify --rerun --output qstab_jfi_exact_results
```

Fresh searches take longer than checking their stored proofs. Their run times
depend on the machine and are not the operation counts reported by the paper.

## Reading the result

The process exits with code zero only when all requested checks and report
exports succeed. A failed check exits with a nonzero code; a partial report is
saved when possible. The JSON fields make the executed scope explicit:

| Field | Meaning |
| --- | --- |
| `ok` | All requested mathematical and consistency checks passed. The CLI exit code also accounts for report-export failures. |
| `status = QUICK_CONSISTENCY_OK` | Fresh gain and witness checks and archived summary comparisons passed; complete proof verification and search reproduction were not requested. |
| `status = EXACT_CERTIFICATES_OK` | Every selected complete rational certificate was verified. |
| `status = EXACT_SEARCHES_OK` | Every selected search was repeated and matched the archive. |
| `status = EXACT_CERTIFICATES_AND_SEARCHES_OK` | Both complete proof verification and search reproduction were performed for the selection. |
| `scope.completeCertificatesVerified` | Number of certificates freshly checked by the independent verifier. |
| `scope.all13ProofsVerified` | True only after all thirteen complete proofs were checked in this invocation. |
| `scope.freshSearches` | Number of searches actually repeated in this invocation. |
| `scope.all13SearchCostsReproduced` | True only after all thirteen searches, including failed trials, were reproduced. |
| `scope.sourceFilesUnchanged` | The distributed source fingerprints still agree after the checks. |

`certificate_summary.csv` contains the stored counts after consistency checks.
It is not by itself evidence that the unsuccessful trials were rerun. Actual
proof audits appear in `proofVerification`; actual regenerated searches appear
in `searchReproduction`. The default quick command never sets either of the
two `all13...` fields to true.

## What is checked

### Section 5.1: exact gain threshold

The original `source/gain.py` expands the quartic in the five barycentric
weights and in the shifted gain `u = k_D - 137/100`. It independently compares
the expansion with `source/gain_coefficients.csv`. The exceptional monomial
is checked against `H(k_D + 1/5)/8`; the other 69 monomials have five strictly
positive coefficients each. Rational sign checks bracket the critical gain
between 1.3738654350605 and 1.3738654350606.

The MATLAB runner computes the numerical threshold independently. The public
qstab call in that runner tests the fixed-gain mechanical family through its
ordinary numerical interface; it does not claim that qstab's general
floating-point routine supplies this exact coefficient proof.

### Section 5.2: prescribed decay rate

The cubic generators are those of equation (35), including
`p5 = p1 + (j*s + k)/5` and `p6 = p1 + 2*j*s^2`. They differ from the earlier
polytope preprint's cubic example. The [older qb03 reproduction](../qb03/)
retains its own original source identity.

The thirteen certificates cover six matched pairs at rates
`0, 1/4, 1/2, 5/8, 7/10, 3/4`, followed by the twenty-triangle calculation at
`79/100`. Each pair compares the full five-dimensional simplex with its
fifteen tetrahedral faces. The four rows at rates 0 and 3/4 give Table 1.

The twenty-triangle result at 79/100 concerns only those triangles. The exact
interior witness in `source/witnesses.json` shows that their full convex hull
does not satisfy that decay-rate requirement. A second witness shows why a
coarse control enclosure can contain zero at a positive frequency even though
the actual stability requirement can be certified after parameter subdivision.

Intervals meeting zero use the scaled imaginary coordinate described in the
paper. Their separation gaps are **not** reported as uniform bounds on the
unscaled norm polynomial. Zero itself is covered by the separate affine
constant-coefficient check. The common cutoff and Cauchy tail bound are checked
as part of complete proof verification.

These are article-specific scripts, not a general Python implementation of
qstab. They do not implement Theorem 6 for uncertain matrix polynomials.

## Data conventions and provenance

- JSON polynomial coefficients are in ascending powers; each coefficient has
  components in the order `(1,i,j,k)`.
- JSON indices for generators and edges start at zero. The article and witness
  descriptions number generators from one.
- Polynomial products retain the stated quaternion multiplication order.
- `sources.json` identifies the public preprint, the author's original
  supplement archive and the SHA-256 digest of each supplied source file.
- Every file under `source/` is preserved byte for byte from the author's
  supplement. Its own README contains details of the original standalone
  commands. Use the wrapper above for digest checks and temporary execution.
- `matlab/check_JFI_R2.m` is the separately supplied numerical MATLAB checker.
  Its native evidence and the new public launcher's acceptance instructions
  are described in the main article guide and validation documentation.
- The preprint's citation of qstab 0.18.0 identifies the version used for its
  fixed-gain mechanical example. It is not replaced by the new package version.

## Acknowledgement

This work was co-funded by the European Union under the project ROBOPROX
(reg. no. CZ.02.01.01/00/22_008/0004590).
