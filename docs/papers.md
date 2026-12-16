# Companion papers and reproducible code

## Current polytope preprint: Journal of the Franklin Institute

**Michael Šebek, “Sharp Face Theorems for Robust Stability of Quaternionic Polynomials and Polynomial Matrices.”** Author preprint, version 2.0, submitted to the *Journal of the Franklin Institute*: [doi:10.5281/zenodo.25250141](https://doi.org/10.5281/zenodo.25250141). This DOI identifies the preprint, not a published journal article. The [JFI scalar study](jfi_article.md) maps the implemented computations to the revised manuscript.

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

A shared vector of real nonnegative weights defines every coefficient of a polytope member. In the scalar fixed-degree setting, Theorem 2 reduces robust Hurwitz or Schur stability to whole faces of dimension at most three; equivalently, complete hulls of at most four generators suffice. The existing `Reduction='four-generator'` option tests these complete subfamilies after a degree check on the full family. The default method of `qstab.robuststable` is Lyapunov subdivision; use `Method='zeroexclusion'` to select the zero-exclusion route.

The JFI study adds the mechanical gain threshold and the revised cubic decay-rate example. MATLAB calculations in double precision and exact rational certificate verification have distinct purposes and reports. The paper's finite-success result does not guarantee completion under a fixed numerical budget. An exhausted budget remains unresolved.

Theorem 6 concerns uncertain polynomial matrices and is outside the implemented robust family scope. Existing nominal state-matrix and experimental nominal polynomial-matrix functions have their own documented assumptions. The statements about the boundary and full attainable root set in Theorem 2, the extrema in Corollary 5 and the enclosure bound in Proposition 7 do not by themselves define additional public solvers.

The manuscript cites **qstab 0.18.0**, [doi:10.5281/zenodo.24086085](https://doi.org/10.5281/zenodo.24086085), for the fixed-gain mechanical calculation. That historical citation remains valid. Cite the software version used for a new calculation separately using [CITATION.cff](../CITATION.cff).

## Earlier polytope preprint and reproduction

**Michael Šebek, “A Sharp Face Theorem for Robust Stability of Quaternionic Polynomial Polytopes.”** Earlier preprint version 1.0, originally submitted to *Automatica*: [doi:10.5281/zenodo.24136448](https://doi.org/10.5281/zenodo.24136448). The material in `reproducibility/qb03` retains the supplied manuscript source version of 6 November 2026, as recorded in [the source inventory](../reproducibility/qb03/sources.json).

These files reproduce the earlier polynomial data. In particular, its last two cubic generators differ from those in JFI equation (35); the stored certificate below does not reproduce the new Table 1. The files and their original source digests are retained.

| Key | Reproduce | What it shows |
|---|---|---|
| G06 | `qstab_guide_example('G06')` | Two-generator teaching model: dividing the segment excludes zero at one frequency. |
| G07 | `qstab_guide_example('G07')` | Earlier six-generator cubic at zero frequency: a zero of the outer hull, but positive values for the selected actual members. |
| Mechanical exact check | See command below | Quaternion identities, determinants, rational inequalities and the independent-box witness for the earlier fixed-gain four-mode mechanical example. |
| Cubic exact replay | Same command | An independent checker reconstructs the earlier rational certificate: 15 four-generator subfamilies, 1,850 frequency cells, 18,500 Bernstein identities. The local lower bound 13730490575/1073741824 is for the tested faces on [0,30]; the analytical all-frequency bound 1296/361 has a different scope. |

From the repository root:

```text
python reproducibility/qb03/replay.py
```

Use `python3` on systems where `python` does not select Python 3. This earlier-version dispatcher verifies the seven article files against their source digests, copies them into a temporary directory, and runs the two supplied checkers there with assertions enabled. No installation, network request or mutation of the distributed certificate is needed. The included generator is available for research but is not invoked by the replay. The source files reside in [reproducibility/qb03](../reproducibility/qb03/). The manuscript itself is not redistributed here.

## Interval manuscript and technical note

The interval study uses Michael Šebek's manuscript **“Kharitonov-Type Face Reductions and Exact Stability Tests for Quaternionic Interval Polynomials”**, source version 7, together with the supplied supplement version 5. The main article remains a manuscript with its own publication record.

The companion technical note **“Quaternionic Interval Polynomials: Worked Examples and Verification Guide”**, version 1.0, was published on 20 November 2026: [doi:10.5281/zenodo.24389775](https://doi.org/10.5281/zenodo.24389775). This DOI identifies the technical note. The precise source fingerprints used by the software study are listed in the [interval reproduction chapter](interval_article.md#source-identity-and-publication-status).

Run `run_qstab_intervals('all','Plots',true)` after `qstab_setup('Examples',true)` to compute all 24 source-linked groups, retain their 110 result comparisons and export eight figures with their numerical data. See [the interval reproduction chapter](interval_article.md) for individual example keys, output locations, dependencies and the separate optional exact-rational replay. Ordinary MATLAB numerical decisions and exact certificate replay provide distinct forms of evidence; their executed scopes are recorded in [the validation ledger](../verification/VALIDATION.md).

**Other methods.** One-quaternion, coefficient-ball and matrix routines are documented and runnable in the same release. Each method retains its own assumptions and references. See the [manual](qstab_manual.pdf) for assumptions, budgets and what each return value means.


## Scalar one-parameter manuscript

Michael Šebek, **“Stability Radii of Quaternionic Polynomial Families With One Constant Quaternion Parameter”**, supplied manuscript revision 7 (26 November 2026), is the source for the new study. The author plans submission to *Systems & Control Letters*; no journal acceptance, publication or new DOI is asserted here.

The [scalar one-parameter chapter](oneparameter_article.md) maps E1–E7, tangency variants and directional diagnostics to executable keys. `run_qstab_oneparameter` retains source rational data, actual results and independent comparisons. The original thirteen-ray/376-check replay, nine global radius certificates and 42 additional identities are preserved separately from the reusable new solvers. The manuscript PDF and private toolbox source are not redistributed in public.
