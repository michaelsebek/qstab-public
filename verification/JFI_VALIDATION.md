# Validation of the scalar polytope study in qstab 0.20.1

**The complete qstab 0.20.1 scalar polytope study passed natively on 16 December 2026.**
The saved result archive binds that run to the 223 MATLAB files distributed with the original v0.20.1 tag.
The documentation update changes only comments in run_qstab_jfi.m
and a bibliographic string in src/+qstab/about.m among these files.
The original MATLAB evidence and source hashes below refer to that tag. The earlier standalone article check and the independent exact rational
verification retain their separate records below.

## Complete native MATLAB run

The author supplied run `20261216T102328_tp8ee28139_cb61_4fd7_a0ed_6bbc1d5b45ea`,
using MATLAB `24.2.0.2773142 (R2024b) Update 2`, PCWIN64. Its eleven-file ZIP
passes CRC checks. MAT and JSON agree throughout, including all 13 rows of
eight computed operation counters and their reference values.

| Check | Result |
|---|---|
| Complete JFI numerical study | `NATIVE_MATLAB_JFI_OK`, both requested groups passed |
| Article comparisons | All 13 rows and 104 counters agree with their references |
| Current public qstab | Nine nominal members passed; all five mechanical facets stable at gain 1.5, 411 processed cells |
| Environment | Path, current folder and RNG restoration reported successful |
| Graphics and export | Two PNG and two PDF figures, MAT/JSON/TXT/CSV and current-run ZIP exported; `EXPORTED_SAVED_JFI_RESULTS`, no recorded errors |
| Source reconciliation | All 223 paths, SHA-256 digests and byte sizes match the tested distribution; no extra or missing MATLAB sources |
| Exact rational replay | Not launched by MATLAB; the separately verified 13 certificates retain the record below |

[Portable native evidence](native-matlab-jfi-0.20.1.json) retains the full source
manifest and the original archive/artifact digests. The
[readable report](jfi-native-0.20.1/report.txt),
[computed counts](jfi-native-0.20.1/computed_counts.csv),
[reference counts](jfi-native-0.20.1/reference_counts.csv), and
[computed values](jfi-native-0.20.1/values.csv) omit personal installation paths.
The original native figures are included in the same directory.

This run does not repeat the historical 748-check general regression suite.
`NOT_RUN_BY_MATLAB` is the intended status of the separate Python proof replay.

### Finalization after the native run

All tested numerical algorithms, examples, tests, the new launcher and the
original article checker remain byte-identical. Of the 223 MATLAB files,
**222 are identical to the native-run sources**. The sole change is the
descriptive `info.jfiValidation` string in `src/+qstab/about.m`, which now
reports the completed native run. Documentation, portable evidence and the
distribution manifest are updated. No new MATLAB run is claimed after these
text-only finalization edits.

## Sources and original native MATLAB evidence

The article is Michael Šebek's *Sharp Face Theorems for Robust Stability of
Quaternionic Polynomials and Polynomial Matrices*, author preprint 2.0:
[10.5281/zenodo.25250141](https://doi.org/10.5281/zenodo.25250141).

The 24 files in `reproducibility/qb03_jfi/source/` are byte-for-byte copies
from `JFI_author_package_r2.zip → Upload/JFI_supplement.zip`.
[sources.json](../reproducibility/qb03_jfi/sources.json) records their hashes.
The revised cubic definition, Table 1 and the associated subsection in the
R2 and R3 author packages agree; later editorial changes clarify the gain
coefficient expansion and the independent MATLAB checks.
[Source comparison](jfi-manuscript-source-comparison.json).

The unchanged numerical checker has SHA-256
`336c4c20bb90d5c41d0ca002ab1c9b19c6010cab266e434d961b9d51c7400297`.
The author supplied it together with `JFI_R2_vysledek.mat`. That report records
MATLAB `24.2.0.2773142 (R2024b) Update 2`, PCWIN64, start `20261215T075813`,
and `PASS` for mode `all`. Its elapsed time was 1.5182575 seconds, a property
of that particular run rather than a portable timing claim.

The original MAT report has no embedded source fingerprint, so the historical
byte-level binding of source and execution is not asserted. The report also
does not include the optional `qstab` mode or the new launcher's export code.
[Portable evidence](native-matlab-jfi-original.json) retains the source/report
digests and computed data; [original counts](jfi-original-native-counts.csv)
provide all 13 rows. Personal installation paths are not included.

## Exact checks freshly executed during release preparation

The command was:

```text
python reproducibility/qb03_jfi/replay.py --selection all --verify --output qstab_jfi_exact_results
```

All 13 proof certificates passed in Python 3.12.16 using the standard-library
`fractions.Fraction` arithmetic. The independent verification checked:

- 391,525 scalar Bernstein identities;
- 2,740,675 strictly positive Bernstein coefficients;
- 24,446 accepted parameter-frequency intervals;
- the initial parameter domains, exact subdivision coverage, zero-frequency
  endpoint, finite-frequency coverage, common tail bound and stable reference
  vertices, as recorded separately for each certificate;
- the exact gain coefficients and the two article witnesses.

On 20 December 2026 the repeat verification took 156.04 seconds. This is a
verification duration, not a comparison of the qstab algorithms.
[Current JSON report](jfi-exact-current/report.json),
[readable report](jfi-exact-current/report.txt), and
[certificate summary](jfi-exact-current/certificate_summary.csv) retain the
actual results. The source files were unchanged after execution.

A separate fresh exact search reproduced the twenty-triangle study at
`sigma=79/100`: 130 final cells, 3,148 attempts, 18,888 processed controls,
1,005 accepted intervals and 6,030 expansions. The complete trees, weights,
certificates and unsuccessful terminal trials were compared, not just these
counters. [Search report](jfi-exact-search-triangles/report.json).

Three targeted wrapper checks also passed: rejection of Python `-O`, rejection
of changed original source bytes, and rejection of output inside the frozen
source directory. [Wrapper checks](jfi-exact-wrapper-checks.json).

These are article-specific exact certificates, separate from the double-
precision public qstab solver. They do not establish polynomial-matrix support
or change the assurance of the general numerical routines.

## New MATLAB launcher and public source scope

`run_qstab_jfi.m` and the original checker passed static syntax parsing with
MISS_HIT Core 0.9.44, MATLAB 2022a grammar (the parser's latest supported
grammar): two files, no syntax errors. This is not a MATLAB execution.
[Launcher review](jfi-launcher-static-review.json).

Against GitHub main commit `7d2532fc7e11cceca300aaa7cd93d82c9a7cbd26`,
217 of the 221 existing MATLAB files are byte-identical. Four files change
only version/descriptive text: `qstab_setup.m`, `run_qstab_public.m`,
`src/+qstab/about.m`, and `src/+qstab/Contents.m`. The new launcher and original
article checker are separate additions. No existing algorithm, example or
test is changed, and `reproducibility/qb03` retains its earlier preprint data.
[Exact source differences](release-0.20.1-differences.json).

The updated PDF manual has 26 pages. Its cover, contents, historical cubic
page and all three new JFI pages were visually inspected. The final build
has no unresolved references, overflowing boxes or missing characters;
fonts are embedded. [Manual review](jfi-manual-review.json).

## Repeating the validated native study

In the extracted public package, run:

```matlab
qstab_setup('Examples',true);
R = run_qstab_jfi('all','Plots',true);
assert(R.ok && R.numericalArticleComplete);
assert(R.export.ok && isfile(R.files.zip));
assert(isequal(size(R.paper.search.counts),[13 8]));
assert(R.qstab.nominalChecks==9 && R.qstab.processedFacets==5);
```

This recomputes all numerical article rows, performs the separate current
public-qstab checks, restores path/folder/RNG, and exercises the new result
export. A successful complete native status is `NATIVE_MATLAB_JFI_OK`, with
export status `EXPORTED_SAVED_JFI_RESULTS`. A failure or unresolved family
decision remains visible. Python is not launched by MATLAB.

The author has already completed and supplied this full run. Repeating it is
optional for a new installation or changed sources; it is not required again
for the text-only finalization described above. Keep each result archive
with its corresponding source version.

## Acknowledgements

This work was co-funded by the European Union under the project ROBOPROX (reg. no. CZ.02.01.01/00/22_008/0004590).
