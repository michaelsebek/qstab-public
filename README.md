# qstab · Quaternion Stability Toolbox for MATLAB

**Version 0.20.1** · [Read the illustrated guide](docs/qstab_manual.pdf) · [Function reference](docs/api_index.md) · [JFI polytope article](docs/jfi_article.md) · [Scalar one-parameter article](docs/oneparameter_article.md) · [Interval article](docs/interval_article.md) · [Installation and dependencies](docs/installation.md)

Test nominal and robust strict stability for scalar quaternionic polynomials; compute right spectra of quaternion state matrices and representatives of algebraic zero classes. Families may be polytopes, independent coefficient intervals, real affine families, or one constant quaternion acting from a specified side. Coefficient balls and component boxes, continuous and discrete tests, radii, witnesses, and sampled plots are included in this release. Robust polynomial matrices are outside the supported scope; the square polynomial-matrix companion is a nominal experimental feature.

**JFI study verified in native MATLAB:** on 16 December 2026, `run_qstab_jfi('all','Plots',true)` completed in MATLAB R2024b Update 2 on Windows. All **13 numerical comparison rows**, **nine nominal qstab checks** and **five mechanical facets** passed; both figures and the result archive were exported. [JFI validation](verification/JFI_VALIDATION.md) · [Native report](verification/native-matlab-jfi-0.20.1.json).

**Earlier validation records:** the native MATLAB R2024b Update 2 records for the 0.20.0 candidates cover **748/748 ordinary public checks** for rc.1, and **32/32 targeted checks** plus **13/13 one-parameter article groups with 139/139 comparisons** for the corrected rc.2. These historical totals are separate from the JFI study. See the [validation record](verification/VALIDATION.md) for their scope.

### Reproduce the JFI polytope article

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

This study follows preprint **version 2.0**, submitted to the *Journal of the Franklin Institute*. It covers the mechanical feedback-gain threshold, the revised cubic family and the comparison between full-simplex and face subdivision for a prescribed decay rate. The MATLAB calculations and the separate exact rational certificate checks have distinct reports. [Commands, reference values and scope](docs/jfi_article.md).

The robust polynomial-family routines support scalar quaternionic polynomials. **Theorem 6 for uncertain polynomial matrices is outside their implemented scope.** The earlier `G07` example and `reproducibility/qb03` certificates remain available as reproductions of preprint version 1.0; their cubic family is different from the JFI example.

### Reproduce the scalar one-parameter article

```matlab
qstab_setup('Examples',true);
R = run_qstab_oneparameter('all','Plots',true,'ExactCertificates','auto');
R.status
R.articleComplete
R.archiveFile
assert(R.ok,'Inspect the saved report: %s',R.archiveFile)
```

This calculates E1–E7, the two additional tangency variants and directional diagnostics from manuscript revision 7. `run_qstab_oneparameter('list')` lists the keys; use `'E1'` for one case. The automatic ZIP is `qstab_oneparameter_results.zip` at the package root. Optional Symbolic Math Toolbox enables fresh `qstab.raycertificate` and `qstab.radiuscertificate` proofs plus the 42 algebraic identities. An absent or skipped exact engine is explicit: `R.ok` can be true while `R.articleComplete` is false. No Python process is launched by MATLAB. See [all commands, output locations and assumptions](docs/oneparameter_article.md).

`qstab.freqmargin` now also describes the nearest-gain geometry and both evaluation-side zero witnesses. CT scalar margin calls record automatic or explicit frequency scaling; E7 can be supplied in its original units. The new exact ray enclosure is the first **positive** contact, including tangencies; the existing numerical ray output remains a **signed stable interval**.

### Reproduce the interval article and supplement

```matlab
qstab_setup('Examples',true);
R = run_qstab_intervals('all','Plots',true);
R.archiveFile
assert(R.ok,'Inspect the saved interval report: %s',R.archiveFile)
```

This runs the 24 source-linked groups from `IJRCN_manuscript_v7` and `IJRCN_Zenodo-supplement_v5`. Use `run_qstab_intervals('list')` to see the key or `run_qstab_intervals('I19','Plots',true)` for the five-gain regulator. Each run retains actual results, separate reference values, comparison checks and diagnostics. The current-run ZIP is `qstab_interval_results.zip` beside the launcher. Native quaternion is the default; `UseQuaternion=false` explicitly selects ordinary component structs. The optional exact certificate replay is separate from numerical root checks; see [instructions and scope](docs/interval_article.md).

### First minute

Unzip to a new folder. Change the MATLAB current folder to the directory containing `qstab_setup.m`. Run:

```matlab
qstab_setup('Examples',true);
F = qstab.family('polytope',{[1 1],[2 1]});    % p(s)=s+a, 1 <= a <= 2
[tf,info] = qstab.robuststable(F);
tf                                             % 1
info.status
R = qstab_guide_example('G06');                % one checked, headless example
```

Use `tf==1`, `tf==0`, and `isnan(tf)`: the three results are strictly stable, demonstrably not strictly stable, and undecided or unmet assumptions. Open `info.status` for the distinction. For a robust failure also inspect its witness. Coefficients are **ascending**; [2 3 1] is 2+3s+s². Scalar roots are algebraic similarity classes: they need not vanish under point evaluation at the displayed representative.

### From question to runnable code

| Question | Where to start |
|---|---|
| How do I enter quaternion coefficients or select continuous, forward, or delay time? | Guide examples G01 and G02 |
| What are the right eigenvalues of a matrix? | G03 · `qstab.eig`, `qstab.eigpairs` |
| How far can one quaternion move in a fixed direction? What if its physical range is bounded? | G04 and G11 · `qstab.raymargin` |
| How do independent component intervals differ from shared parameters? | G05 · `qstab.family` |
| How can a local enclosure exclude zero when the global one cannot? | G06 and G07 · [earlier polytope examples and exact checks](docs/papers.md#earlier-polytope-preprint-and-reproduction) |
| How do I reproduce the revised polytope article submitted to JFI? | `run_qstab_jfi` · [JFI scalar study](docs/jfi_article.md) |
| How do I inspect a certificate or a destabilising member? | G08 |
| What changes when the perturbation set is a ball instead of a box? | G09 |
| How do I plot sampled zero classes or the values of a seeded random family? | G10 · `qstab.plotFamilyZeros`, `qstab.plotFamilyValues` |

`qstab_guide_example()` lists the keys; `qstab_guide_example('all')` executes all eleven in local function workspaces. The examples do not write files, download software or open figures. To make figures, use the explicit plot calls in the guide. To validate a full **native** installation separately, use `report=run_qstab_public('Figures',false)`. That acceptance run writes `qstab_test_results.zip` beside the runner; it checks basic graphics even when optional figure export is disabled. [Read the validation record](verification/VALIDATION.md).

### Article, citation and license

The companion texts include M. Šebek's preprint [*Sharp Face Theorems for Robust Stability of Quaternionic Polynomials and Polynomial Matrices*](https://doi.org/10.5281/zenodo.25250141), version 2.0, submitted to the *Journal of the Franklin Institute*, and the manuscript *Kharitonov-Type Face Reductions and Exact Stability Tests for Quaternionic Interval Polynomials*. The published technical note [*Quaternionic Interval Polynomials: Worked Examples and Verification Guide*](https://doi.org/10.5281/zenodo.24389775) supplies worked examples and verification guidance. The software version and the mathematical texts have separate citation records. The package also includes methods outside those texts' scope. [Polytope research notes](docs/papers.md) · [Interval study and references](docs/interval_article.md) · [Cite this version](CITATION.cff) · [MIT license](LICENSE) · [Release notes](RELEASE_NOTES.md).

For optional integrations and MathWorks product checks, see [installation](docs/installation.md). There is no mandatory third-party GitHub download.

### Acknowledgements

This work was co-funded by the European Union under the project ROBOPROX (reg. no. CZ.02.01.01/00/22_008/0004590).
