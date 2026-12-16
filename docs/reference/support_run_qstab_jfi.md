# run_qstab_jfi

[Function index](../api_index.md) · [Study](../jfi_article.md) · [Manual](../qstab_manual.pdf) · [MATLAB source](../../run_qstab_jfi.m)

## Help and calling sequences

```text
RUN_QSTAB_JFI Reproduce the scalar examples of the JFI polytope preprint.
  R = RUN_QSTAB_JFI runs the two scalar examples, all 13 subdivision
  comparisons, and a separate regression using this public qstab package.
  R = RUN_QSTAB_JFI('all','Plots',true) also exports two numerical figures.
  R = RUN_QSTAB_JFI('quick') checks the gain calculation, the cubic witness
  and the 20 triangular subfamilies at decay rate 0.79. It omits the other
  12 subdivision comparisons and the separate qstab regression.
  R = RUN_QSTAB_JFI('qstab') runs only the public qstab regression: nine
  nominal members and all five tetrahedral facets of the mechanical family.
  C = RUN_QSTAB_JFI('list') prints and returns the mode catalogue. It does
  not execute a calculation, change the path or create a result folder.

  Name/value options (case-insensitive, complete names):
    Plots            false  Save PNG/PDF figures from calculated results.
    Visible          'off'  'on' also keeps the new figure windows open.
    Verbose          true   Print the captured calculation log and paths.
    OutputDirectory  ''     Parent of per-run result folders; the default
                            is <package>/qstab_jfi_results. A relative path
                            is interpreted relative to this package root.
  The fixed archive is <package>/qstab_jfi_results.zip, independent of the
  MATLAB current folder and OutputDirectory. Each raw result folder has a
  unique run ID. Previous raw results are retained. The fixed ZIP is replaced
  only after a new archive has been created and read back successfully.

  Outputs
  R.paper contains the fresh independent MATLAB calculation. In 'all' mode,
  R.paper.search.counts has 13 rows; its columns, decay rates and generator
  counts are in .fields, .sigma and .generators. R.reference contains the
  separately labelled reference values. R.qstab contains the separate
  public qstab result, including familyDecision and familyStatus.

  R.ok means every requested numerical group passed and the caller's path,
  current folder and RNG were restored. R.numericalArticleComplete additionally
  requires 'all', all 13 comparisons and the qstab family result. The success
  status is NATIVE_MATLAB_JFI_OK for a complete MATLAB run. Selected modes and
  Octave have distinct statuses. A qstab result NaN remains unresolved.

  Export is separate: inspect R.export.ok, R.export.status and R.files.zip.
  R.files.zip names an archive made by THIS run; it is empty if archiving
  fails, even when an older fixed ZIP exists. Calculation failures are saved
  with their error and available results. MAT, TXT, JSON and CSV are exported.
  Nonfinite and complex data have explicit tagged representations in JSON;
  MAT retains the original MATLAB values. Plot failures do not erase results.

  Scope
  The source is preprint version 2.0, DOI 10.5281/zenodo.25250141, submitted
  to the Journal of the Franklin Institute. The original check_JFI_R2.m is
  retained unchanged. Its numerical search reconstructs the operation counts
  in double precision; it does not read or prove the rational certificates.
  The qstab regression has its own numerical algorithm and budgets, so its
  cell count is not compared with Table 1. No Python process is launched.
  Exact rational proof replay is a separate command documented in
  docs/jfi_article.md. The matrix-polynomial Theorem 6 is outside this run.

  The launcher temporarily uses this package and MATLAB-root paths, verifies
  selected source locations, and restores the caller's environment. It does
  not initialize an internal toolbox, clear classes or edit startup/savepath.
  Existing figures are retained; only this invocation's hidden figures close.

  Example (start in the extracted qstab_public directory):
    C = run_qstab_jfi('list');
    R = run_qstab_jfi('all','Plots',true);
    R.status
    R.paper.mechanical.kcrit
    R.paper.search.counts
    assert(R.ok && R.export.ok,'Inspect the current result folder.');
    assert(isfile(R.files.zip),'This run did not create an archive.');
    fprintf('Results: %s\n',R.files.zip);

  See also qstab_setup, qstab_check_installation, run_qstab_public,
  qstab.zeroexclude, qstab.robuststable.

  This work was co-funded by the European Union under the project ROBOPROX
  (reg. no. CZ.02.01.01/00/22_008/0004590).
```
