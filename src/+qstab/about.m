function info = about()
%ABOUT Version, scope and dependency information for qstab.
%
%   Examples (ascending coefficients):
%   I = qstab.about();
%   disp(I.dependencies);
%
%   Interpretation:
%   Version, numerical scope, dependency declarations and historical validation text; this is not a fresh validation run.
%
%   Reference: docs/reference/about.html.
%   See also qstab.about.
    info=struct();
    info.name='qstab - Quaternion Stability Toolbox';
    info.version='0.20.1';
    info.buildDate='2026-12-15';
    info.targetMATLAB='R2024b Update 2';
    info.inputTypes='MATLAB quaternion, numeric arrays, cells, and ordinary component/family structs';
    info.coefficients='Ascending: P(:,:,k+1) is the coefficient of v^k';
    info.nominalScope='Scalar algebraic zeros; right matrix spectra; Hurwitz/Schur/delay nominal tests';
    info.robustScope='Scalar zero exclusion for polytopes and correlated CT/DT families; full leading-hull bounds; qB02 cube/degree-parity/quadratic and qB03 four-generator reductions';
    info.qB01='One-quaternion frequency/ray/global numerical margins, nearest-gain geometry and time scaling; optional exact CT scalar ray and global-radius certificates';
    info.coefficientBallScope='Full quaternion weighted l_eta coefficient balls; pointwise spectral classes and witnesses; CT/Schur/delay global radius brackets; no box/ball substitution';
    info.componentBoxScope='Actual-point intrinsic-rank zonotope gauges; CT/Schur/delay global brackets from nested complete-family tests; no sampled-direction lower-bound claim';
    info.experimental='Nominal regular square polynomial-matrix companion support only';
    info.dependencies={'Base MATLAB';...
        'A MathWorks product providing quaternion, when native quaternion inputs are used';...
        'Control System Toolbox optional for large nominal matrix Lyapunov solves';...
        'Symbolic Math Toolbox optional for exact scalar one-parameter certificates and exact article replays'};
    info.rightEigenpairs='qstab.eigpairs: right eigenvectors, canonical diagonal values, per-column residuals and independent basis-rank diagnostics';
    info.validation='Native MATLAB R2024b Update 2: rc.1 public transcript 748/748; rc.2 targeted 32/32 and article 13/13 groups, 139/139 comparisons with exact proofs. Final 0.20.0 changes version/documentation metadata only; no new native final-release run. See verification/VALIDATION.md.';
    info.benchmarkScope='Optional matched full/reduced scalar study; inputs, outputs and timing samples in report.benchmarks, unchanged two-entry ZIP';
    info.diagnosticScope='Read-only retained-cell coverage, fixed-argument outer sets, frequency-enclosure geometry and independently checked member witnesses';
    info.eigenComparison='Fourteen deterministic analytic spectra; optional explicit legacy handle, oriented eigenpairs and matched one-output timings; no qeig alias';
    info.paperExtensions='16 additional finite source-identity/member checks and eight selected regenerated illustrations; not full article reproduction';
    info.paperFigureDirectory='qstab_paper_figures in the package root; PDF/PNG/FIG/CSV outputs, not a replacement test-results ZIP';
    info.paperReproduction='20 source-linked selected qB01/qB02/qB03 cases with separate references and computed outputs; not all paper figures/examples';
    info.publicAcceptance='run_qstab_public: temporary package/MathWorks-only path, source and dependency audits, no legacy solver, unchanged two-entry result ZIP';
    info.releasePlan='Public 0.20.1: JFI scalar article study and documentation update. General uncertain polynomial-matrix families remain outside the robust interface.';
    info.jfiArticle='run_qstab_jfi: gain thresholds, new cubic family, thirteen fresh numerical comparisons and a separate public-qstab check; exact rational Python replay is independent.';
    info.jfiPreprint='10.5281/zenodo.25250141; version 2.0; submitted to the Journal of the Franklin Institute';
    info.jfiValidation='Native MATLAB R2024b Update 2, 16 December 2026: complete JFI study passed, all 13 numerical rows, 9 nominal checks, 5 mechanical facets and PNG/PDF/result-ZIP export. Finalization changes this descriptive field and documentation only; see verification/JFI_VALIDATION.md.';
    info.intervalArticle='24 numerical example groups, single-component frequency margins, degree/parity faces, and simple-root motion; optional exact specific certificates.';
    info.resultArchive='qstab_test_results.zip in the package root (beside test_qstab.m), independent of pwd and OutputDir';
    info.assurance='Numerical methods use floating point; raycertificate/radiuscertificate optionally provide exact rational proofs with outward double enclosures';
    info.oneparameterArticle='E1-E7 and additional ray cases; MATLAB numerical/optional Symbolic reports and independent Python exact replay have separate recorded scopes';
    info.externalQuaternionPackagesRequired=false;
    info.customClasses=false;
    info.sourceProvenance='Installed .m SHA-256 inventory is embedded in the MAT report; explicit unavailable-hash fallback';
    info.wrapperPolicy='No private q-aliases or object adapters in public distribution. Separate integration package only.';
    if nargout==0
        fprintf('%s\nVersion %s (%s)\n',info.name,info.version,info.buildDate);
        fprintf('%s\n%s\n',info.nominalScope,info.robustScope);
        fprintf('%s\n',info.assurance);
    end
end
