function R = run_qstab_jfi(varargin)
%RUN_QSTAB_JFI Reproduce the scalar examples of the JFI polytope preprint.
%   R = RUN_QSTAB_JFI runs the two scalar examples, all 13 subdivision
%   comparisons, and a separate regression using this public qstab package.
%   R = RUN_QSTAB_JFI('all','Plots',true) also exports two numerical figures.
%   R = RUN_QSTAB_JFI('quick') checks the gain calculation, the cubic witness
%   and the 20 triangular subfamilies at decay rate 0.79. It omits the other
%   12 subdivision comparisons and the separate qstab regression.
%   R = RUN_QSTAB_JFI('qstab') runs only the public qstab regression: nine
%   nominal members and all five tetrahedral facets of the mechanical family.
%   C = RUN_QSTAB_JFI('list') prints and returns the mode catalogue. It does
%   not execute a calculation, change the path or create a result folder.
%
%   Name/value options (case-insensitive, complete names):
%     Plots            false  Save PNG/PDF figures from calculated results.
%     Visible          'off'  'on' also keeps the new figure windows open.
%     Verbose          true   Print the captured calculation log and paths.
%     OutputDirectory  ''     Parent of per-run result folders; the default
%                             is <package>/qstab_jfi_results. A relative path
%                             is interpreted relative to this package root.
%   The fixed archive is <package>/qstab_jfi_results.zip, independent of the
%   MATLAB current folder and OutputDirectory. Each raw result folder has a
%   unique run ID. Previous raw results are retained. The fixed ZIP is replaced
%   only after a new archive has been created and read back successfully.
%
%   Outputs
%   R.paper contains the fresh independent MATLAB calculation. In 'all' mode,
%   R.paper.search.counts has 13 rows; its columns, decay rates and generator
%   counts are in .fields, .sigma and .generators. R.reference contains the
%   separately labelled reference values. R.qstab contains the separate
%   public qstab result, including familyDecision and familyStatus.
%
%   R.ok means every requested numerical group passed and the caller's path,
%   current folder and RNG were restored. R.numericalArticleComplete additionally
%   requires 'all', all 13 comparisons and the qstab family result. The success
%   status is NATIVE_MATLAB_JFI_OK for a complete MATLAB run. Selected modes and
%   Octave have distinct statuses. A qstab result NaN remains unresolved.
%
%   Export is separate: inspect R.export.ok, R.export.status and R.files.zip.
%   R.files.zip names an archive made by THIS run; it is empty if archiving
%   fails, even when an older fixed ZIP exists. Calculation failures are saved
%   with their error and available results. MAT, TXT, JSON and CSV are exported.
%   Nonfinite and complex data have explicit tagged representations in JSON;
%   MAT retains the original MATLAB values. Plot failures do not erase results.
%
%   Scope
%   The source is preprint version 2.0, DOI 10.5281/zenodo.25250141, submitted
%   to the Journal of the Franklin Institute. The original check_JFI_R2.m is
%   retained unchanged. Its numerical search reconstructs the operation counts
%   in double precision; it does not read or prove the rational certificates.
%   The qstab regression has its own numerical algorithm and budgets, so its
%   cell count is not compared with Table 1. No Python process is launched.
%   Exact rational proof replay is a separate command documented in
%   docs/jfi_article.md. The matrix-polynomial Theorem 6 is outside this run.
%
%   The launcher temporarily uses this package and MATLAB-root paths, verifies
%   selected source locations, and restores the caller's environment. It does
%   not initialize an internal toolbox, clear classes or edit startup/savepath.
%   Existing figures are retained; only this invocation's hidden figures close.
%
%   Example (start in the extracted qstab_public directory):
%     C = run_qstab_jfi('list');
%     R = run_qstab_jfi('all','Plots',true);
%     R.status
%     R.paper.mechanical.kcrit
%     R.paper.search.counts
%     assert(R.ok && R.export.ok,'Inspect the current result folder.');
%     assert(isfile(R.files.zip),'This run did not create an archive.');
%     fprintf('Results: %s\n',R.files.zip);
%
%   See also qstab_setup, qstab_check_installation, run_qstab_public,
%   qstab.zeroexclude, qstab.robuststable.
%
%   This work was co-funded by the European Union under the project ROBOPROX
%   (reg. no. CZ.02.01.01/00/22_008/0004590).

[mode,o] = localOptions(varargin{:});
if strcmp(mode,'list')
    R = localCatalogue();
    for k=1:numel(R), fprintf('%-7s %s\n',R(k).id,R(k).description); end
    return
end
root = fileparts(mfilename('fullpath'));
[found,a] = fileattrib(root);
if ~found, error('qstab:jfi:Root','Cannot resolve this package directory.'); end
root = a.Name;
oldPath = path; oldFolder = pwd; oldRng = rng;
restore = onCleanup(@()localRestore(oldPath,oldFolder,oldRng));
[~,token] = fileparts(tempname);
runId = [datestr(now,30) '_' token]; %#ok<DATST>
R = localNewReport(root,mode,o,runId);
started = tic;
try
    [P,S] = qstab_public_session(root,@()localExecute(root,mode,o));
    R.toolbox = P.toolbox; R.paper = P.paper; R.qstab = P.qstab;
    R.groups = P.groups; R.sourceManifest = P.sourceManifest;
    R.resolvedFunctions = P.resolvedFunctions; R.console = P.console;
    R.checkerIntegrity = P.checkerIntegrity; R.session = S;
catch ME
    R.executionError = localError(ME);
end
% Restore before checking the postconditions. Keep the final cleanup active
% during graphics and export as well.
localRestore(oldPath,oldFolder,oldRng);
R.environment.pathRestored = strcmp(path,oldPath);
R.environment.folderRestored = strcmp(pwd,oldFolder);
R.environment.rngRestored = isequaln(rng,oldRng);
R.environment.restored = R.environment.pathRestored && ...
    R.environment.folderRestored && R.environment.rngRestored;
requested = [R.groups.requested];
R.ok = any(requested) && all([R.groups(requested).ok]) && ...
    isempty(R.executionError.identifier) && R.environment.restored;
R.numericalArticleComplete = R.ok && strcmp(mode,'all') && ...
    isfield(R.paper,'search') && size(R.paper.search.counts,1)==13;
R.status = localStatus(R);
R.elapsedSeconds = toc(started);
R = localExport(R,root,o);
clear restore
if o.Verbose
    fprintf('\nqstab JFI scalar study: %s\n',R.status);
    fprintf('All numerical article comparisons completed: %d\n',R.numericalArticleComplete);
    fprintf('Exact rational proof replay: %s\n',R.exact.status);
    fprintf('Export: %s\nResults: %s\n',R.export.status,R.outputDirectory);
    if ~isempty(R.files.zip), fprintf('SEND THIS ZIP: %s\n',R.files.zip); end
    if ~isempty(R.executionError.message), fprintf('%s\n',R.executionError.message); end
    for k=1:numel(R.export.errors), fprintf('Export issue: %s\n',R.export.errors{k}); end
end
end

function [mode,o] = localOptions(varargin)
mode = 'all';
if ~isempty(varargin) && localText(varargin{1})
    first = lower(char(varargin{1}));
    if any(strcmp(first,{'all','quick','qstab','list'}))
        mode = first; varargin(1) = [];
    end
end
if strcmp(mode,'list')
    if ~isempty(varargin), error('qstab:jfi:Options','The list command takes no options.'); end
    o = struct(); return
end
p = inputParser; p.FunctionName = 'run_qstab_jfi'; p.PartialMatching = false;
addParameter(p,'Plots',false,@localFlag);
addParameter(p,'Visible','off',@(x)localText(x)&&any(strcmpi(char(x),{'on','off'})));
addParameter(p,'Verbose',true,@localFlag);
addParameter(p,'OutputDirectory','',@(x)localText(x)||isequal(x,''));
parse(p,varargin{:}); o = p.Results;
o.Visible = lower(char(o.Visible)); o.OutputDirectory = char(o.OutputDirectory);
out=o.OutputDirectory;
if ~isempty(out) && ~localAbsolute(out) && ...
        (~isempty(regexp(out,'^[A-Za-z]:','once')) || (ispc && out(1)=='\'))
    error('qstab:jfi:OutputDirectory','Use an absolute drive/UNC path or a relative directory.');
end
end

function C = localCatalogue()
C = struct('id',{'all','quick','qstab'},'description',{ ...
    'Gain and cubic checks, all 13 comparison runs, and public qstab regression.', ...
    'Gain and cubic checks plus 20 triangles at decay rate 0.79; no qstab regression.', ...
    'Public qstab: nine nominal members and five complete mechanical facets.'});
end

function R = localNewReport(root,mode,o,runId)
G = localGroups(mode);
R = struct('schema','qstab.jfi-report.1','mode',mode,'runId',runId, ...
    'packageRoot',root,'options',o,'status','RUNNING','ok',false, ...
    'numericalArticleComplete',false,'elapsedSeconds',0, ...
    'toolbox',struct(),'paper',struct(),'qstab',struct(),'groups',G, ...
    'reference',localReference(),'sourceManifest',struct(), ...
    'resolvedFunctions',struct([]),'checkerIntegrity',struct(), ...
    'session',struct(),'console','','executionError',localError([]), ...
    'environment',struct('runtime',version,'platform',computer, ...
        'isOctave',exist('OCTAVE_VERSION','builtin')~=0, ...
        'pathRestored',false,'folderRestored',false,'rngRestored',false,'restored',false), ...
    'exact',struct('executed',false,'status','NOT_RUN_BY_MATLAB', ...
        'instructions','docs/jfi_article.md', ...
        'note','The separate Python replay verifies exact rational certificates.'), ...
    'assurance',['Fresh double-precision checks and public qstab decisions. ' ...
        'Reference values, exact certificate replay and matrix-polynomial results are separate.'], ...
    'graphics',struct('requested',o.Plots,'executed',false,'ok',true, ...
        'status','NOT_REQUESTED','files',{{}},'message',''), ...
    'outputDirectory','','files',struct('mat','','json','','text','','console','', ...
        'computedCounts','','referenceCounts','','values','','zip','', ...
        'requestedZip',fullfile(root,'qstab_jfi_results.zip')), ...
    'export',struct('ok',false,'status','NOT_STARTED','errors',{{}}));
end

function G = localGroups(mode)
G = repmat(struct('id','','requested',false,'executed',false,'ok',false, ...
    'status','NOT_REQUESTED','seconds',0,'message','','error',localError([])),1,2);
G(1).id = 'paper'; G(1).requested = ~strcmp(mode,'qstab');
G(2).id = 'qstab'; G(2).requested = ~strcmp(mode,'quick');
for k=find([G.requested]), G(k).status = 'NOT_EXECUTED'; end
end

function P = localExecute(root,mode,o)
checkerDir = fullfile(root,'reproducibility','qb03_jfi','matlab');
addpath(checkerDir,'-begin');
names = {'check_JFI_R2','qstab.about','qstab.normpoly','qstab.isstable','qstab.zeroexclude'};
expected = {fullfile(checkerDir,'check_JFI_R2.m'), ...
    fullfile(root,'src','+qstab','about.m'),fullfile(root,'src','+qstab','normpoly.m'), ...
    fullfile(root,'src','+qstab','isstable.m'),fullfile(root,'src','+qstab','zeroexclude.m')};
resolved = struct('name',{},'expected',{},'selected',{},'ok',{});
for k=1:numel(names)
    selected = which(names{k});
    ok = localSamePath(selected,expected{k});
    resolved(end+1) = struct('name',names{k},'expected',expected{k}, ...
        'selected',selected,'ok',ok); %#ok<AGROW>
    if ~ok
        error('qstab:jfi:SourceResolution','Unexpected source for %s. Expected %s; selected %s.', ...
            names{k},expected{k},selected);
    end
end
M = qstab_source_manifest(root);
rel = 'reproducibility/qb03_jfi/matlab/check_JFI_R2.m';
wanted = '336c4c20bb90d5c41d0ca002ab1c9b19c6010cab266e434d961b9d51c7400297';
integrity = struct('relativePath',rel,'expectedSha256',wanted, ...
    'observedSha256','','status','HASH_UNAVAILABLE');
j = find(strcmp({M.sources.path},rel),1);
if ~isempty(j) && ~isempty(M.sources(j).sha256)
    integrity.observedSha256 = M.sources(j).sha256;
    if ~strcmp(integrity.observedSha256,wanted)
        error('qstab:jfi:CheckerChanged','The original JFI numerical checker has changed: %s.',rel);
    end
    integrity.status = 'MATCHED_ORIGINAL';
end
P = struct('toolbox',qstab.about(),'paper',struct(),'qstab',struct(), ...
    'groups',localGroups(mode),'sourceManifest',M,'resolvedFunctions',resolved, ...
    'checkerIntegrity',integrity,'console','');
for k=find([P.groups.requested])
    if k==1
        if strcmp(mode,'quick'), checkMode='quick'; else, checkMode='all'; end
    else
        checkMode='qstab';
    end
    t = tic;
    log = evalc('[out,problem] = localTryChecker(checkMode,root);');
    P.console = [P.console log]; %#ok<AGROW>
    g = P.groups(k); g.executed=true; g.seconds=toc(t);
    if isempty(problem.identifier)
        if k==1
            P.paper=out; g.ok=strcmp(out.status,'PASS');
        else
            P.qstab=out.qstab;
            g.ok=strcmp(out.status,'PASS') && out.qstab.familyDecision==1 && ...
                out.qstab.processedFacets==5 && out.qstab.nominalChecks==9;
        end
        if g.ok
            g.status='PASSED';
        elseif k==2 && isnan(out.qstab.familyDecision)
            g.status='UNRESOLVED'; g.message=out.qstab.message;
        else
            g.status='FAILED'; g.message=out.status;
        end
    else
        g.status='ERROR'; g.error=problem; g.message=problem.message;
    end
    P.groups(k)=g;
    if o.Verbose
        fprintf('%s',log);
        if ~isempty(g.message), fprintf('%s: %s\n',g.id,g.message); end
    end
end
end

function [out,problem] = localTryChecker(mode,root)
out=struct(); problem=localError([]);
try
    out=check_JFI_R2(mode,root);
catch ME
    problem=localError(ME);
end
end

function s = localStatus(R)
if R.ok
    if R.environment.isOctave, prefix='OCTAVE'; else, prefix='NATIVE_MATLAB'; end
    if R.numericalArticleComplete, s=[prefix '_JFI_OK'];
    else, s=[prefix '_JFI_SELECTED_OK']; end
elseif ~isempty(R.executionError.identifier)
    s='JFI_PREFLIGHT_OR_EXECUTION_FAILED';
elseif ~R.environment.restored
    s='JFI_ENVIRONMENT_RESTORATION_FAILED';
elseif any(strcmp({R.groups.status},'UNRESOLVED')) && ...
        ~any(ismember({R.groups.status},{'FAILED','ERROR'}))
    s='JFI_NUMERICAL_UNRESOLVED';
else
    s='JFI_CHECKS_FAILED';
end
end

function T = localReference()
T = struct('role','REFERENCE_ONLY_NOT_COMPUTED_RESULTS', ...
    'title','Sharp Face Theorems for Robust Stability of Quaternionic Polynomials and Polynomial Matrices', ...
    'preprintVersion','2.0','doi','10.5281/zenodo.25250141', ...
    'origin','Section 5, Table 1 and the accompanying 13-run computational supplement', ...
    'historicalSoftwareVersion','0.18.0','historicalSoftwareDOI','10.5281/zenodo.24086085', ...
    'fields',{{'finalCells','splits','attempts','accepted','controls','expansions','maxDepth','splitsAboveZero'}}, ...
    'sigma',[0 0 1/4 1/4 1/2 1/2 5/8 5/8 7/10 7/10 3/4 3/4 79/100], ...
    'generators',[6 4 6 4 6 4 6 4 6 4 6 4 3], ...
    'counts',[1 0 25 13 525 273 0 0;15 0 333 174 3330 1740 0 0; ...
        65 64 1611 550 33831 11550 9 64;144 129 3243 1111 32430 11110 5 129; ...
        105 104 2665 917 55965 19257 9 104;184 169 4119 1389 41190 13890 5 169; ...
        205 204 5028 1593 105588 33453 12 203;218 203 4950 1649 49500 16490 8 197; ...
        365 364 8787 2764 184527 58044 13 363;290 275 6590 2140 65900 21400 8 269; ...
        1008 1007 24571 7898 515991 165858 19 1002;426 411 9945 3243 99450 32430 11 390; ...
        130 110 3148 1005 18888 6030 9 99], ...
    'kcrit',1.37386543506055,'kbox',1.586140661634507, ...
    'scaledGainMinima',[4753854 682609200 1096540000 588000000 100000000]);
end

function R = localExport(R,root,o)
parent=char(o.OutputDirectory);
if isempty(parent), parent=fullfile(root,'qstab_jfi_results');
elseif ~localAbsolute(parent)
    parent=fullfile(root,parent);
end
R.outputDirectory=fullfile(parent,R.runId);
try
    [ok,message]=mkdir(R.outputDirectory);
    if ~ok, error('qstab:jfi:Export','Cannot create result directory: %s',message); end
    [ok,a]=fileattrib(R.outputDirectory);
    if ~ok, error('qstab:jfi:Export','Cannot resolve the result directory.'); end
    R.outputDirectory=a.Name;
    files={'mat','report.mat';'json','report.json';'text','report.txt';'console','console.txt'; ...
        'computedCounts','computed_counts.csv';'referenceCounts','reference_counts.csv';'values','values.csv'};
    for k=1:size(files,1), R.files.(files{k,1})=fullfile(R.outputDirectory,files{k,2}); end
    if o.Plots, R=localPlots(R,o); end
    localCountsCSV(R.files.referenceCounts,R.reference,'reference');
    if isfield(R.paper,'search'), computed=R.paper.search;
    else, computed=struct('fields',{R.reference.fields},'sigma',[],'generators',[],'counts',zeros(0,8)); end
    localCountsCSV(R.files.computedCounts,computed,'computed');
    localValuesCSV(R);
    localWriteText(R.files.console,R.console);
    R.export.ok=R.graphics.ok;
    if R.export.ok, R.export.status='EXPORTED_SAVED_JFI_RESULTS';
    else, R.export.status='EXPORTED_WITH_GRAPHICS_ISSUES'; R.export.errors{end+1}=R.graphics.message; end
    R.files.zip=R.files.requestedZip;
    localSaveReports(R);
    entries=files(:,2).';
    for k=1:numel(R.graphics.files)
        [~,name,ext]=fileparts(R.graphics.files{k}); entries{end+1}=[name ext]; %#ok<AGROW>
    end
    temporaryArchive=[tempname(root) '.zip']; verifyDir=tempname(root);
    cleanup=onCleanup(@()localCleanup(temporaryArchive,verifyDir)); %#ok<NASGU>
    zip(temporaryArchive,entries,R.outputDirectory);
    mkdir(verifyDir); unzip(temporaryArchive,verifyDir);
    unpacked=dir(verifyDir); unpacked=unpacked(~ismember({unpacked.name},{'.','..'}));
    if numel(unpacked)~=numel(entries) || any([unpacked.isdir]) || ...
            ~isequal(sort({unpacked.name}),sort(entries))
        error('qstab:jfi:Archive','The temporary ZIP contains unexpected or missing entries.');
    end
    for k=1:numel(entries)
        if ~isequal(localBytes(fullfile(verifyDir,entries{k})),localBytes(fullfile(R.outputDirectory,entries{k})))
            error('qstab:jfi:Archive','ZIP read-back differs for %s.',entries{k});
        end
    end
    packed=localBytes(temporaryArchive);
    [ok,message]=movefile(temporaryArchive,R.files.zip,'f');
    if ~ok, error('qstab:jfi:Archive','Cannot replace the result ZIP: %s',message); end
    if ~isequal(packed,localBytes(R.files.zip))
        error('qstab:jfi:Archive','The final ZIP differs from the verified temporary archive.');
    end
catch ME
    R.files.zip=''; R.export.ok=false; R.export.status='EXPORT_FAILED';
    R.export.errors{end+1}=[ME.identifier ': ' ME.message];
    % Keep a failure report when some outputs were written successfully.
    try, localSaveReports(R); catch recovery
        R.export.errors{end+1}=['Report recovery: ' recovery.message];
    end
end
end

function R = localPlots(R,o)
if ~isfield(R.paper,'mechanical')
    if strcmp(R.mode,'qstab')
        R.graphics.status='NOT_APPLICABLE_TO_SELECTION';
    else
        R.graphics.ok=false; R.graphics.status='NO_CALCULATED_PAPER_RESULTS';
        R.graphics.message='Requested figures need a successful paper calculation.';
    end
    return
end
R.graphics.executed=true;
try
    M=R.paper.mechanical;
    h=figure('Visible',o.Visible,'Color','w','Units','pixels','Name','JFI derivative-gain thresholds', ...
        'Position',[100 100 840 480]);
    cleanup=onCleanup(@()localCloseHidden(h,o.Visible));
    ax=axes('Parent',h); bar(ax,1:2,[M.kcrit M.kbox],.55); hold(ax,'on');
    plot(ax,[.5 2.5],[1.5 1.5],'k--','LineWidth',1.5);
    set(ax,'XTick',1:2,'XTickLabel',{'Correlated simplex','Independent box'},'FontSize',12);
    ylabel(ax,'Critical derivative gain k_D');
    title(ax,'Strict stability requires k_D above the corresponding threshold');
    legend(ax,{'Calculated threshold','Operating gain k_D=1.5'},'Location','southoutside');
    grid(ax,'on'); ylim(ax,[0 1.8]);
    for k=1:2
        vals=[M.kcrit M.kbox];
        text(ax,k,vals(k)+.035,sprintf('%.9f',vals(k)),'HorizontalAlignment','center');
    end
    R.graphics.files=[R.graphics.files localSaveFigure(h,R.outputDirectory,'jfi_gain_thresholds')];
    clear cleanup
    if isfield(R.paper,'search') && size(R.paper.search.counts,1)==13
        S=R.paper.search;
        h=figure('Visible',o.Visible,'Color','w','Units','pixels','Name','JFI calculated operation counts', ...
            'Position',[120 120 840 480]);
        cleanup=onCleanup(@()localCloseHidden(h,o.Visible));
        ax=axes('Parent',h);
        values=[S.counts(1:2,5).';S.counts(11:12,5).'];
        bar(ax,1:2,values); set(ax,'YScale','log','XTick',1:2, ...
            'XTickLabel',{'sigma=0','sigma=0.75'},'FontSize',12);
        ylabel(ax,'Processed control polynomials (log scale)');
        title(ax,'Fresh double-precision reproduction of Table 1 counts');
        legend(ax,{'Full simplex','15 tetrahedral faces'},'Location','northwest');
        grid(ax,'on');
        R.graphics.files=[R.graphics.files localSaveFigure(h,R.outputDirectory,'jfi_operation_counts')];
        clear cleanup
    end
    R.graphics.status='EXPORTED';
catch ME
    R.graphics.ok=false; R.graphics.status='ERROR'; R.graphics.message=[ME.identifier ': ' ME.message];
end
end

function files = localSaveFigure(h,folder,name)
position=get(h,'Position'); inches=position(3:4)/96;
set(h,'PaperUnits','inches','PaperSize',inches,'PaperPosition',[0 0 inches]);
drawnow;
png=fullfile(folder,[name '.png']); pdf=fullfile(folder,[name '.pdf']);
print(h,png,'-dpng','-r160'); print(h,pdf,'-dpdf','-painters');
files={png,pdf};
end

function localSaveReports(R)
if isempty(R.files.mat), return; end
save(R.files.mat,'R','-v7');
fid=fopen(R.files.text,'w','n','UTF-8');
if fid<0, error('qstab:jfi:Write','Cannot write %s.',R.files.text); end
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'qstab JFI scalar study\nStatus: %s\nMode: %s\nRun: %s\n',R.status,R.mode,R.runId);
if isfield(R.toolbox,'version'), fprintf(fid,'qstab version: %s\n',R.toolbox.version); end
fprintf(fid,'Runtime: %s | %s\nNumerical checks OK: %d\nAll numerical article checks: %d\n', ...
    R.environment.runtime,R.environment.platform,R.ok,R.numericalArticleComplete);
fprintf(fid,'Path/folder/RNG restored: %d/%d/%d\n',R.environment.pathRestored, ...
    R.environment.folderRestored,R.environment.rngRestored);
fprintf(fid,'Preprint: https://doi.org/%s\n%s\nExact replay: %s\n\n', ...
    R.reference.doi,R.assurance,R.exact.status);
for k=1:numel(R.groups)
    g=R.groups(k); fprintf(fid,'%s: %s (%.3f s)\n',g.id,g.status,g.seconds);
    if ~isempty(g.message), fprintf(fid,'  %s\n',g.message); end
end
if isfield(R.paper,'mechanical')
    fprintf(fid,'\nCalculated kcrit: %.15g\nCalculated kbox: %.15g\n', ...
        R.paper.mechanical.kcrit,R.paper.mechanical.kbox);
    fprintf(fid,'Calculated scaled gain minima: %s\n',mat2str(R.paper.mechanical.scaledMinima));
end
if isfield(R.paper,'cubic')
    fprintf(fid,'Cubic witness: Delta5 %.15g; spectral abscissa %.15g\n', ...
        R.paper.cubic.delta5,R.paper.cubic.abscissa);
end
if isfield(R.paper,'search')
    fprintf(fid,'Fresh comparison rows: %d\n',size(R.paper.search.counts,1));
end
if isfield(R.qstab,'familyStatus')
    fprintf(fid,'qstab mechanical family: %s; decision %g; %d/5 facets\n', ...
        R.qstab.familyStatus,R.qstab.familyDecision,R.qstab.processedFacets);
end
if ~isempty(R.executionError.identifier)
    fprintf(fid,'\nError %s: %s\n',R.executionError.identifier,R.executionError.message);
end
fprintf(fid,'\nExport: %s\nDirectory: %s\nCurrent-run ZIP: %s\n', ...
    R.export.status,R.outputDirectory,R.files.zip);
for k=1:numel(R.export.errors), fprintf(fid,'Export issue: %s\n',R.export.errors{k}); end
clear cleanup
localWriteText(R.files.json,[jsonencode(localJSON(R)) sprintf('\n')]);
end

function localCountsCSV(filename,S,role)
fid=fopen(filename,'w');
if fid<0, error('qstab:jfi:Write','Cannot write %s.',filename); end
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'role,sigma,generators');
for k=1:numel(S.fields), fprintf(fid,',%s',S.fields{k}); end
fprintf(fid,'\n');
for k=1:size(S.counts,1)
    fprintf(fid,'%s,%.17g,%d',role,S.sigma(k),S.generators(k));
    fprintf(fid,',%.17g',S.counts(k,:)); fprintf(fid,'\n');
end
end

function localValuesCSV(R)
fid=fopen(R.files.values,'w');
if fid<0, error('qstab:jfi:Write','Cannot write %s.',R.files.values); end
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'name,computed,reference,scope\n');
if isfield(R.paper,'mechanical')
    M=R.paper.mechanical;
    fprintf(fid,'kcrit,%.17g,%.17g,mechanical_simplex\n',M.kcrit,R.reference.kcrit);
    fprintf(fid,'kbox,%.17g,%.17g,independent_box\n',M.kbox,R.reference.kbox);
    for k=1:5
        fprintf(fid,'scaled_gain_minimum_u%d,%.17g,%.17g,69_monomials\n', ...
            k-1,M.scaledMinima(k),R.reference.scaledGainMinima(k));
    end
end
if isfield(R.paper,'cubic')
    fprintf(fid,'witness_spectral_abscissa,%.17g,,one_member_not_global_maximum\n',R.paper.cubic.abscissa);
    fprintf(fid,'witness_delta5_at_sigma_0_79,%.17g,,one_member\n',R.paper.cubic.delta5);
end
end

function out = localJSON(x)
% Preserve JSON-inexpressible numerical values with explicit tagged data.
if isnumeric(x)
    if ~isreal(x)
        out=struct('encoding','complex','matlabClass',class(x),'size',size(x), ...
            'real',localJSON(real(x)),'imaginary',localJSON(imag(x)));
    elseif any(isnan(x(:)) | isinf(x(:)))
        values=num2cell(x(:).');
        for k=1:numel(values)
            if isnan(values{k}), values{k}='NaN';
            elseif values{k}==Inf, values{k}='+Inf';
            elseif values{k}==-Inf, values{k}='-Inf'; end
        end
        out=struct('encoding','nonfinite-column-major','matlabClass',class(x), ...
            'size',size(x),'values',{values});
    else, out=x; end
elseif isstruct(x)
    out=x; names=fieldnames(x);
    for j=1:numel(x)
        for k=1:numel(names), out(j).(names{k})=localJSON(x(j).(names{k})); end
    end
elseif iscell(x)
    out=cell(size(x)); for k=1:numel(x), out{k}=localJSON(x{k}); end
elseif ischar(x)||isstring(x)||islogical(x)
    out=x;
else
    error('qstab:jfi:JSONType','Cannot export a value of class %s.',class(x));
end
end

function localWriteText(filename,text)
fid=fopen(filename,'w','n','UTF-8');
if fid<0, error('qstab:jfi:Write','Cannot write %s.',filename); end
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',text);
end

function bytes = localBytes(filename)
fid=fopen(filename,'rb');
if fid<0, error('qstab:jfi:Read','Cannot read %s.',filename); end
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
bytes=fread(fid,Inf,'*uint8');
end

function e = localError(ME)
e=struct('identifier','','message','','stack',struct([]));
if ~isempty(ME), e.identifier=ME.identifier; e.message=ME.message; e.stack=ME.stack; end
end

function localCleanup(archive,folder)
if exist(archive,'file')==2, delete(archive); end
if exist(folder,'dir')==7, rmdir(folder,'s'); end
end

function localCloseHidden(h,visible)
if strcmp(visible,'off') && isgraphics(h), close(h); end
end

function localRestore(oldPath,oldFolder,oldRng)
path(oldPath); cd(oldFolder); rng(oldRng);
end

function tf = localAbsolute(p)
if ispc
    tf=~isempty(regexp(p,'^[A-Za-z]:[\\/]','once')) || ...
        (numel(p)>1 && ((p(1)=='\'&&p(2)=='\')||(p(1)=='/'&&p(2)=='/')));
else, tf=~isempty(p)&&p(1)=='/'; end
end

function tf = localSamePath(a,b)
a=strrep(a,'\','/'); b=strrep(b,'\','/');
if ispc, tf=strcmpi(a,b); else, tf=strcmp(a,b); end
end

function tf = localText(x)
tf=(ischar(x)&&isrow(x)) || (isstring(x)&&isscalar(x)&&~ismissing(x));
end

function tf = localFlag(x)
tf=islogical(x)&&isscalar(x);
end
