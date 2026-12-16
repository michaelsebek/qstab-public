function R = check_JFI_R2(mode, toolboxRoot)
%CHECK_JFI_R2 Independent numerical cross-check of JFI revision R2, Sec. 5.
%   R = check_JFI_R2              All 13 searches, plus both examples.
%   R = check_JFI_R2('quick')     Examples and the 20 triangles at 0.79.
%   Q = check_JFI_R2('qstab')     Optional public toolbox regression only.
%   Q = check_JFI_R2('qstab',folder)  folder contains src/+qstab or +qstab.
% No files read from the supplement. No toolbox needed in default/quick mode.
% The original proof certificates use rational arithmetic. The independent
% frequency search here uses double precision and a different separation test.
% Preserve results with save('JFI_R2_check.mat','R') if desired.
if nargin < 1, mode = 'all'; end
mode = validatestring(mode,{'all','quick','qstab'});
R = struct('mode',mode,'runtime',version,'platform',computer, ...
           'started',datestr(now,30),'status','incomplete'); %#ok<DATST,TNOW1>
fprintf('JFI R2 | %s | %s | %s\n',mode,R.runtime,R.platform);
t = tic;
V = [3 5 0 0; 2 0 5 0; 2 0 0 5; 2 -5 -5 -5; 1 0 0 0]/10;
P = cubics();
if strcmp(mode,'qstab')
    if nargin > 1 && ~isempty(toolboxRoot)
        src = char(toolboxRoot);
        if isfolder(fullfile(src,'src','+qstab')), src = fullfile(src,'src'); end
        assert(isfolder(fullfile(src,'+qstab')),'Select a folder containing src/+qstab or +qstab.');
        oldpath = path;
        restore = onCleanup(@() path(oldpath)); %#ok<NASGU>
        addpath(src,'-begin');
    end
    R.qstab = toolboxCheck(V,P);
    if isnan(R.qstab.familyDecision)
        R.status = 'NOMINAL PASS / FAMILY UNRESOLVED';
    else
        R.status = 'PASS';
    end
else
    R.mechanical = mechanicalCheck(V);
    R.cubic = cubicCheck(P);
    R.search = repeatSearches(P,strcmp(mode,'all'));
    R.status = 'PASS';
end
R.elapsedSeconds = toc(t);
fprintf('%s (%s, %.2f s)\n',R.status,mode,R.elapsedSeconds);
end

function X = plant(v,kD,constant)
% Component rows (1,i,j,k), ascending powers in columns.
X = [[constant;2;0;0], v(:)+[kD;0;0;0], [1;0;0;0]];
end

function M = mechanicalCheck(V)
d = V(:,1)+1.5;
prodv = d.*(d+V(:,2));
assert(max(abs(prodv-[414;289;289;204;256]/100)) < 1e-13);
assert(abs(det(V(1:4,:)-V(5,:))+1/16) < 1e-14);
lower = [16/5,1574/125,512/625,4096/625];
for j=1:5
    C = plant(V(j,:),1.5,2);
    assert(all(hurwitz(normCoeffs(C)) >= lower-1e-10));
    assert(abscissa(C) < 0);
end
op = plant(mean(V,1),0,1);
bx = plant([.1 -.5 0 0],1.5,2);
db = hurwitz(normCoeffs(bx));
assert(abs(db(3)+3372/625)<1e-10);
assert(sum(real(roots(fliplr(normCoeffs(op))))>0)==2);
assert(sum(real(roots(fliplr(normCoeffs(bx))))>0)==2);
H = [8 -4 -10 -3 -4];
rr = roots(H); rr = real(rr(abs(imag(rr))<1e-12 & real(rr)>0));
assert(isscalar(rr)); M.kcrit = rr-.2;
M.kbox = (1+sqrt(33))/4-.1;
M.sufficientWindow = [M.kbox-.1,M.kbox];
assert(abs(M.kcrit-1.37386543506055)<2e-13);
assert(abs(M.kbox-1.586140661634507)<1e-12);
step = 1e-5;
for j=1:2
    sgn = 2*j-3;
    M.vertex4(j) = abscissa(plant(V(4,:),M.kcrit+sgn*step,2));
    M.box(j) = abscissa(plant([.1 -.5 0 0],M.kbox+sgn*step,2));
    assert(sgn*M.vertex4(j)<0 && sgn*M.box(j)<0);
end
M.scaledMinima = gainCheck(V);
fprintf('5.1  kcrit = %.13f, kbox = %.13f; 345 coefficients positive\n', ...
    M.kcrit,M.kbox);
end

function mins = gainCheck(V)
% Expand the unsimplified determinant a1*a2*a3-a3^2-a1^2*a4
% for a monic quartic. Homogenize lower-order terms with S^2.
% Code alpha^e by e1+5*e2+...+625*e5. Each row gives the coefficients
% of 10^8 * Delta3/8 in ascending u = kD-1.37. All sums use small integers.
g = round(100*V(:,2:4));
D = [137+round(100*V(:,1)),100*ones(5,1)];
E = D; E(:,1) = E(:,1)+g(:,1);
base = 5.^(0:4);
A = zeros(1+4*base(end),5);
for i=1:5
    for j=1:5
        de = conv(D(i,:),E(j,:));
        low = 1e4*(2*conv(E(i,:),E(j,:))+4*conv(D(i,:),D(j,:)));
        for k=1:5
            for l=1:5
                a2 = conv(D(k,:),D(l,:));
                a2(1) = a2(1)+g(k,:)*g(l,:).'+4e4;
                row = 1+sum(base([i j k l]));
                A(row,:) = A(row,:)+conv(de,a2)-[low 0 0];
            end
        end
    end
end
v4 = 1+4*base(4);
t = [157 100]; t2 = conv(t,t);
exception = conv(t2,t2)-[50*conv(t2,t) 0]-[12500*t2 0 0] ...
            -[375000*t 0 0 0]-[5e7 0 0 0 0];
assert(isequal(A(v4,:),exception),'Vertex 4 disagrees with H/8.');
A(v4,:) = 0;
A = A(any(A,2),:);
assert(isequal(size(A),[69 5]) && all(A(:)>0));
mins = min(A,[],1);
assert(isequal(mins,[4753854 682609200 1096540000 588000000 100000000]), ...
    'Gain minima disagree with Sec. 5.1.');
end

function L = left(x)
a=x(1); b=x(2); c=x(3); d=x(4);
L = [a -b -c -d; b a -d c; c d a -b; d -c b a];
end

function P = cubics()
% Construct the ordered products (s+f)(s+c)(s+h) directly.
f = [1;1;0;0]; h = [3;0;0;1]; unit = [1;0;0;0];
U = [1 1 1;1 -1 -1;-1 1 -1;-1 -1 1];
P = zeros(4,4,6);
for j=1:4
    c = [2;3*U(j,:).'];
    P(:,:,j) = [left(f)*left(c)*h, left(f)*(c+h)+left(c)*h, f+c+h, unit];
end
P(:,:,5) = P(:,:,1); P(4,1,5)=P(4,1,5)+.2; P(3,2,5)=P(3,2,5)+.2;
P(:,:,6) = P(:,:,1); P(3,3,6)=P(3,3,6)+2;
end

function Q = shift(P,s)
% q(z) = p(z-s), using direct coefficient translation.
T = [1 0 0 0; -s 1 0 0; s^2 -2*s 1 0; -s^3 3*s^2 -3*s 1];
Q = P;
for j=1:size(P,3), Q(:,:,j) = P(:,:,j)*T; end
end

function n = normCoeffs(P)
n = zeros(1,2*size(P,2)-1);
for j=1:4, n = n+conv(P(j,:),P(j,:)); end
end

function v = hurwitz(n)
a = fliplr(n);
d = numel(a)-1;
K = 2*(1:d)-(1:d).'+1; mask = K>=1 & K<=d+1;
H = zeros(d); H(mask) = a(K(mask));
v = zeros(1,d);
for k=1:d, v(k) = det(H(1:k,1:k)); end
end

function a = abscissa(P)
% Independent real block companion, monic inputs only.
n = size(P,2)-1;
assert(isequal(P(:,end),[1;0;0;0]));
A = diag(ones(4*n-4,1),4);
for j=1:n
    A(end-3:end,4*j-3:4*j) = -left(P(:,j));
end
a = max(real(eig(A)));
b = max(real(roots(fliplr(normCoeffs(P)))));
assert(abs(a-b)<1e-7,'Companion and scalar norm disagree.');
end

function C = cubicCheck(P)
F = reshape(P,16,6);
C.minor = det(F([1:4 11],2:6)-F([1:4 11],1));
assert(abs(C.minor-3456)<1e-8);
ref = conv(conv([2 2 1],[31 4 1]),[10 6 1]);
for j=1:4, assert(isequal(normCoeffs(P(:,:,j)),ref)); end
Q = shift(P,.75);
dots = [9 36 -16 4]*reshape(Q(:,1,:),4,6);
assert(max(abs(dots-[8245/64*ones(1,4) 42249/320 7093/64]))<1e-10);
z = .5i;
Y = reshape(Q,4,4,6);
B = zeros(4,6);
for j=1:6, B(:,j)=Y(:,:,j)*[1;z;z^2;z^3]; end
G = B.'*B; % Complex bilinear products. No conjugation.
vals = [G(1,1) G(1,2) G(3,6)];
w = [918817;1535537;2207790];
C.residual = abs(vals*w)/sum(w);
assert(C.residual<1e-11 && all(abs(vals)>1));
alpha = [0;1;2;2;0;5]/10;
X = reshape(F*alpha,4,4);
W = shift(X,.79);
d = hurwitz(normCoeffs(W));
C.delta5 = d(5);
C.abscissa = abscissa(X);
C.shifted = abscissa(W);
assert(-43408<d(5) && d(5)<-43407);
assert(C.abscissa>-.79 && C.abscissa<-.75 && abs(C.shifted-C.abscissa-.79)<1e-9);
fprintf('5.2  alpha=[0 1 2 2 0 5]/10: Delta5 = %.8f, max Re = %.10f\n', ...
    C.delta5,C.abscissa);
end

function T = toolboxCheck(V,P)
% Resolve the four public calls explicitly. No private class or solver.
calls = {'qstab.about','qstab.normpoly','qstab.isstable','qstab.zeroexclude'};
for j=1:numel(calls)
    loc = which(calls{j});
    assert(~isempty(loc),'Cannot resolve %s. Specify the public toolbox folder.',calls{j});
    if j==1, T.folder = fileparts(loc); end
    assert(strcmpi(fileparts(loc),T.folder),'Mixed qstab installations.');
end
info = qstab.about();
T.version = info.version;
T.citedVersion = strcmp(T.version,'0.18.0');
fprintf('qstab %s | %s\n',T.version,T.folder);
if ~T.citedVersion
    fprintf('Comparison only. R2 cites public 0.18.0 for the fixed-gain example.\n');
end
F = cell(1,5);
for j=1:5
    F{j} = nominal(plant(V(j,:),1.5,2),1);
end
nominal(plant(mean(V,1),0,1),0);
nominal(plant([.1 -.5 0 0],1.5,2),0);
X = reshape(reshape(P,16,6)*[0;1;2;2;0;5]/10,4,4);
nominal(shift(X,.75),1);
nominal(shift(X,.79),0);
T.nominalChecks = 9;
fprintf('qstab.normpoly and qstab.isstable: %d members passed.\n',T.nominalChecks);
% A separate sufficient numerical family test. No cell count prescribed.
[tf,rep] = qstab.zeroexclude(F,'Variable','s','Reduction','four-generator', ...
    'MaxCells',25000,'MaxTime',60);
T.familyDecision = tf;
T.familyStatus = rep.status;
T.message = rep.message;
T.processedCells = rep.processedCells;
T.processedFacets = rep.reduction.processedSubfamilies;
fprintf('Fixed gain 1.5: %s (%d/5 facets, %d cells).\n', ...
    rep.status,T.processedFacets,T.processedCells);
assert(rep.reduction.totalSubfamilies==5 && (isnan(tf) || ...
    (tf==1 && T.processedFacets==5)), 'Unexpected family decision: %s',rep.status);
if isnan(tf), fprintf('Undecided by qstab: %s\n',rep.message); end
end

function p = nominal(X,expected)
p = struct('a',X(1,:),'b',X(2,:),'c',X(3,:),'d',X(4,:));
n = qstab.normpoly(p);
assert(max(abs(n(:).'-normCoeffs(X)))<1e-9,'Norm polynomial mismatch.');
[tf,report] = qstab.isstable(p,'Variable','s');
assert(tf==expected && (abscissa(X)<0)==expected, ...
    'Nominal test expected %d, qstab status %s.',expected,report.status);
end

function S = repeatSearches(P,allRates)
% Each row is a target, never an input to a subdivision decision.
% columns: final cells, splits, attempted, accepted, processed controls,
%          final expansions, max parameter depth, splits above zero
targets = [ ...
       1    0    25   13    525    273  0    0
      15    0   333  174   3330   1740  0    0
      65   64  1611  550  33831  11550  9   64
     144  129  3243 1111  32430  11110  5  129
     105  104  2665  917  55965  19257  9  104
     184  169  4119 1389  41190  13890  5  169
     205  204  5028 1593 105588  33453 12  203
     218  203  4950 1649  49500  16490  8  197
     365  364  8787 2764 184527  58044 13  363
     290  275  6590 2140  65900  21400  8  269
    1008 1007 24571 7898 515991 165858 19 1002
     426  411  9945 3243  99450  32430 11  390
     130  110  3148 1005  18888   6030  9   99];
rates = [0 1/4 1/2 5/8 7/10 3/4 79/100];
S.fields = {'finalCells','splits','attempts','accepted','controls', ...
    'expansions','maxDepth','splitsAboveZero'};
S.counts = zeros(0,8); S.sigma = []; S.generators = []; S.angleMargins = [];
S.savings = [];
map = bernsteinMaps(8);
if allRates, cases = 1:13; else, cases = 13; end
fprintf('sigma   size   cells   attempts   controls   expansions\n');
for r=cases
    s = rates(ceil(r/2));
    Q = shift(P,s);
    A = reshape(Q(:,1,:),4,6);
    h = [9;36;-16;4];
    if s==0, h=sum(A,2); end
    assert(all(h.'*A>0),'Zero-frequency endpoint not separated.');
    for j=1:6
        X = Q(:,:,j);
        assert(isequal(X(:,4),[1;0;0;0]) && all(sum(X(:,1:3).^2,1)<29^2));
        assert(all(hurwitz(normCoeffs(X))>0),'Vertex failed the reference test.');
    end
    n = 4+2*mod(r,2); depth = 7;
    if r==13, n=3; depth=8; end
    [counts,margin] = subdivide(Q,n,depth,map);
    fprintf('%5.3f    %d    %5d   %8d   %8d   %10d\n',s,n,counts([1 3 5 6]));
    assert(isequal(counts,targets(r,:)), ...
        'Counts differ for sigma=%.4g, n=%d. Obtained %s, expected %s.', ...
        s,n,mat2str(counts),mat2str(targets(r,:)));
    S.counts(end+1,:) = counts;
    S.sigma(end+1) = s;
    S.generators(end+1) = n;
    S.angleMargins(end+1) = margin;
end
if allRates
    S.savings = 100*(1-S.counts(2:2:12,5)./S.counts(1:2:11,5));
    assert(isequal(round(S.savings(2:6)).',[4 26 53 64 81]));
    S.expansionSaving75 = 100*(1-S.counts(12,6)/S.counts(11,6));
    assert(round(S.expansionSaving75)==80);
    fprintf('Control savings (%%), sigma=0.25, 0.5, 0.625, 0.7, 0.75:');
    fprintf(' %.3f',S.savings(2:end)); fprintf('\n');
end
fprintf('Minimum angular decision margin %.3g rad (double precision).\n', ...
    min(S.angleMargins));
end

function B = bernsteinMaps(depth)
% Bernstein coefficient j of x^k on [a,b] is the mean product of k
% entries drawn without replacement from 6-j copies of a and j copies of b.
% Maps use a binary heap: node 1 is [0,30], nodes 2r and 2r+1 its children.
B = complex(zeros(7,7,2^(depth+1)-1));
for level=0:depth
    m = 2^level;
    for cellNo=0:m-1
        a = 30*cellNo/m; b = 30*(cellNo+1)/m;
        p = ones(7,1);
        for k=1:6
            x = a+(b-a)*((0:6).'>=k);
            p = [p zeros(7,1)]+[zeros(7,1) x.*p];
        end
        p = p./[1 6 15 20 15 6 1];
        Z = complex(p.*[1 0 -1 0 1 0 -1],p.*[0 1 0 -1 0 1 0]);
        if cellNo==0
            % On intervals meeting 0, replace Im B(i*w) by Im B(i*w)/w.
            Z(:,[2 4 6]) = 1i*p(:,[1 3 5]).*[1 -1 1];
        end
        B(:,:,m+cellNo) = Z;
    end
end
end

function [stats,closest] = subdivide(Q,n,maxFreq,map)
% No reference files. Recompute the complete depth-first search, including
% discarded intervals. A finite set of nonzero complex control points is
% strictly separable from 0 iff its largest circular angular gap exceeds pi.
faces = nchoosek(1:6,n);
edges = nchoosek(1:n,2);
pairs = [edges; (1:n).' (1:n).'];
nc = size(pairs,1);
% Flatten the Gram matrix of component columns to form all products B_ij.
% Sum entries at the same power by grouping the 16 pairs of exponents.
I = reshape(1:4*n,4,n);
u = repmat((1:4).',4,1); v = ceil((1:16).'/4);
idx = I(u,pairs(:,1)) + (I(v,pairs(:,2))-1)*(4*n);
group = double((0:6).' == (u+v-2).');
% All input shifts have denominators dividing 8*10^6. Integer scaling makes
% midpoint ties reproducible. It scales every B_ij by the same positive factor.
base = reshape(Q,16,6)*8e6;
assert(max(abs(base(:)-round(base(:))))<1e-6);
base = round(base);
stack = zeros(16,n,26); levels = zeros(1,26);
nf = 0; splits = 0; attempts = 0; accepted = 0; deepest = 0; above = 0;
closest = Inf;
for face=1:size(faces,1)
    top = 1; stack(:,:,1) = base(:,faces(face,:)); levels(1)=0;
    while top>0
        X = stack(:,:,top); dep = levels(top); top = top-1;
        deepest = max(deepest,dep);
        E = reshape(X,4,4*n);
        gram = E.'*E;
        ctrl = group*gram(idx);
        pending = zeros(1,maxFreq+2); pending(1)=1;
        count = 1; kept = 0; failed = false;
        while count>0
            node = pending(count); count = count-1;
            attempts = attempts+1;
            pts = map(:,:,node)*ctrl;
            z = pts(:);
            theta = sort(atan2(imag(z),real(z)));
            test = max(diff([theta;theta(1)+2*pi]))-pi;
            closest = min(closest,abs(test));
            if abs(test)<1e-10 || min(abs(z)) <= 1e-15*max(abs(z))
                error('Unresolved numerical separation at frequency node %d.',node);
            end
            if test>0
                kept = kept+1;
            elseif node>=2^maxFreq
                failed = true;
                above = above+(node>2^maxFreq);
                break
            else
                pending(count+1:count+2) = [2*node+1 2*node];
                count = count+2;
            end
        end
        if failed
            assert(dep<24 && splits<1e5,'Parameter subdivision budget exhausted.');
            splits = splits+1;
            dist = sum((X(:,edges(:,1))-X(:,edges(:,2))).^2,1);
            [~,k] = max(dist);
            i = edges(k,1); j = edges(k,2);
            mid = (X(:,i)+X(:,j))/2;
            stack(:,:,top+1)=X; stack(:,j,top+1)=mid;
            stack(:,:,top+2)=X; stack(:,i,top+2)=mid;
            levels(top+1:top+2)=dep+1; top=top+2;
        else
            nf=nf+1; accepted=accepted+kept;
        end
    end
end
assert(nf==size(faces,1)+splits);
stats = [nf splits attempts accepted nc*attempts nc*accepted deepest above];
end
