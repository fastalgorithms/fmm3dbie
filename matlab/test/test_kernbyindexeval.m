% Test byindex.kernbyindexeval against surferkernevalmat.

run ../startup.m

rng(42);

%% Now run the tests

test_two_surfer_helmholtz();
test_mixed_opdims();
test_extra_targ_field();
test_two_surfer_oversampled_decomposition();
test_target_groups();
test_chunker_targets();
test_flamfuns_options();
test_flamfuns_kernel_vector();
test_flam_ifmm_oversampled();


function test_two_surfer_helmholtz()
% Two surfers, Helmholtz: kernbyindexeval matches surferkernevalmat.

eps = 1e-8;  tol = 1e-9;

zk = 1.3 + 0.1i;
S1 = geometries.sphere(2, 2, [0;0;0], 3, 1);
S2 = geometries.sphere(2, 2, [6;0;0], 3, 1);
kern = [kernel3d('h', 's', zk), kernel3d('h', 'd', zk)];

ntarg = 40;
targs.r = [3*(2*rand(3,ntarg/2)-1), [6;0;0] + 3*(2*rand(3,ntarg/2)-1)];
i = sort(randperm(ntarg,           15)).';
j = sort(randperm(S1.npts+S2.npts, 25)).';

check_eval('two-surfer Helmholtz', i, j, [S1,S2], kern, targs, eps, tol);

end


function test_mixed_opdims()
% Source surfers with opdims [3 1] and [3 3]: kernbyindexeval matches
% the smooth rule.

tol = 1e-12;

S1 = geometries.sphere(1, 2, [0;0;0], 3, 1);
S2 = geometries.sphere(1, 2, [3;0;0], 3, 1);
kern = [grad(kernel3d('l', 's')), kernel3d('stok', 'd')];

ntarg = 30;
targs.r = [1.5; 0; 0] + 3*(rand(3, ntarg) - 0.5);

w1 = S1.wts(:).';
w2 = repelem(S2.wts(:).', 1, 3);
Aref = [kern(1).eval(S1, targs).*w1, kern(2).eval(S2, targs).*w2];

i = randi(3*ntarg, 40, 1);
j = randi(S1.npts + 3*S2.npts, 40, 1);
err = norm(byindex.kernbyindexeval(i, j, [S1, S2], kern, targs) - Aref(i,j), 'fro') ...
    / norm(Aref(i,j), 'fro');
assert(err < tol, 'mixed opdims: %.2e', err);

scale = sqrt([w1,w2]);
ref = Aref(i,j)./reshape(scale(j),1,[]);
A = byindex.kernbyindexeval(i,j,[S1,S2],kern,targs,[],struct('l2scale',true));
err = norm(A-ref,'fro')/norm(ref,'fro');
assert(err < tol, 'L2-scaled mixed opdims: %.2e', err);

end


function test_extra_targ_field()
% Kernel declaring a target field beyond the geometry: the targets carry
% mean_curv as an ntarg x 1 column, which must be sliced by point index.

eps = 1e-8;  tol = 1e-9;

S    = geometries.ellipsoid([1,1,1.2], [2,2,2], [], 4);
kern = kernel3d('bel', 'rlb');

ntarg = 60;
th = acos(2*rand(1,ntarg)-1);  ph = 2*pi*rand(1,ntarg);
targs = [];
targs.r = (2 + rand(1,ntarg)) .* [sin(th).*cos(ph); sin(th).*sin(ph); cos(th)];
targs.n = [sin(th).*cos(ph); sin(th).*sin(ph); cos(th)];
targs.mean_curv = rand(ntarg,1);

i = randi(ntarg, 40, 1);
j = randi(S.npts, 40, 1);

check_eval('extra targ field', i, j, S, kern, targs, eps, tol);

end


function test_two_surfer_oversampled_decomposition()
% Targets close to the surfaces force oversampling: the smooth rule on the
% oversampled surfers times the interpolation, plus corrections.

eps = 1e-8;  tol = 1e-7;

zk = 1.1;
S1 = geometries.sphere(1, 2, [0;0;0], 3, 1);
S2 = geometries.sphere(1, 2, [3;0;0], 3, 1);
kern = [kernel3d('h', 's', zk), kernel3d('h', 'd', zk)];

ntarg = 40;
th = acos(2*rand(1,ntarg)-1);  ph = 2*pi*rand(1,ntarg);
dirs = [sin(th).*cos(ph); sin(th).*sin(ph); cos(th)];
targs.r = [(1 + 0.05*rand(1,ntarg/2)) .* dirs(:,1:ntarg/2), ...
           [3;0;0] + (1 + 0.05*rand(1,ntarg/2)) .* dirs(:,ntarg/2+1:end)];

[Qc, objover] = surferkernevalmat([S1,S2], kern, targs, eps, struct('corrections', 1));
Afull = surferkernevalmat([S1,S2], kern, targs, eps);
Sover   = [objover{1}{:}];
xinterp = blkdiag(objover{2}{:});
assert(sum([Sover.npts]) > S1.npts + S2.npts, ...
    'expected the targets to force oversampling');

i = sort(randperm(ntarg, 15)).';
j = sort(randperm(S1.npts+S2.npts, 25)).';

Aover = byindex.kernbyindexeval(i, 1:size(xinterp,1), Sover, kern, targs);
Atest = Aover * xinterp(:, j) + Qc(i, j);
err = norm(Atest - Afull(i,j), 'fro') / norm(Afull(i,j), 'fro');
assert(err < tol, 'two-surfer oversampled decomposition: err %.2e > tol %.2e', err, tol);

end


function test_target_groups()
% Surfers as target groups with a 2x2 kernel array with mixed opdims:
% matches the on-surface kernbyindex, which uses the same smooth rule.

S1 = geometries.sphere(1, 2, [0;0;0], 3, 1);
S2 = geometries.sphere(1, 2, [3;0;0], 3, 1);
srfrs = [S1, S2];

kerns(2,2) = kernel3d();
kerns(1,1) = kernel3d('stok', 's');
kerns(1,2) = grad(kernel3d('l', 's'));
kerns(2,1) = kernel3d.zeros([1 3]);
kerns(2,2) = kernel3d('l', 'sp');

n = 3*S1.npts + S2.npts;
i = randi(n, 80, 1);
j = randi(n, 80, 1);

Aref = byindex.kernbyindex(i, j, srfrs, kerns);
err = norm(byindex.kernbyindexeval(i, j, srfrs, kerns, srfrs) - Aref, 'fro') ...
    / norm(Aref, 'fro');
assert(err < 1e-14, 'target groups: %.2e', err);

end


function test_chunker_targets()
% In-plane targets with fields stored as (2, k, nch), as in chunkers, give
% the same entries as (3, nt) targets.

S = geometries.square([2 2], 4);
kerns = {kernel3d('lap2d', 'sp'), kernel3d('flex2d', 'free_plate_bcs', 1.7, 0.3)};

th = 2*pi*(0:19)/20;  x = 1.5*cos(th);  y = 1.5*sin(th);
t3 = struct('r', [x; y; 0*x], 'n', [x; y; 0*x]/1.5, 'd', [-y; x; 0*x], ...
            'd2', [-x; -y; 0*x]);
t2 = struct('r', reshape([x; y], 2, 10, 2), 'n', reshape([x; y]/1.5, 2, 10, 2), ...
            'd', reshape([-y; x], 2, 10, 2), 'd2', reshape([-x; -y], 2, 10, 2));

for k = 1:numel(kerns)
    od = kerns{k}.opdims;
    i = randi(od(1)*20, 30, 1);
    j = randi(od(2)*S.npts, 30, 1);
    A3 = byindex.kernbyindexeval(i, j, S, kerns{k}, t3);
    A2 = byindex.kernbyindexeval(i, j, S, kerns{k}, t2);
    err = norm(A2 - A3, 'fro')/norm(A3, 'fro');
    assert(err < 1e-14, 'chunker targets, %s: %.2e', kerns{k}.type, err);
end

end


function test_flamfuns_options()
% Off-surface ifmm needs precomputed oversampling, even if quadopts asks
% for order vectors. Building its entry functions does not require FLAM.

eps = 1e-6;
S = slicesurfer(geometries.sphere(1,1,[],3,1),1);
K = kernel3d('h','s',1.1);
targs = S.r(:,1:3)+[0.2;0;0];
opts = struct('quadopts',struct('ifreturnovers',false), ...
    'proxyopts',struct('nsrc',24));
funs = byindex.flamfuns(S,K,eps,targs,opts);
A = funs.Afun(1:size(funs.rx,2),1:size(funs.cx,2))*funs.xinterp + funs.Q;
ref = surferkernevalmat(S,K,targs,eps);
err = norm(A-ref,'fro')/norm(ref,'fro');
assert(err < 1e-10, 'off-surface ifmm oversampling output mode: %.2e', err);

% Evaluation scales source densities; explicit target weights also scale rows.
opts.quadopts.l2scale = true;
source_scale = sqrt(S.wts(:)).';
for target = {targs,struct('r',targs,'wts',[0.2;0.5;1.3])}
    t = target{1};
    funs = byindex.flamfuns(S,K,eps,t,opts);
    A = funs.Afun(1:size(funs.rx,2),1:size(funs.cx,2))*funs.xinterp + funs.Q;
    expected = ref./source_scale;
    if isstruct(t), expected = sqrt(t.wts(:)).*expected; end
    err = norm(A-expected,'fro')/norm(expected,'fro');
    assert(err < 1e-10, 'L2-scaled off-surface ifmm: %.2e', err);
end
end


function test_flamfuns_kernel_vector()
% A column vector of source kernels has the same entries and proxies as
% a row vector, including sources with different numbers of components.

eps = 1e-4;
S = slicesurfer(geometries.sphere(1,1,[],3,1),1);
srfrs = [S,S+[3;0;0]];
targs = struct('r',[0,1;0,0;4,5]);
Krow = [kernel3d('l','sg'),kernel3d('stok','s')];
opts = struct('ifoversamp',false,'proxyopts',struct('nsrc',24));
ref = surferkernevalmat(srfrs,Krow,targs,eps,struct('ifoversamp',false));
Prow = [];
for K = {Krow,reshape(Krow,2,1)}
    funs = byindex.flamfuns(srfrs,K{1},eps,targs,opts);
    A = funs.Afun(1:size(funs.rx,2),1:size(funs.cx,2))*funs.xinterp + funs.Q;
    err = norm(A-ref,'fro')/norm(ref,'fro');
    assert(err < 1e-12, 'source kernel vector entries: %.2e', err);
    j = [1,S.npts+1,4*S.npts];
    l = funs.proxy.lvls(:,3);
    P = funs.pxyfun('c',funs.rx,funs.cx,j,[],l,zeros(size(l)));
    if isempty(Prow)
        Prow = P;
    else
        err = norm(P-Prow,'fro')/norm(Prow,'fro');
        assert(err < 1e-12, 'source kernel vector proxies: %.2e', err);
    end
end
end


function test_flam_ifmm_oversampled()
% The off-surface ifmm usage in byindex.flamfuns. Only run if FLAM is on
% the path.

if exist('ifmm', 'file') ~= 2
    fprintf('FLAM not found, skipping test_flam_ifmm_oversampled\n');
    return
end

eps = 1e-4;  tol = 1e-3;

S    = geometries.sphere(1, 2, [0;0;0], 3, 1);
kern = kernel3d('h', 's', 2.0);

ntarg = 300;
th = acos(2*rand(1,ntarg)-1);  ph = 2*pi*rand(1,ntarg);
dirs = [sin(th).*cos(ph); sin(th).*sin(ph); cos(th)];
targs = [];
targs.r = (1.02 + 1.5*rand(1,ntarg)) .* dirs;

funs = byindex.flamfuns(S, kern, eps, targs);
opts_flam = struct('proxybylevel', contains(fileread(which('ifmm')), 'proxybylevel'));
F = ifmm(funs.Afun, funs.rx, funs.cx, funs.occ, eps, funs.pxyfun, opts_flam);

Afull = surferkernevalmat(S, kern, targs, eps);
sig = randn(S.npts, 1);
u   = Afull*sig;
err = norm(ifmm_mv(F, funs.xinterp*sig, funs.Afun) + funs.Q*sig - u)/norm(u);
assert(err < tol, 'ifmm oversampled: err %.2e > tol %.2e', err, tol);

end


function check_eval(label, i, j, surfers, kern, targs, eps, tol)
% Helper: compare kernbyindexeval against full surferkernevalmat without
% oversampling.
opts = []; opts.ifoversamp = 0;
opts_ns = opts; opts_ns.nonsmoothonly = true;
Qns   = surferkernevalmat(surfers, kern, targs, eps, opts_ns);
Afull = surferkernevalmat(surfers, kern, targs, eps, opts);
Atest = byindex.kernbyindexeval(i, j, surfers, kern, targs, Qns);
err   = norm(Atest - Afull(i,j), 'fro') / norm(Afull(i,j), 'fro');
assert(err < tol, '%s: err %.2e > tol %.2e', label, err, tol);
end
