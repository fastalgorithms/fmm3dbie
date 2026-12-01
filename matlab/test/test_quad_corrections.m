% Test the near corrections to the oversampled smooth rule:
% smooth_sparse_quad, propagation of getquad_sub through kernel algebra,
% kernel3d.getquad_corrections, and the Fortran subtraction for radpp.

%% Now run the tests

test_smooth_sparse_quad();
test_getquad_sub_flags();
test_getquad_corrections();
test_getquad_corrections_pattern();
test_getnearquad_kern();
test_getnearquad_kern_block();
test_kernel_order();
test_radpp_corrections();


function test_smooth_sparse_quad()
% smooth_sparse_quad agrees with the dense oversampled smooth rule
% restricted to the near field.

S   = geometries.sphere(1, 1, [0;0;0], 4, 1);
tol = 1e-13;

kscal = kernel3d.helm3d('c', 1.3, [1; 0.5]);
kblk  = kernel3d(@(s,t) kron(lap3d.kern(s,t,'s'), [1 2i; 3 4]));
toff  = struct('r', 1.05*S.r(:,1:60), 'n', S.n(:,1:60));
nvec  = 5 + mod(1:S.npatches, 3).';

check_ssq(kscal, S, S, 7, tol, 'scalar, on surface');
check_ssq(kblk,  S, S, 7, tol, '2x2, on surface');
check_ssq(kblk,  S, toff, 6, tol, '2x2, off surface');
check_ssq(kscal, S, toff, NaN, tol, 'scalar, no oversampling');
check_ssq(kscal, S, S, nvec, tol, 'scalar, per patch nover');

end


function check_ssq(K, S, targ, nover, tol, label)

m = K.opdims(1); n = K.opdims(2);
rsc = getnear(S, targ);
[wsmth, iquad] = smooth_sparse_quad(K, targ, S, rsc.row_ptr, rsc.col_ind, nover);
assert(isequal(iquad(:), rsc.iquad(:)), 'ssq %s: iquad differs from getnear', label);
assert(isequal(size(wsmth), [m*n, rsc.nquad]), 'ssq %s: wsmth size', label);
ri = kernel3d.rsc_interleave_full(m, n);
A  = conv_rsc_to_spmat(S, rsc.row_ptr, rsc.col_ind, wsmth, ri);

% dense reference
if any(isnan(nover))
    Sov = S; X = speye(S.npts);
else
    [Sov, X] = oversample(S, nover);
end
w   = repmat(Sov.wts(:).', n, 1);
Ad  = (K.eval_mask(Sov, targ) .* w(:).') * kron(X, eye(n));
msk = conv_rsc_to_spmat(S, rsc.row_ptr, rsc.col_ind, ones(m*n, rsc.nquad), ri) ~= 0;
Ad  = Ad .* msk;

err = full(max(abs(A(:) - Ad(:)))) / max(abs(Ad(:)));
assert(err < tol, 'ssq %s: error %g', label, err);

end


function test_getquad_sub_flags()
% getquad_sub is true only when getquad can subtract the smooth rule itself.

L = kernel3d(@(s,t) lap3d.kern(s,t,'d'));
F = kernel3d(@(s,t) lap3d.kern(s,t,'s'));
E = kernel3d.eye(1);
Z = kernel3d.zeros([1 1]);

assert(~L.getquad_sub && ~F.getquad_sub, 'flags: default false');
% package kernels compute the corrections in get_quadrature_correction
assert(kernel3d.lap3d('d').getquad_sub, 'flags: package kernel');
assert(E.getquad_sub, 'flags: eye');
assert(Z.getquad_sub, 'flags: zeros');
% the smooth rule drops coincident nodes, so ones has a nonzero correction
K = kernel3d.ones(1,1);      assert(~K.getquad_sub, 'flags: ones');

K = E + Z;                   assert(K.getquad_sub, 'flags: plus');
K = E - Z;                   assert(K.getquad_sub, 'flags: minus');
K = L - kernel3d.eye(0.5);   assert(~K.getquad_sub, 'flags: minus mixed');
K = -E;                      assert(K.getquad_sub, 'flags: uminus');
K = E/2;                     assert(K.getquad_sub, 'flags: mrdivide');
K = 2.*E;                    assert(K.getquad_sub, 'flags: times');
K = [1; 2] * E;              assert(K.getquad_sub, 'flags: left multiply');
K = E * [1 2];               assert(~K.getquad_sub, 'flags: right multiply');
K = kernel3d.interleave([E, Z; Z, E]); assert(K.getquad_sub, 'flags: interleave');
K = kernel3d.interleave([E, L; L, E]); assert(~K.getquad_sub, 'flags: interleave mixed');

end


function test_getquad_corrections()
% kernel3d.getquad_corrections against getquad minus smooth_sparse_quad.

S     = geometries.sphere(1, 2, [0;0;0], 4, 1);
eps   = 1e-6;
nover = 7;
tol   = 1e-11;
rsc   = getnear(S, S);
toff  = struct('r', 1.05*S.r(:,1:60), 'n', S.n(:,1:60));

kerns = {kernel3d.lap3d('d') + 0.5*kernel3d.lap3d('s'), ...
         kernel3d.helm3d('c', 1.3, [1; -1i]) - kernel3d.eye(0.5), ...
         [1; 2] * kernel3d.lap3d('sp'), ...
         kernel3d.lap3d('d') + kernel3d.ones(1,1), ...
         kernel3d.lap3d('s') * [1 2], ...
         kernel3d.ones(1,1)};
% the first three subtract in getquad, the others fall back to
% smooth_sparse_quad
flags = [true, true, true, false, false, false];
for k = 1:numel(kerns)
    K = kerns{k};
    assert(K.getquad_sub == flags(k), 'getquad_corrections: case %d flag', k);
    A  = kernel3d.getquad_corrections(K, S, eps, S, nover);
    ws = smooth_sparse_quad(K, S, S, rsc.row_ptr, rsc.col_ind, nover);
    Aref = K.getquad(S, eps, S) - conv_rsc_to_spmat(S, rsc.row_ptr, ...
        rsc.col_ind, ws, kernel3d.rsc_interleave_full(K.opdims(1), K.opdims(2)));
    err = full(max(abs(A(:) - Aref(:)))) / max(abs(Aref(:)));
    assert(err < tol, 'getquad_corrections: case %d, error %g', k, err);
end

% kernels whose getquad already gives the corrections (eye, zeros)
K = kernel3d.eye(0.5);
A = kernel3d.getquad_corrections(K, S, eps, S, nover);
B = K.getquad(S, eps, S);
assert(isequal(size(A), size(B)) && full(max(abs(A(:) - B(:)))) == 0, ...
    'getquad_corrections: eye');

% NaN nover: no oversampling
K  = kernel3d.lap3d('d');
A  = kernel3d.getquad_corrections(K, S, eps, toff, NaN);
rt = getnear(S, toff);
ws = smooth_sparse_quad(K, toff, S, rt.row_ptr, rt.col_ind, NaN);
Aref = K.getquad(S, eps, toff) - conv_rsc_to_spmat(S, rt.row_ptr, rt.col_ind, ws);
err = full(max(abs(A(:) - Aref(:)))) / max(abs(Aref(:)));
assert(err < tol, 'getquad_corrections: NaN nover, error %g', err);

% surfermat and surferkernevalmat with corrections run through the same path
K  = kernel3d.lap3d('d') + 0.5*kernel3d.lap3d('s');
B  = surfermat({S}, K, eps, struct('corrections', true, 'nonsmoothonly', true));
assert(all(isfinite(nonzeros(B))), 'getquad_corrections: surfermat');
B  = surferkernevalmat({S}, K, toff, eps, struct('corrections', true, 'nonsmoothonly', true));
assert(all(isfinite(nonzeros(B))), 'getquad_corrections: surferkernevalmat');

end


function test_kernel_order()
% Function handle kernels default to kernel_order -1, and +/- keep the
% larger order.

F = kernel3d(@(s,t) lap3d.kern(s,t,'s'));
assert(F.kernel_order == -1, 'kernel_order: default');

S = kernel3d.lap3d('s');
D = kernel3d.lap3d('d');
K = S + D;  assert(K.kernel_order == 0, 'kernel_order: S + D');
K = D + S;  assert(K.kernel_order == 0, 'kernel_order: D + S');
K = S - D;  assert(K.kernel_order == 0, 'kernel_order: S - D');

K = kernel3d.interleave([D, F; F, D]);
assert(K.kernel_order == 0, 'kernel_order: interleave with handle kernel');

end


function test_radpp_corrections()
% radpp getquad with opts.corrections (getnearcorr_radpp) equals
% getquad minus smooth_sparse_quad, and getquad_corrections agrees with
% its fallback.

zk    = 1.1;
eps   = 1e-7;
nover = 7;
tol   = 1e-11;
S = geometries.sphere(1, 1, [0;0;0], 4, 1);
toff.r = randn(3, 40);  toff.r = toff.r./vecnorm(toff.r)*1.05;
toff.n = toff.r./vecnorm(toff.r);
nvec = 5 + mod(1:S.npatches, 3).';

g  = @(s,t) helm3d.green(zk, s, t);
fk = kernel3d.helm3d('s', zk);
kerns = {kernel3d.radpp(fk, [1e-9 4], 's', 'opts', struct('eps', 1e-13)), ...
         kernel3d(g, 'cp'), ...
         kernel3d(g, 's') + 2*kernel3d(g, 'd'), ...
         kernel3d(g, 'trans_sys')};
for k = 1:numel(kerns)
    K = kerns{k};
    assert(K.getquad_sub, 'radpp corrections: case %d flag', k);
    m = K.opdims(1); n = K.opdims(2);
    ri = kernel3d.rsc_interleave_full(m, n);
    for t = {S, toff}
        for nv = {nover, nvec}
            rsc  = getnear(S, t{1});
            A    = K.getquad(S, eps, t{1});
            ws   = smooth_sparse_quad(K, t{1}, S, rsc.row_ptr, rsc.col_ind, nv{1});
            Aref = A - conv_rsc_to_spmat(S, rsc.row_ptr, rsc.col_ind, ws, ri);
            Asub = K.getquad(S, eps, t{1}, ...
                struct('corrections', true, 'nover', nv{1}));
            err  = full(max(abs(Asub(:) - Aref(:)))) / max(abs(Aref(:)));
            assert(err < tol, 'radpp corrections: case %d, error %g', k, err);
        end
    end

    A1 = kernel3d.getquad_corrections(K, S, eps, S, nover);
    K.getquad_sub = false;
    A2 = kernel3d.getquad_corrections(K, S, eps, S, nover);
    err = full(max(abs(A1(:) - A2(:)))) / max(abs(A2(:)));
    assert(err < tol, 'radpp getquad_corrections: case %d, error %g', k, err);
end

end


function test_getquad_corrections_pattern()
% Without getquad_sub, kernel3d.getquad_corrections subtracts the smooth
% rule on the near pattern of getquad, which can be wider than getnear's.

S     = geometries.sphere(1, 2, [0;0;0], 4, 1);
eps   = 1e-6;
nover = 7;
tol   = 1e-11;
rsc   = getnear(S, S);
rscw  = getnear(S, S, 4);
assert(numel(rscw.col_ind) > numel(rsc.col_ind), ...
    'getquad_corrections: wide pattern is not wider');

K0 = kernel3d.lap3d('s');
K  = K0;
K.getquad = @(S, eps, varargin) K0.getquad(S, eps, S, struct('rsc', rscw));
K.getquad_sub = false;

A    = kernel3d.getquad_corrections(K, S, eps, S, nover);
ws   = smooth_sparse_quad(K, S, S, rscw.row_ptr, rscw.col_ind, nover);
Aref = K.getquad(S, eps, S) - conv_rsc_to_spmat(S, rscw.row_ptr, ...
    rscw.col_ind, ws);
assert(all(isfinite(nonzeros(A))) && all(isfinite(nonzeros(Aref))), ...
    'getquad_corrections: wide near pattern, non-finite entries');
err  = full(max(abs(A(:) - Aref(:)))) / max(abs(Aref(:)));
assert(err < tol, 'getquad_corrections: wide near pattern, error %g', err);

% one target, block components with different numbers of nonzeros
i1 = S.ixyzs(1):S.ixyzs(2)-1;
i3 = S.ixyzs(3):S.ixyzs(4)-1;
B  = sparse(1, 2*S.npts);
B(2*i1-1) = 1;
B(2*[i1, i3]) = 1;
[row_ptr, col_ind] = get_rsc_pattern(S, B, [1, 2]);
assert(isequal(row_ptr(:).', [1, 3]) && isequal(sort(col_ind(:)).', [1, 3]), ...
    'get_rsc_pattern: one target');

end


function test_getnearquad_kern()
% getnearquad_kern subtracts the smooth rule from the near quadrature it
% is given, which must match the Fortran corrections.

S     = geometries.sphere(1, 2, [0;0;0], 4, 1);
eps   = 1e-6;
nover = 7;
tol   = 1e-11;
K     = kernel3d.lap3d('s');
gnq   = @(varargin) getfield(lap3d.dirichlet.get_quadrature_correction( ...
            S, eps, [1; 0], S, struct('format', 'rsc')), 'wnear');

Aref = kernel3d.getquad_corrections(K, S, eps, S, nover);

% the kernel3d itself, an eval wrapper, and a kernel3d with only eval set
Ke = kernel3d();
Ke.eval = K.eval;
kerns = {K, struct('eval', K.eval), Ke};
for k = 1:numel(kerns)
    A   = getnearquad_kern(S, kerns{k}, eps, gnq, [], struct('nover', nover));
    assert(all(isfinite(nonzeros(A))) && all(isfinite(nonzeros(Aref))), ...
        'getnearquad_kern: case %d, non-finite entries', k);
    err = full(max(abs(A(:) - Aref(:)))) / max(abs(Aref(:)));
    assert(err < tol, 'getnearquad_kern: case %d, error %g', k, err);
end

% kernels that need source normals (d) or target normals (sp), with the
% default self targets
types = {'d', 'sp'};
dpars = {[0; 1], [1; 0]};
iprime = {0, 1};
for k = 1:numel(types)
    K   = kernel3d.lap3d(types{k});
    gnq = @(varargin) getfield(lap3d.dirichlet.get_quadrature_correction( ...
              S, eps, dpars{k}, S, struct('format', 'rsc', 'iprime', ...
              iprime{k})), 'wnear');
    A    = getnearquad_kern(S, K, eps, gnq, [], struct('nover', nover));
    Aref = kernel3d.getquad_corrections(K, S, eps, S, nover);
    assert(all(isfinite(nonzeros(A))) && all(isfinite(nonzeros(Aref))), ...
        'getnearquad_kern: %s, non-finite entries', types{k});
    err = full(max(abs(A(:) - Aref(:)))) / max(abs(Aref(:)));
    assert(err < tol, 'getnearquad_kern: %s, error %g', types{k}, err);
end

% off-surface targets whose normals have other layouts that the smooth
% rule slices: k = 1 target with a row (1, 3), and k = 2 targets with
% (2, 1, 3), one row per target once flattened
K    = kernel3d.lap3d('sp');
tn   = {S.n(:,1).', reshape(S.n(:,1:2).', 2, 1, 3)};
for k = 1:numel(tn)
    t    = struct('r', 1.05*S.r(:,1:k), 'n', S.n(:,1:k));
    gnq  = @(varargin) getfield(lap3d.dirichlet.get_quadrature_correction( ...
               S, eps, [1; 0], t, struct('format', 'rsc', 'iprime', 1)), 'wnear');
    A    = getnearquad_kern(S, K, eps, gnq, struct('r', t.r, 'n', tn{k}), ...
               struct('nover', nover));
    Aref = kernel3d.getquad_corrections(K, S, eps, t, nover);
    lbl  = mat2str(size(tn{k}));
    assert(nnz(Aref) > 0, 'getnearquad_kern: normals %s, no near patches', lbl);
    assert(all(isfinite(nonzeros(A))) && all(isfinite(nonzeros(Aref))), ...
        'getnearquad_kern: normals %s, non-finite entries', lbl);
    err  = full(max(abs(A(:) - Aref(:)))) / max(abs(Aref(:)));
    assert(err < tol, 'getnearquad_kern: normals %s, error %g', lbl, err);
end

% raw weights (subtract = false) keep the legacy probe slice metric(:,1)
% of a declared target field with neither point layout, (2, 2, 3) for
% three targets, or an ambiguous one, (2, 2, 2) and (2, 4) for two, and
% slice a field it skips along its point axis, (3, 2) for three
Km   = kernel3d();
Km.eval = @(s,t) probe_metric(s, t, [1; 2]);
Km.targ_fields = {'metric'};
w2   = @(nq) [ones(1, nq); 2*ones(1, nq)];
gnq  = @(varargin) w2(varargin{end});
mets = {reshape(1:12, 2, 2, 3), reshape(1:8, 2, 2, 2), ...
        reshape(1:8, 2, 4), reshape(1:6, 2, 3).'};
nts  = [3, 2, 2, 3];
for k = 1:numel(mets)
    t    = struct('r', 1.05*S.r(:,1:nts(k)), 'metric', mets{k});
    A    = getnearquad_kern(S, Km, eps, gnq, t, struct('subtract', false));
    rsc  = getnear(S, t);
    Aref = conv_rsc_to_spmat(S, rsc.row_ptr, rsc.col_ind, ...
               w2(rsc.iquad(end)-1), kernel3d.rsc_interleave_full(2, 1));
    assert(isequal(size(A), [2*nts(k), S.npts]) && nnz(Aref) > 0 && ...
        isequal(A, Aref), 'getnearquad_kern: raw 2x1 blocks, metric %s', ...
        mat2str(size(mets{k})));
end

% a target field stored one row per point, mean_curv (npts, 1)
K    = kernel3d.belpde('rlb');
gnq  = @(varargin) getfield(belpde.get_quadrature_correction(S, 'rlb', ...
           K.zk, eps, S, struct('format', 'rsc')), 'wnear');
A    = getnearquad_kern(S, K, eps, gnq, [], struct('nover', nover));
Aref = kernel3d.getquad_corrections(K, S, eps, S, nover);
assert(all(isfinite(nonzeros(A))) && all(isfinite(nonzeros(Aref))), ...
    'getnearquad_kern: rlb, non-finite entries');
err  = full(max(abs(A(:) - Aref(:)))) / max(abs(Aref(:)));
assert(err < tol, 'getnearquad_kern: rlb, error %g', err);

end


function v = probe_metric(s, t, m)
% 2x1 kernel for the raw-weight tests, where only the dimension probe of
% getnearquad_kern evaluates it; checks that the probe passes metric m
assert(isequal(t.metric, m), 'getnearquad_kern: probe metric %s', ...
    mat2str(t.metric));
v = t.metric * ones(1, size(s.r, 2));
end


function test_getnearquad_kern_block()
% getnearquad_kern with a nonsymmetric 2x3 block kernel that needs target
% normals, and a callback that returns the packed weights as one column.

S     = geometries.sphere(1, 2, [0;0;0], 4, 1);
eps   = 1e-6;
nover = 7;
tol   = 1e-11;
toff  = struct('r', 1.05*S.r(:,1:60), 'n', S.n(:,1:60));
M     = [1; 5];                               % M*N: six distinct entries
N     = [1 2 3];
K     = M * kernel3d.lap3d('sp') * N;
ws    = getfield(lap3d.dirichlet.get_quadrature_correction(S, eps, [1; 0], ...
            toff, struct('format', 'rsc', 'iprime', 1)), 'wnear');
ws    = ws(:).';                              % (1, nquad)
coef  = reshape((M*N).', [], 1);              % row-major block entries
gnq   = @(varargin) reshape(coef * ws, [], 1);

A    = getnearquad_kern(S, K, eps, gnq, toff, struct('nover', nover));
Aref = kron(kernel3d.getquad_corrections(kernel3d.lap3d('sp'), S, eps, ...
           toff, nover), M*N);
assert(isequal(size(A), size(Aref)), 'getnearquad_kern block: size %s', ...
    mat2str(size(A)));
assert(all(isfinite(nonzeros(A))) && all(isfinite(nonzeros(Aref))), ...
    'getnearquad_kern block: non-finite entries');
err  = full(max(abs(A(:) - Aref(:)))) / max(abs(Aref(:)));
assert(err < tol, 'getnearquad_kern block: error %g', err);

end
