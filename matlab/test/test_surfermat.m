% Test surfermat, surfermatapply, surferkernevalmat, and surferkerneval.

%% Now run the tests

test_apply_paths();
test_eval_paths();
test_objover_modes();
test_block_kernels();
test_batched_kerneval();
test_apply_options();
test_constant_fmm();
test_eval_nooversamp();
test_target_patch_ids();
test_cell_lists();
test_custom_nooversamp();
test_supplied_orders();


function test_cell_lists()
% Cell and object lists use every surfer in the same order.

S = slicesurfer(geometries.sphere(1,1,[],4,1),1);
srfrs = {S,S+[3;0;0],S+[0;3;0],S+[3;3;0]};
flat = [srfrs{:}];
kern = kernel3d.ones + kernel3d.eye(0.5);
eps = 1e-8;
opts = struct('ifoversamp',false);
A = surfermat(flat,kern,eps,opts);
check_close(surfermat(srfrs,kern,eps,opts),A,1e-12,'cell array matrix');
opts.corrections = true;
[cors,objover] = surfermat(srfrs,kern,eps,opts);
dens = randn(size(A,2),2);
for usefmm = [false,true]
    opts.usefmm = usefmm;
    pot = surfermatapply(srfrs,kern,dens,eps,objover,cors,opts);
    check_close(pot,A*dens,1e-12,'cell array apply');
end

targs = S.r(:,[1,end]) + 0.1*S.n(:,[1,end]);
opts = struct('ifoversamp',false);
A = surferkernevalmat(flat,kern,targs,eps,opts);
check_close(surferkernevalmat(srfrs,kern,targs,eps,opts),A,1e-12,'cell array evaluation matrix');
opts.corrections = true;
[cors,objover] = surferkernevalmat(srfrs,kern,targs,eps,opts);
for usefmm = [false,true]
    opts = struct('corrections',cors,'objover',{objover},'usefmm',usefmm);
    pot = surferkerneval(srfrs,kern,dens,targs,eps,opts);
    check_close(pot,A*dens,1e-12,'cell array evaluation');
end
end


function test_custom_nooversamp()
% An evaluation-only kernel needs no oversampling callback when disabled.

S = slicesurfer(geometries.sphere(1,1,[],4,1),1);
kern = kernel3d(@(s,t) kron(t.r(1,:).'-s.r(1,:),eye(2))) + kernel3d.eye(eye(2));
eps = 1e-8;
opts = struct('ifoversamp',false);
A = surfermat(S,kern,eps,opts);
wts = repelem(S.wts(:).',2);
ref = kern.eval_mask(S,S).*wts + eye(2*S.npts);
check_close(A,ref,1e-12,'custom matrix without oversampling');
dens = randn(size(A,2),2);
pot = surfermatapply(S,kern,dens,eps,[],[],opts);
check_close(pot,A*dens,1e-12,'custom apply without oversampling');

targs = struct('r',[2,3;1,-1;0.5,0.7]);
A = surferkernevalmat(S,kern,targs,eps,opts);
check_close(A,kern.eval(S,targs).*wts,1e-12,'custom evaluation matrix without oversampling');
pot = surferkerneval(S,kern,dens,targs,eps,opts);
check_close(pot,A*dens,1e-12,'custom evaluation without oversampling');
end


function test_target_patch_ids()
% Surface target metadata refers to each source.

S1 = slicesurfer(geometries.sphere(1,1,[],5,1),1);
shift = mean(S1.n,2);
S2 = S1 + 0.15*shift/norm(shift);
kern = kernel3d('l','s');
eps = 1e-8;
opts = struct('ifoversamp',false);
t = struct('r',S1.r,'n',S1.n,'du',S1.du,'dv',S1.dv);
self = surferkernevalmat(S1,kern,S1,eps,opts);
cross = surferkernevalmat(S2,kern,t,eps,opts);
ref = [self,cross];
A = surferkernevalmat([S1,S2],kern,S1,eps,opts);
check_close(A,ref,1e-9,'source-local target patch IDs');
% S1's patch ids do not line up with S2, so this warns (silenced here)
w = warning('off','SURFERKERNEVALMAT:patchid');
check_close(surferkernevalmat(S2,kern,S1,eps,opts),cross,1e-9,'foreign surfer target');
warning(w);

srfrs = [S1,S2];
Smerged = merge(srfrs);
A = surferkernevalmat(Smerged,kern,Smerged,eps,opts);
ref = surfermat(Smerged,kern,eps,opts);
check_close(A,ref,1e-8,'merged surface target IDs');

% identity terms at on-surface targets match surfermat, for a surfer
% target and for a struct target with patch_id and uvs_targ
kd = kernel3d('l','d') + kernel3d('eye',-0.5);
ref = surfermat(S1,kd,eps,opts);
check_close(surferkernevalmat(S1,kd,S1,eps,opts),ref,1e-8,'diag, surfer target');
t1 = struct('r',S1.r,'n',S1.n,'du',S1.du,'dv',S1.dv, ...
    'patch_id',S1.patch_id,'uvs_targ',S1.uvs_targ);
check_close(surferkernevalmat(S1,kd,t1,eps,opts),ref,1e-8,'diag, struct target');
% forcesmooth gives the smooth rule alone, without the identity term
fs = struct('forcesmooth',true,'ifoversamp',false);
check_close(surferkernevalmat(S1,kd,S1,eps,fs),surfermat(S1,kd,eps,fs),1e-12,'forcesmooth');
% patch ids that do not line up with any source give a warning
w = warning('error','SURFERKERNEVALMAT:patchid');
caught = false;
try
    surferkernevalmat(S2,kern,S1,eps,opts);
catch err
    caught = strcmp(err.identifier,'SURFERKERNEVALMAT:patchid');
end
warning(w);
assert(caught, 'no warning for mismatched patch ids');

targets = oversample(S1,6);
S = S1-targets.r(:,1);
targets = targets-targets.r(:,1);
t = struct('r',targets.r,'n',targets.n,'du',targets.du,'dv',targets.dv, ...
    'patch_id',targets.patch_id,'uvs_targ',targets.uvs_targ);
A = surferkernevalmat(S,kern,targets,eps,opts);
ref = surferkernevalmat(S,kern,t,eps,opts);
check_close(A,ref,1e-8,'oversampled surface target IDs');

dens = randn(S1.npts+S2.npts,2);
opts.corrections = true;
[cors,objover] = surferkernevalmat(srfrs,kern,S1,eps,opts);
A = surferkernevalmat(srfrs,kern,S1,eps,struct('ifoversamp',false));
for usefmm = [false,true]
    o = struct('corrections',cors,'objover',{objover},'usefmm',usefmm);
    pot = surferkerneval(srfrs,kern,dens,S1,eps,o);
    check_close(pot,A*dens,1e-6,'source-local corrected evaluation');
end
end


function test_apply_options()
% Multiple densities and L2 scaling, with one or several source surfers.

S = slicesurfer(geometries.ellipsoid([1,1.2,1.5],[1,1,1],[],4), 1);
eps = 1e-8;
kern = kernel3d('l','s') + kernel3d.eye(0.5);

for ns = 1:3
    srfrs = repmat(S,1,ns);
    for j = 2:ns, srfrs(j) = S + [3*(j-1);0;0]; end
    for l2scale = [false,true]
        opts = struct('unif_nover',true,'l2scale',l2scale);
        A = surfermat(srfrs,kern,eps,opts);
        opts.corrections = true;
        [cors,objover] = surfermat(srfrs,kern,eps,opts);
        [~,novers] = surfermat(srfrs,kern,eps,setfield(opts,'ifreturnovers',0));
        check_close(surfermat(srfrs,kern,eps,setfield(opts,'objover',novers)), ...
            cors,1e-12,'supplied oversampling orders');
        dens = complex(randn(size(A,2),2),randn(size(A,2),2));
        for usefmm = [false,true]
            opts.usefmm = usefmm;
            % precomputed oversampled surfers, or just the orders
            for ov = {objover, novers}
                pot = surfermatapply(srfrs,kern,dens,eps,ov{1},cors,opts);
                check_close(pot,A*dens,1e-6,'apply options');
            end
        end
        % cors without objover is an error
        caught = false;
        try
            surfermatapply(srfrs,kern,dens,eps,[],cors,opts);
        catch
            caught = true;
        end
        assert(caught, 'cors without objover was accepted');
    end
end

% Order cells broadcast by source, including distinct orders and a single cell.
srfrs = [S,S+[3;0;0],S+[6;0;0]];
kern = kernel3d.ones;
dens = randn(3*S.npts,2);
orders = {S.norders+1,S.norders+2,S.norders+3};
fullorders = repmat(orders,3,1);
cors = sparse(3*S.npts,3*S.npts);
ref = surfermatapply(srfrs,kern,dens,eps,fullorders,cors);
for ov = {orders,orders.',{S.norders+1},S.norders+1}
    pot = surfermatapply(srfrs,kern,dens,eps,ov{1},cors);
    if numel(ov{1}) == 3
        check_close(pot,ref,1e-12,'order cell broadcast');
    else
        fullorders = repmat({S.norders+1},3,3);
        u = surfermatapply(srfrs,kern,dens,eps,fullorders,cors);
        check_close(pot,u,1e-12,'single order broadcast');
    end
end

% Component densities and a matrix of kernels use the per-pair apply path.
k1 = kernel3d.ones(2,3);
k2 = 2*k1;
kerns = [k1,k2;k2,k1];
srfrs = srfrs(1:2);
opts = struct('ifoversamp',false,'l2scale',true);
A = surfermat(srfrs,kerns,eps,opts);
opts.corrections = true;
[cors,objover] = surfermat(srfrs,kerns,eps,opts);
dens = randn(size(A,2),3);
for usefmm = [false,true]
    opts.usefmm = usefmm;
    pot = surfermatapply(srfrs,kerns,dens,eps,objover,cors,opts);
    check_close(pot,A*dens,1e-12,'block apply');
end

% Multiple patches exercise off-patch target updates in the direct path.
S = slicesurfer(geometries.sphere(1,1,[],4,1),[1,2]);
kern = kernel3d('l','sg');
opts = struct('ifoversamp',false,'l2scale',true);
A = surfermat(S,kern,eps,opts);
opts.corrections = true;
[cors,objover] = surfermat(S,kern,eps,opts);
[~,novers] = surfermat(S,kern,eps,setfield(opts,'ifreturnovers',0));
dens = randn(S.npts,2);
for usefmm = [false,true]
    opts.usefmm = usefmm;
    for ov = {objover,novers}
        pot = surfermatapply(S,kern,dens,eps,ov{1},cors,opts);
        check_close(pot,A*dens,1e-6,'multiple patches');
    end
end

% A rectangular kernel batches unequal source sizes after interpolation.
srfrs = [slicesurfer(S,1),S+[3;0;0]];
kern = kernel3d.ones(2,3);
opts = struct('l2scale',true,'unif_nover',true);
A = surfermat(srfrs,kern,eps,opts);
opts.corrections = true;
[cors,objover] = surfermat(srfrs,kern,eps,opts);
dens = randn(size(A,2),2);
check_close(surfermatapply(srfrs,kern,dens,eps,objover,cors,opts), ...
    A*dens,1e-12,'rectangular batched apply');
end


function test_constant_fmm()
% Constant FMMs omit coincident pairs; quadrature restores them once.

src = struct('r',[0,1,0;0,0,0;0,0,0]);
targ = struct('r',[0,0,1,2;0,0,0,0;0,0,0,0]);
kern = kernel3d.ones(2,3);
dens = complex(randn(9,2),randn(9,2));
ref = kern.eval_mask(src,targ)*dens;
check_close(kern.fmm(1e-8,src,targ,dens),ref,1e-12,'constant FMM');
check_close(kern.fmm(1e-8,src,targ.r,dens),ref,1e-12,'numeric constant FMM');

S = slicesurfer(geometries.sphere(1,1,[],4,1),1);
kern = kernel3d.ones;
A = surfermat(S,kern,1e-8);
dens = randn(S.npts,2);
ref = repmat(S.wts(:).'*dens,S.npts,1);
check_close(A*dens,ref,1e-12,'constant integral');
for usefmm = [false,true]
    pot = surfermatapply(S,kern,dens,1e-8,[],[],struct('usefmm',usefmm));
    check_close(pot,A*dens,1e-12,'constant apply');
end

end


function test_eval_nooversamp()
% On-surface direct evaluation and no-oversampling order cells stay finite.

S = slicesurfer(geometries.sphere(1,1,[],4,1),1);
kern = kernel3d('l','s');
eps = 1e-8;
dens = randn(S.npts,2);
opts = struct('ifoversamp',false,'corrections',true,'ifreturnovers',false);
[cors,orders] = surferkernevalmat(S,kern,S,eps,opts);
A = surferkernevalmat(S,kern,S,eps,struct('ifoversamp',false));
for usefmm = [false,true]
    opts = struct('corrections',cors,'objover',{orders},'usefmm',usefmm);
    pot = surferkerneval(S,kern,dens,S,eps,opts);
    assert(all(isfinite(pot(:))), 'on-surface evaluation is nonfinite');
    check_close(pot,A*dens,1e-6,'on-surface evaluation');
end

targs = S.r+[3;0;0];
A = surferkernevalmat(S,kern,targs,eps,struct('ifoversamp',false));
[cors,orders] = surferkernevalmat(S,kern,targs,eps, ...
    struct('ifoversamp',false,'ifreturnovers',false,'corrections',true));
opts = struct('corrections',cors,'objover',{orders},'usefmm',false);
check_close(surferkerneval(S,kern,dens,targs,eps,opts),A*dens,1e-12,'numeric evaluation');

% Supplied corrections work with shared or explicit orders.
srfrs = [S,S+[3;0;0]];
opts = struct('ifoversamp',false,'corrections',true,'ifreturnovers',false);
[cors,orders] = surferkernevalmat(srfrs,kern,S,eps,opts);
A = surferkernevalmat(srfrs,kern,S,eps,struct('ifoversamp',false));
dens = randn(2*S.npts,2);
for usefmm = [false,true]
    opts = struct('corrections',cors,'usefmm',usefmm);
    for ov = {orders,{NaN},NaN}
        opts.objover = ov{1};
        pot = surferkerneval(srfrs,kern,dens,S,eps,opts);
        check_close(pot,A*dens,1e-6,'evaluation order options');
    end
    opts.objover = orders;
    pot = surferkerneval(srfrs,kern,dens(:,1).',S,eps,opts);
    check_close(pot,A*dens(:,1),1e-6,'row density evaluation');
end
end


function check_close(actual, expected, tol, name)
assert(isequal(size(actual),size(expected)), '%s: output shape', name);
err = norm(actual-expected,'fro')/max(1,norm(expected,'fro'));
assert(isfinite(err) && err < tol, '%s: error %.2e', name, err);
end


function test_apply_paths()
% surfermat/surfermatapply: dense, corrections, nonsmoothonly paths and rfac passthrough.

tol_apply = 1e-6;

S     = slicesurfer(geometries.ellipsoid([1,1,1.1],[3,3,3],[],4), 1);
zk    = 1;
kerns = kernel3d('h','c',zk,[1,1]);
srfrs = S;
eps   = 1e-10;

tic
Smat = surfermat(srfrs, kerns, eps);
Smat = Smat - 0.5*eye(size(Smat));

[syscors, novers] = surfermat(srfrs, kerns, eps, struct('corrections',  1));
syscors  = syscors  - 0.5*speye(size(syscors));
toc

skern = kernel3d('h','s',zk);
src   = []; src.r = [2;0;1];
rhs   = -skern.eval(src, merge(srfrs));

sysapply = @(d) surfermatapply(srfrs, kerns, d, eps, novers, syscors);

assert(norm(sysapply(rhs) - Smat*rhs) / norm(Smat*rhs) < tol_apply, 'corrections apply error');

end


function test_eval_paths()
% surferkernevalmat/surferkerneval: smooth, corrections, nonsmoothonly,
% dense paths and rfac passthrough.

tol_eval = 1e-6;

S     = slicesurfer(geometries.ellipsoid([1,1,1.1],[3,3,3],[],4), 1);
zk    = 1;
kerns = kernel3d('h','c',zk,[1,1]);
srfrs = S;
eps   = 1e-10;

kernseval = kerns(1,:);

skern = kernel3d('h','s',zk);
src   = []; src.r = [2;0;1];
rhs   = -skern.eval(src, merge(srfrs));

nplot = 30;
xx = linspace(-2,6,nplot);  yy = 2*linspace(-2,2,nplot);
[XX,YY] = meshgrid(xx,yy);
targs = []; targs.r = [XX(:).'; YY(:).'; zeros(1,nplot^2)];

tic
uscat_smth  = surferkerneval(srfrs, kernseval, rhs, targs, eps);

opts_cor = []; opts_cor.corrections = 1;
[evalcors, novers_eval] = surferkernevalmat(srfrs, kernseval, targs, eps, opts_cor);
opts_cor.corrections = evalcors;  opts_cor.objover = novers_eval;
uscat_cor   = surferkerneval(srfrs, kernseval, rhs, targs, eps, opts_cor);

evalmat     = surferkernevalmat(srfrs, kernseval, targs, eps);
uscat_dense = evalmat * rhs;
toc

uref = uscat_smth;
assert(norm(uref - uscat_cor)   / norm(uref) < tol_eval, 'corrections eval error');
assert(norm(uref - uscat_dense) / norm(uref) < tol_eval, 'dense evalmat error');

end


function test_objover_modes()
% objover input modes (plain vector, ifreturnovers, cell-vector broadcast)
% for surfermat/apply and surferkernevalmat/eval with multiple surfers.
% Also checks on-surface eval against dense evalmat.

tol_apply = 1e-6;
tol_eval  = 1e-6;

zk  = 1;
eps = 1e-10;

S1 = slicesurfer(geometries.ellipsoid([1,1,1.1],[3,3,3],[],4), [1]);
S2 = slicesurfer(geometries.ellipsoid([3,1,1],  [3,3,3],[],4), [1]);
srfrs    = [S1, S2];
kerns    = kernel3d('h','c',zk,[1,1]);
kernseval = kerns(1,:);

skern  = kernel3d('h','s',zk);
src_ms = []; src_ms.r = [5;0;0];
rhs    = -skern.eval(src_ms, merge(srfrs));

nplot = 30;
xx = linspace(-2,6,nplot);  yy = 2*linspace(-2,2,nplot);
[XX,YY] = meshgrid(xx,yy);
targs = []; targs.r = [XX(:).'; YY(:).'; zeros(1,nplot^2)];

tic
% novers/novers_eval below are used as order-vector cells (novers{1,1},
% novers_eval{1}, etc.), so request ifreturnovers=0 explicitly rather than
% relying on surfermat/surferkernevalmat's ifreturnovers=1 default (which
% would instead return the precomputed {surfers_over, xinterps} form).
[syscors,  novers]         = surfermat(srfrs, kerns, eps, struct('corrections',1,'ifreturnovers',0));
[syscors2, objover_precomp] = surfermat(srfrs, kerns, eps, struct('corrections',1,'ifreturnovers',1));
syscors  = syscors  - 0.5*speye(size(syscors));
syscors2 = syscors2 - 0.5*speye(size(syscors2));

[evalcors,  novers_eval]         = surferkernevalmat(srfrs, kernseval, targs, eps, struct('corrections',1,'ifreturnovers',0));
[evalcors2, objover_eval_precomp] = surferkernevalmat(srfrs, kernseval, targs, eps, ...
    struct('corrections',1,'ifreturnovers',1));
toc

% surfermatapply
ref    = surfermatapply(srfrs, kerns, rhs, eps, novers, syscors);

novers_11     = novers{1,1};
novers_11cell = cell(size(novers));
for ii = 1:numel(novers), novers_11cell{ii} = novers_11; end
ref_11 = surfermatapply(srfrs, kerns, rhs, eps, novers_11cell, syscors);

so_vec = objover_precomp{1}(1,:);  xi_vec = objover_precomp{2}(1,:);

assert(iscell(objover_precomp) && numel(objover_precomp)==2 && iscell(objover_precomp{1}), ...
    'surfermat ifreturnovers=1: second output must be a 2-element cell of cells');
assert(norm(surfermatapply(srfrs, kerns, rhs, eps, novers_11,     syscors)  - ref_11) == 0, ...
    'surfermatapply plain-vector objover gave different result');
assert(norm(surfermatapply(srfrs, kerns, rhs, eps, objover_precomp,  syscors2) - ref)    / norm(ref)    < tol_apply, ...
    'surfermatapply precomputed objover error');
assert(norm(surfermatapply(srfrs, kerns, rhs, eps, {so_vec,xi_vec},  syscors2) - ref)    / norm(ref)    < tol_apply, ...
    'surfermatapply cell-vector broadcast objover error');

% surferkerneval
opts_ref = []; opts_ref.corrections = evalcors; opts_ref.objover = novers_eval;
ref_eval = surferkerneval(srfrs, kernseval, rhs, targs, eps, opts_ref);

novers_eval_1     = novers_eval{1};
novers_eval_1cell = cellfun(@(~) novers_eval_1, novers_eval, 'UniformOutput', false);
opts_ref_1 = []; opts_ref_1.corrections = evalcors; opts_ref_1.objover = novers_eval_1cell;
ref_eval_1 = surferkerneval(srfrs, kernseval, rhs, targs, eps, opts_ref_1);

so_eval = objover_eval_precomp{1}(:);  xi_eval = objover_eval_precomp{2}(:);
opts_ep = []; opts_ep.corrections = evalcors2; opts_ep.objover = objover_eval_precomp;
opts_eb = []; opts_eb.corrections = evalcors2; opts_eb.objover = {so_eval, xi_eval};

assert(iscell(objover_eval_precomp) && numel(objover_eval_precomp)==2 && iscell(objover_eval_precomp{1}), ...
    'surferkernevalmat ifreturnovers=1: second output must be a 2-element cell of cells');
assert(norm(surferkerneval(srfrs, kernseval, rhs, targs, eps, ...
    struct('corrections', evalcors, 'objover', novers_eval_1)) - ref_eval_1) == 0, ...
    'surferkerneval plain-vector objover gave different result');
assert(norm(surferkerneval(srfrs, kernseval, rhs, targs, eps, opts_ep) - ref_eval) / norm(ref_eval) < tol_eval, ...
    'surferkerneval precomputed objover error');
assert(norm(surferkerneval(srfrs, kernseval, rhs, targs, eps, opts_eb) - ref_eval) / norm(ref_eval) < tol_eval, ...
    'surferkerneval cell-vector broadcast objover error');

% on-surface eval: single surfer, corrections path vs dense evalmat
kern_on      = kernel3d('h', 'c', zk, [1,1]);
kernseval_on = kern_on(1,:);
rhs_on       = -skern.eval(src_ms, S1);

evalmat_on = surferkernevalmat(S1, kernseval_on, S1, eps);
[evalcors_on, objover_on] = surferkernevalmat(S1, kernseval_on, S1, eps, ...
    struct('corrections', 1, 'ifreturnovers', 1));

opts_on = []; opts_on.corrections = evalcors_on; opts_on.objover = objover_on;
assert(norm(surferkerneval(S1, kernseval_on, rhs_on, S1, eps, opts_on) - evalmat_on*rhs_on) / norm(evalmat_on*rhs_on) < tol_eval, ...
    'surferkerneval on-surface vs dense evalmat mismatch');

end


function test_block_kernels()
% Interleaved, block (2x2), and stacked kernel assembly via surfermat/apply/eval.

tol_blk = 1e-13;

S     = slicesurfer(geometries.ellipsoid([1,1,1.1],[3,3,3],[],4), 1);
srfrs = S;
eps   = 1e-10;

nplot = 30;
xx = linspace(-2,6,nplot);  yy = 2*linspace(-2,2,nplot);
[XX,YY] = meshgrid(xx,yy);
targs = []; targs.r = [XX(:).'; YY(:).'; zeros(1,nplot^2)];

opts_ns = []; opts_ns.nonsmoothonly = 1;
zks = 0.9;

tr_kern = kernel3d('h','trans_sys',zks);
s_kern  = kernel3d('h','s',zks);
d_kern  = kernel3d('h','d',zks);
sp_kern = kernel3d('h','sp',zks);
dp_kern = kernel3d('h','dp',zks);

trmat = surfermat(srfrs, tr_kern, eps, opts_ns);
smat  = surfermat(srfrs, s_kern,  eps, opts_ns);
dmat  = surfermat(srfrs, d_kern,  eps, opts_ns);
spmat = surfermat(srfrs, sp_kern, eps, opts_ns);
dpmat = surfermat(srfrs, dp_kern, eps, opts_ns);

trmat2 = zeros(size(trmat));
trmat2(1:2:end, 1:2:end) = dmat;
trmat2(1:2:end, 2:2:end) = smat;
trmat2(2:2:end, 1:2:end) = dpmat;
trmat2(2:2:end, 2:2:end) = spmat;

assert(norm(trmat-trmat2,1) < tol_blk*norm(trmat,1), 'interleaved surfermat incorrect');

s_kern0 = kernel3d('l','s');
d_kern0 = kernel3d('l','d');

s0mat = surfermat(srfrs, s_kern0, eps, opts_ns);
d0mat = surfermat(srfrs, d_kern0, eps, opts_ns);
tmat  = surfermat(srfrs, kernel3d([s_kern,s_kern0;d_kern,d_kern0]), eps, opts_ns);

assert(norm(tmat(1:2:end,1:2:end) - smat,  1) < tol_blk*norm(smat,  1), 'block surfermat: (1,1) mismatch');
assert(norm(tmat(2:2:end,1:2:end) - dmat,  1) < tol_blk*norm(dmat,  1), 'block surfermat: (2,1) mismatch');
assert(norm(tmat(1:2:end,2:2:end) - s0mat, 1) < tol_blk*norm(s0mat, 1), 'block surfermat: (1,2) mismatch');
assert(norm(tmat(2:2:end,2:2:end) - d0mat, 1) < tol_blk*norm(d0mat, 1), 'block surfermat: (2,2) mismatch');

rhs0    = randn(S.npts,1);
rhs1    = randn(S.npts,1);
rhs_blk = [rhs0(:).'; rhs1(:).']; rhs_blk = rhs_blk(:);

a0 = surfermatapply(srfrs, s_kern0, rhs0, eps);
a1 = surfermatapply(srfrs, s_kern,  rhs1, eps);
b0 = surfermatapply(srfrs, d_kern0, rhs0, eps);
b1 = surfermatapply(srfrs, d_kern,  rhs1, eps);
ab = surfermatapply(srfrs, kernel3d([s_kern0,s_kern;d_kern0,d_kern]), rhs_blk, eps);

assert(norm(ab(1:2:end) - (a0+a1)) < tol_blk*norm(a0+a1), 'block surfermatapply: row 1 mismatch');
assert(norm(ab(2:2:end) - (b0+b1)) < tol_blk*norm(b0+b1), 'block surfermatapply: row 2 mismatch');

c0 = surferkerneval(srfrs, s_kern0, rhs0, targs, eps);
c1 = surferkerneval(srfrs, s_kern,  rhs1, targs, eps);
d0 = surferkerneval(srfrs, d_kern0, rhs0, targs, eps);
d1 = surferkerneval(srfrs, d_kern,  rhs1, targs, eps);
cd = surferkerneval(srfrs, kernel3d([s_kern0,s_kern;d_kern0,d_kern]), rhs_blk, targs, eps);

assert(norm(cd(1:2:end) - (c0+c1)) < tol_blk*norm(c0+c1), 'block surferkerneval: row 1 mismatch');
assert(norm(cd(2:2:end) - (d0+d1)) < tol_blk*norm(d0+d1), 'block surferkerneval: row 2 mismatch');

k1    = 2*(kernel3d('stok','s') + kernel3d('stok','d'));
k2    = kernel3d([s_kern, d_kern, s_kern]);
smat1 = surfermat(srfrs, k1, eps);
smat2 = surfermat(srfrs, k2, eps);
smat  = surfermat(srfrs, kernel3d([k1;k2]), eps);

for i = 1:3
    assert(norm(smat(i:4:end,:) - smat1(i:3:end,:), 1) < tol_blk*norm(smat1,1), ...
        'stacked surfermat: row block %d mismatch', i);
end
assert(norm(smat(4:4:end,:) - smat2, 1) < tol_blk*norm(smat2,1), 'stacked surfermat: bottom block mismatch');

end


function test_batched_kerneval()
% Targets as a numeric array give the same matrix as a struct, and
% surferkerneval with a single kernel uses one FMM for all surfers.

S1 = geometries.sphere(1, 1, [0;0;0], 4, 1);
S2 = geometries.sphere(1, 1, [3;0;0], 4, 1);
eps = 1e-6;
kern = kernel3d('h', 'c', 1.0, [-1i; 1]);

targs = [1.5*randn(3, 40), [3;0;0] + 1.5*randn(3, 40)];
A = surferkernevalmat([S1, S2], kern, struct('r', targs), eps);
An = surferkernevalmat([S1, S2], kern, targs, eps);
assert(norm(An - A, 'fro') <= 1e-14*norm(A, 'fro'), ...
    'surferkernevalmat: numeric targets differ from struct targets');
dens = randn(size(A, 2), 1);
u = surferkerneval([S1, S2], kern, dens, targs, eps);
err = norm(u - A*dens) / norm(A*dens);
assert(err < 1e-5, 'batched surferkerneval: err %.2e', err);

end


function test_supplied_orders()
% opts.objover gives the same matrices as the orders computed internally,
% in either objover format.

S = slicesurfer(geometries.ellipsoid([1,1.2,1.5],[1,1,1],[],4), 1);
srfrs = [S, S+[3;0;0]];
kern = kernel3d('l','d');
eps = 1e-8;
targs = struct('r', [0.5 3.2; 0.1 -0.2; 1.8 1.6]);
opts = struct('corrections',true);

[cors,ov] = surferkernevalmat(srfrs,kern,targs,eps,opts);
[~,orders] = surferkernevalmat(srfrs,kern,targs,eps,setfield(opts,'ifreturnovers',0));
for o = {orders, ov}
    check_close(surferkernevalmat(srfrs,kern,targs,eps,setfield(opts,'objover',o{1})), ...
        cors,1e-12,'surferkernevalmat supplied orders');
end

[cors,ov] = surfermat(srfrs,kern,eps,opts);
[~,orders] = surfermat(srfrs,kern,eps,setfield(opts,'ifreturnovers',0));
for o = {orders, ov}
    check_close(surfermat(srfrs,kern,eps,setfield(opts,'objover',o{1})), ...
        cors,1e-12,'surfermat supplied orders');
end
end

