%
% Tests surfermatsolve by solving a mixed boundary value
% problem on two spheres using the representation
%
% u = D_1[sigma] + G(t,0) * int sigma + S_2[mu]
%
% run ../startup.m

S1 = geometries.sphere(1, 2, [0;0;0], 4, 1);
S2 = S1 + [4;0;0];
srfrs = [S1, S2];

eps = 1e-6;

src0 = []; src0.r = [0;0;0];
srcs = []; srcs.r = [[0.3; -0.1; 0.2],[4; 0.1; -0.3]];

skern = kernel3d('l', 's');
spkern = kernel3d('l', 'sp');

rhs1 = skern.eval(srcs, S1);
rhs2 = spkern.eval(srcs, S2);
rhs = [rhs1; rhs2];

area1 = sum(S1.wts(:));

kerns(2,2) = kernel3d();
kerns(1,1) = kernel3d('l', 'd') + (@(t) skern.eval(src0,t)) * kernel3d.ones;
kerns(1,2) = -kernel3d('l', 's');
kerns(2,1) =  kernel3d('l', 'dp') + (@(t) spkern.eval(src0,t)) * kernel3d.ones;
kerns(2,2) = -kernel3d('l', 'sp');

opts_corr = [];
opts_corr.corrections = 1;
[cors, objover] = surfermat(srfrs, kerns, eps, opts_corr);
cors = cors + 0.5*speye(size(cors,1));

opts_gm = struct('epsgmres', 1e-7, 'maxit', 100);
[sigma, flag, relres, iters] = surfermatsolve(srfrs, kerns, rhs, eps, objover, cors, opts_gm);

for i = 1:size(rhs,2)
fprintf('flag=%d, relres=%5.2e, iters=%d \n', flag(i), relres(i), iters(i));
end
assert(all(flag == 0), 'gmres did not converge');

targ1 = []; targ1.r = [1.7; 2.1; -0.9];
pot = surferkerneval(srfrs, kerns(1,:), sigma, targ1, eps);
pot_ex = skern.eval(srcs, targ1);

err = abs(pot - pot_ex)./abs(pot_ex);
fprintf('Error in exterior mixed bc solve = %d\n', err(1));
assert(err(1) < 1e-3, 'src 1 error too large');
fprintf('Error in exterior mixed bc solve = %d\n', err(2));
assert(err(2) < 1e-3, 'src 2 error too large');
% check the cors warning, turned into an error so the solve stops early
wid = 'surfermatsolve:cors';
wstate = warning('error', wid);
opts_near = [];
opts_near.nonsmoothonly = 1;
near = surfermat(srfrs, kerns, eps, opts_near) + 0.5*speye(size(cors,1));
opts_g = []; opts_g.solver = 'gmres';
opts_d = []; opts_d.solver = 'dense';
for opts_s = {opts_g, opts_d}
    o = opts_s{1};
    o.epsgmres = 1e-7;
    o.maxit = 100;
    % bad cors warns
    try
        [~,~] = surfermatsolve(srfrs, kerns, rhs(:,1), eps, objover, near, o);
        caught = '';
    catch me
        caught = me.identifier;
    end
    assert(strcmp(caught, wid), ['bad cors not detected (' o.solver ')']);
    % checkcors = false silences it
    o.checkcors = false;
    o.maxit = 5;
    [~,~] = surfermatsolve(srfrs, kerns, rhs(:,1), eps, objover, near, o);
    % correct cors does not warn
    o.checkcors = true;
    o.epsgmres = 1e-8;
    o.maxit = 100;
    [~,~] = surfermatsolve(srfrs, kerns, rhs(:,1), eps, objover, cors, o);
end
warning(wstate);
fprintf('cors check passed\n');

% dense solve with the same corrections should match gmres
opts_dense = []; opts_dense.solver = 'dense';
sigma_d = surfermatsolve(srfrs, kerns, rhs, eps, objover, cors, opts_dense);
errd = norm(sigma_d - sigma, 'fro')/norm(sigma, 'fro');
fprintf('dense vs gmres difference = %5.2e\n', errd);
assert(errd < 1e-3, 'dense and gmres solutions differ');

% a function handle preconditioner is passed to gmres, which wraps the
% error it throws
opts_m = struct('solver', 'gmres', 'precond', @throw_precond, ...
    'epsgmres', 1e-8, 'maxit', 5);
try
    surfermatsolve(srfrs, kerns, rhs(:,1), eps, objover, cors, opts_m);
    caught = '';
catch me
    caught = me.identifier;
    if ~isempty(me.cause), caught = me.cause{1}.identifier; end
end
assert(strcmp(caught, 'test:precond'), 'function handle preconditioner not used');
opts_m = rmfield(opts_m, {'epsgmres', 'maxit'});
opts_m.solver = 'dense';
caught = false;
try
    surfermatsolve(srfrs, kerns, rhs(:,1), eps, objover, cors, opts_m);
catch
    caught = true;
end
assert(caught, 'dense solver should reject a preconditioner');

% Preconditioners and FLAM solvers on a smaller problem. The identity term
% goes in the kernels since the FLAM solvers do not take cors.
S1 = geometries.sphere(1, 2, [0;0;0], 4, 1);
S2 = S1 + [4;0;0];
srfrs = [S1, S2];
eps = 1e-4;
rhs = [skern.eval(srcs, S1); spkern.eval(srcs, S2)];

kernsI = kerns;
kernsI(1,1) = kerns(1,1) + kernel3d.eye(0.5);
kernsI(2,2) = kerns(2,2) + kernel3d.eye(0.5);

labels = {'gmres + blocklu'};
opts_f = {struct('solver', 'gmres', 'precond', 'blocklu')};
if exist('rskelf', 'file') == 2 && exist('ifmm', 'file') == 2
    labels = [labels, {'rskelf', 'ifmm + blockrskelf'}];
    opts_f = [opts_f, {struct('solver', 'rskelf'), ...
              struct('solver', 'ifmm', 'precond', 'blockrskelf')}];
else
    fprintf('FLAM not found, skipping the rskelf and ifmm solvers\n');
    for o = {struct('solver', 'rskelf'), struct('solver', 'ifmm'), ...
             struct('precond', 'blockrskelf')}
        caught = false;
        try
            o{1}.maxit = 10;
            surfermatsolve(srfrs, kernsI, rhs, eps, [], [], o{1});
        catch
            caught = true;
        end
        assert(caught, 'FLAM options without FLAM should raise an error');
    end
end

iters_f = zeros(1, numel(opts_f));
for k = 1:numel(opts_f)
    tic
    o = opts_f{k};
    o.maxit = 100;
    [sigma_f, flag, ~, iter] = surfermatsolve(srfrs, kernsI, rhs, eps, [], [], o);
    assert(all(flag == 0), '%s did not converge', labels{k});
    iters_f(k) = max(iter);
    pot = surferkerneval(srfrs, kerns(1,:), sigma_f, targ1, eps);
    err = max(abs(pot - pot_ex)./abs(pot_ex));
    fprintf('%s: error %5.2e, iters %d, %.1fs\n', labels{k}, err, iters_f(k), toc);
    assert(err < 1e-3, '%s error too large', labels{k});
end


test_dense_corrections();
test_solver_options();


function test_dense_corrections()
% Supplied corrections include identity terms once, as in a fresh solve.

S = slicesurfer(geometries.sphere(1,1,[],4,1),1);
eps = 1e-8;
for kern = {kernel3d.eye, kernel3d('l','s')+kernel3d.eye(2)}
    K = kern{1};
    opts = struct('solver','dense','ifoversamp',false,'checkcors',false);
    [cors,objover] = surfermat(S,K,eps,struct('corrections',true,'ifoversamp',false));
    rhs = randn(S.npts,2);
    ref = surfermatsolve(S,K,rhs,eps,[],[],opts);
    sol = surfermatsolve(S,K,rhs,eps,objover,cors,opts);
    assert(isequal(size(sol),size(ref)), 'dense supplied corrections: output shape');
    err = norm(sol-ref,'fro')/max(1,norm(ref,'fro'));
    assert(isfinite(err) && err < 1e-12, 'dense supplied corrections: %.2e', err);
end
end


function test_solver_options()
% Oversampling forms accepted by apply also match in the dense solver.

S = slicesurfer(geometries.ellipsoid([1,1.2,1.5],[1,1,1],[],4),1);
srfrs = [S,S+[3;0;0]];
eps = 1e-6;
K = kernel3d.ones + kernel3d.eye(2);
[cors,objover] = surfermat(srfrs,K,eps,struct('corrections',true));
rhs = randn(2*S.npts,2);
opts = struct('solver','dense','checkcors',false);
ref = surfermatsolve(srfrs,K,rhs,eps,[],[],opts);
orders = {S.norders,S.norders};
so = [objover{1}{1,:}];
xi = objover{2}(1,:);
forms = {objover, orders, orders.', {S.norders}, S.norders, ...
    {so,xi}, {objover{1}(1,:),xi}};
for form = forms
    sol = surfermatsolve(srfrs,K,rhs,eps,form{1},cors,opts);
    err = norm(sol-ref,'fro')/max(1,norm(ref,'fro'));
    assert(err < 1e-12, 'dense oversampling form: %.2e', err);
end
caught = false;
try
    surfermatsolve(srfrs,K,rhs,eps,{S.norders+1},cors,opts);
catch ME
    caught = contains(ME.message,'objover orders do not match');
end
assert(caught, 'mismatched oversampling orders were not rejected');

% Base orders and a no-oversampling sentinel describe the same two-patch grid.
S2 = merge(srfrs);
opts0 = struct('ifoversamp',false,'corrections',true);
[cors0,objover0] = surfermat(S2,K,eps,opts0);
rhs0 = ones(S2.npts,1);
opts0 = struct('solver','dense','ifoversamp',false,'checkcors',false);
ref0 = surfermatsolve(S2,K,rhs0,eps,[],[],opts0);
forms = {S2.norders, S2.norders.', S2.norders(1), NaN, ...
    {S2.norders}, objover0};
for form = forms
    sol = surfermatsolve(S2,K,rhs0,eps,form{1},cors0,opts0);
    err = norm(sol-ref0)/max(1,norm(ref0));
    assert(err < 1e-12, 'effective dense oversampling orders: %.2e', err);
end
caught = false;
try
    surfermatsolve(S2,K,rhs0,eps,S2.norders+1,cors0,opts0);
catch ME
    caught = contains(ME.message,'objover orders do not match');
end
assert(caught, 'different two-patch oversampling orders were not rejected');

% The correction diagnostic tests physical smoothness for an L2-scaled solve.
opts = struct('l2scale',true,'ifoversamp',false,'corrections',true);
[cors,objover] = surfermat(S,K,eps,opts);
A = surfermat(S,K,eps,struct('l2scale',true,'ifoversamp',false));
rhs = randn(S.npts,2);
ref = A\rhs;
wstate = warning('error','surfermatsolve:cors');
cleanup = onCleanup(@() warning(wstate));
for solver = {'dense','gmres'}
    opts = struct('solver',solver{1},'l2scale',true,'ifoversamp',false, ...
        'epsgmres',1e-10,'maxit',S.npts);
    if strcmp(solver{1},'gmres')
        opts.precond = 'blocklu';
        opts.maxit = 1;
    end
    [sol,flag] = surfermatsolve(S,K,rhs,eps,objover,cors,opts);
    assert(all(flag == 0), 'L2-scaled solve did not converge');
    err = norm(sol-ref,'fro')/max(1,norm(ref,'fro'));
    assert(err < 1e-9, 'L2-scaled supplied corrections: %.2e', err);
end
clear cleanup

% FLAM solvers and their preconditioners use the same L2 coordinates.
if exist('rskelf','file') == 2 && exist('ifmm','file') == 2
    opts = struct('solver','rskelf','l2scale',true);
    [sol,flag] = surfermatsolve(S,K,rhs,eps,[],[],opts);
    assert(all(flag == 0) && norm(sol-ref,'fro') < 1e-9*max(1,norm(ref,'fro')), ...
        'L2-scaled rskelf solve');

    opts = struct('solver','ifmm','precond','blockrskelf','maxit',1, ...
        'epsgmres',1e-10,'flamfuns',struct('quadopts',struct('l2scale',true)));
    [sol,flag] = surfermatsolve(S,K,rhs,eps,[],[],opts);
    assert(all(flag == 0) && norm(sol-ref,'fro') < 1e-9*max(1,norm(ref,'fro')), ...
        'L2-scaled ifmm solve with nested options');

    opts.l2scale = false;
    opts.precond = 'rskelf';
    A = surfermat(S,K,eps,struct('ifoversamp',false));
    ref = A\rhs;
    [sol,flag] = surfermatsolve(S,K,rhs,eps,[],[],opts);
    assert(all(flag == 0) && norm(sol-ref,'fro') < 1e-9*max(1,norm(ref,'fro')), ...
        'top-level L2 option did not override nested options');
end
end


function y = throw_precond(x)
error('test:precond', 'called');
end
