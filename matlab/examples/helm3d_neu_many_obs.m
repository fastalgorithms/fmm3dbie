% HELM3D_NEU_MANY_OBS  Sound-hard scattering from a ring of six ellipsoids,
% solved with GMRES using FMM-accelerated surfermatapply.

zk  = 5;
eps = 1e-6;

% reference obstacle
S0 = geometries.ellipsoid([1, 1.2, 0.8], [3,3,3], [0;0;0], 8);

% 6 obstacles in a ring with random rotations
nobj   = 6;
R_ring = 2.2;
rng(42);
theta   = (0:nobj-1)*(2*pi/nobj);
centres = R_ring * [cos(theta); sin(theta); zeros(1,nobj)];

Sarr = repmat(S0, 1, nobj);
for k = 1:nobj
    Sarr(k) = affine_transf(rotate(S0, 2*pi*rand(3,1)), eye(3), centres(:,k));
end

K = kernel3d.helm3d('sp', zk) + kernel3d.eye(-0.5);

% The obstacles are rigid motions of S0, so their self corrections are
% identical: compute them once on S0.
tic;
opts_self = []; opts_self.corrections = 1; opts_self.ifreturnovers = 0;
[cors_self, novers_self] = surfermat(S0, K, eps, opts_self);
fprintf('Self-correction: '); toc;

% Off-diagonal corrections, with every obstacle oversampled like S0.
% selfquad = 0 leaves out the diagonal blocks.
tic;
opts_off = []; opts_off.corrections = 1; opts_off.selfquad = 0;
opts_off.objover = novers_self;
[cors_off, objover] = surfermat(Sarr, K, eps, opts_off);
fprintf('Off-diagonal corrections: '); toc;
cors = kron(speye(nobj), cors_self) + cors_off;

Smerge = merge(Sarr);

%% Get rhs and solve
[uinc, gradu_inc] = helm3d.planewave(zk, [1;0;0], Smerge);
dudn_inc = sum(Smerge.n(:,:) .* gradu_inc, 1).';
rhs = -dudn_inc;

sys_app = @(sig) surfermatapply(Sarr, K, sig, eps, objover, cors);
tic; [sig, ~, relres,iters] = gmres(sys_app, rhs, [], eps/10, 1000);
fprintf('GMRES relres=%.2e: ', relres); toc;

%%
% scattered field on z=0 slice
nplot  = 300;
extent = 5;
xx = linspace(-extent, extent, nplot);
[XX, YY] = meshgrid(xx, xx);
targs.r = [XX(:).'; YY(:).'; zeros(1, nplot^2)];

Ks = kernel3d.helm3d('s', zk);
tic; uscat = surferkerneval(Smerge, Ks, sig, targs, eps, []); fprintf('uscat: '); toc;
uscat = reshape(uscat, nplot, nplot);

uinc_slice = reshape(helm3d.planewave(zk, [1;0;0], targs), nplot, nplot);
utot = uinc_slice + uscat;

% Dirichlet trace on surface: u_tot = S_k[sigma] + u_inc
tic; usurf = surferkerneval(Smerge, Ks, sig, Smerge, eps) + uinc; fprintf('usurf: '); toc;

figure(1); clf
h = pcolor(XX, YY, real(utot));
h.EdgeColor = 'none';
colorbar;
title('$\Re(u^{\rm tot})$','Interpreter','latex');
set(gca,'fontsize',14); axis equal tight
hold on; plot(Smerge, real(usurf(:))); hold off
clim([-2,2])