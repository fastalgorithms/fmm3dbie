test_interpolate_data0();
test_interpolation_matrix();
test_mixed_interpolation();
test_invalid_patch_ids();

function test_interpolate_data0()

iseed = 319;
rng(iseed);

S = geometries.disk([],[],[3 3 3],8,1);
dens = [eval_gauss(S.r(1,:),S.r(2,:)) eval_gauss(S.r(2,:),S.r(1,:)).^2];

ipatchids = randi(S.npatches,[4,1]);
uvs_targ = [0.1 0.8; 0.3 0.5; 0.7 0.1; 0.24 0.31].';

xs = S.interpolate_data(S.r(1,:),ipatchids,uvs_targ);
ys = S.interpolate_data(S.r(2,:),ipatchids,uvs_targ);
vals = S.interpolate_data(dens,ipatchids,uvs_targ);

vals2 = [eval_gauss(xs,ys) eval_gauss(xs,ys).^2];

assert(vecnorm( vals(:) - vals2(:) ) < 1e-9)

S = geometries.disk([],[],[3 3 3],8,11);

iseed = 312;
rng(iseed);
dens = [eval_gauss(S.r(1,:),S.r(2,:)) eval_gauss(S.r(2,:),S.r(1,:)).^2].';

ipatchids = randi(S.npatches,[4,1]);

xs = S.interpolate_data(S.r(1,:),ipatchids,uvs_targ);
ys = S.interpolate_data(S.r(2,:),ipatchids,uvs_targ);
vals = S.interpolate_data(dens,ipatchids,uvs_targ);

vals2 = [eval_gauss(xs,ys) eval_gauss(xs,ys).^2].';

assert(vecnorm( vals(:) - vals2(:) ) < 1e-9)

S = geometries.disk([],[],[3 3 3],8,12);

iseed = 312;
rng(iseed);
dens = [eval_gauss(S.r(1,:),S.r(2,:)) eval_gauss(S.r(2,:),S.r(1,:)).^2];

xs = S.interpolate_data(S.r(1,:),ipatchids,uvs_targ);
ys = S.interpolate_data(S.r(2,:),ipatchids,uvs_targ);
vals = S.interpolate_data(dens,ipatchids,uvs_targ);

vals2 = [eval_gauss(xs,ys) eval_gauss(xs,ys).^2];

assert(vecnorm( vals(:) - vals2(:) ) < 1e-9)


end

function test_interpolation_matrix()
% Sparse interpolation preserves target order and both density layouts.

rng(463);
uv = [0.2 0.6 0.1 0.25 0.3 0.15; 0.15 0.2 0.7 0.35 0.1 0.6];
for iptype = [1,11,12]
    S = geometries.square([2,1],3,iptype);
    ids = [S.npatches;1;S.npatches;2;1;2];
    check_interpolation_matrix(S,ids,uv);
end
end


function test_mixed_interpolation()
% The transform cache distinguishes patch orders as well as patch types.

S1 = slicesurfer(geometries.square(1,2,1),1);
S2 = geometries.square(1,3,11) + [3;0;0];
S3 = slicesurfer(geometries.square(1,4,1),1) + [0;3;0];
S4 = geometries.square(1,3,12) + [3;3;0];
S = merge([S1,S2,S3,S4]);
ids = [4,1,3,2,3,1,4,2];
uv = [0.2 0.6 0.1 0.25 0.3 0.15 0.4 0.1; ...
      0.15 0.2 0.7 0.35 0.1 0.6 0.2 0.4];
check_interpolation_matrix(S,ids,uv);
end


function check_interpolation_matrix(S,ids,uv)
M = S.interpolate_data([],ids,uv);
ntarg = numel(ids);
assert(issparse(M) && isequal(size(M),[ntarg,S.npts]), 'interpolation matrix size or storage');
[rows,cols] = find(M);
assert(all(S.patch_id(cols) == reshape(ids(rows),[],1)), 'interpolation used another patch');
assert(norm(M*ones(S.npts,1)-ones(ntarg,1)) < 1e-12, 'constant interpolation');

dens = complex(randn(S.npts,3),randn(S.npts,3));
vals = S.interpolate_data(dens,ids,uv);
ref = M*dens;
assert(isequal(size(vals),[ntarg,3]), 'column density interpolation size');
assert(norm(vals-ref,'fro') < 1e-12*max(1,norm(ref,'fro')), 'column density interpolation');
vals = S.interpolate_data(dens.',ids,uv);
ref = dens.'*M.';
assert(isequal(size(vals),[3,ntarg]), 'row density interpolation size');
assert(norm(vals-ref,'fro') < 1e-12*max(1,norm(ref,'fro')), 'row density interpolation');

Mself = S.interpolate_data([],S.patch_id,S.uvs_targ);
ref = S.r.';
assert(norm(Mself*ref-ref,'fro') < 1e-12*max(1,norm(ref,'fro')), 'own-node matrix interpolation');
vals = S.interpolate_data(S.r,S.patch_id,S.uvs_targ);
assert(norm(vals-S.r,'fro') < 1e-12*max(1,norm(S.r,'fro')), 'own-node direct interpolation');
end


function test_invalid_patch_ids()
% Invalid patch IDs fail instead of leaving uninitialized target rows.

S = geometries.square(1,3,11);
uv = [0.2,0.3;0.1,0.4];
for bad = [0,-1,S.npatches+1,1.5]
    for dens = {[],ones(S.npts,1)}
        caught = false;
        try
            S.interpolate_data(dens{1},[1;bad],uv);
        catch
            caught = true;
        end
        assert(caught, 'invalid interpolation patch ID was accepted');
    end
end
end


function val = eval_gauss(x,y)
    val = exp(-x(:).^2 - y(:).^2);
end
