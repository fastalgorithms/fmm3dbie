function [sysmat,objover,rfac] = surferkernevalmat(surferobj,kern, targobj, eps,opts)
%SURFERKERNEVALMAT build evaluation matrix for given kernel, surfer
% description of boundary, and off-surface target points.
%
% Syntax: [sysmat, objover, rfac] = surferkernevalmat(surferobj, kern, targobj, eps, opts)
%
% Input:
%   surferobj - array of surfer objects describing boundary
%   kern      - kernel3d object or vector of kernel3d objects (one per surfer)
%   targobj   - target point description: surfer object, struct with field
%               .r or numeric (3,:) array
%   eps       - quadrature tolerance
%
% Optional input:
%   opts  - options structure
%           opts.nonsmoothonly = (false) return only near-field entries as sparse
%           opts.corrections   = (false) return corrections to smooth rule as sparse
%           opts.ifoversamp    = (1) if 0, skip oversampling
%           opts.ifreturnovers = (1) if 1, objover holds precomputed
%                                oversampled surfers, otherwise just the
%                                oversampling orders
%
% Output:
%   sysmat - evaluation matrix (dense, or sparse if nonsmoothonly/corrections)
%   objover - oversampling info, shaped by opts.ifreturnovers, suitable
%             for passing straight into surferkerneval
%   rfac   - cell(nsurfers,1) of rfac scalars from getquad
%            NaN for blocks where getquad is not called or does not store rfac
%
% Author: Tristan Goodwill

if iscell(surferobj)
    surfers = surferobj;
else
    surfers = num2cell(surferobj(:).',1);
end

if ~isa(kern,'kernel3d')
        error('SURFEREVALMAT: second input kern not of supported type');
end

if nargin < 5, opts = []; end

% Assign appropriate object to targinfo
if isnumeric(targobj)
    targinfo = struct('r', targobj);
else
    targinfo = targobj;
end
onsurf = (isfield(targinfo,'patch_id') || isprop(targinfo,'patch_id')) && ...
    any(targinfo.patch_id(:) > 0);

% get opts from struct if available
nonsmoothonly = false;
if isfield(opts,'nonsmoothonly'), nonsmoothonly = opts.nonsmoothonly; end
corrections = false;
if isfield(opts,'corrections'), corrections = opts.corrections; end
if corrections, nonsmoothonly = true; end
adaptive_correction = true;
if isfield(opts,'adaptive_correction'), adaptive_correction = opts.adaptive_correction; end
ifoversamp = 1;
if isfield(opts,'ifoversamp'), ifoversamp = opts.ifoversamp; end
ifreturnovers = 1;
if isfield(opts,'ifreturnovers'), ifreturnovers = opts.ifreturnovers; end

nsurfers = numel(surfers);

opdims_mat = zeros(2,nsurfers);
lsurfer    = zeros(nsurfers,1);


novers       = cell(nsurfers, 1);
surfers_over = cell(nsurfers, 1);
xinterps     = cell(nsurfers, 1);
rfac         = cell(nsurfers, 1);

for j=1:nsurfers
    lsurfer(j) = surfers{j}.npts;

    if (size(kern) == 1)
        ktmp = kern;
    else
        ktmp = kern(j);
    end
    opdims_mat(:,j) = ktmp.opdims;
    if ismethod(surfers{j},'oversample') && ifoversamp
        novers{j} = ktmp.get_overs_orders(surfers{j},targinfo,eps);
    else
        novers{j} = NaN;
    end
    rfac{j} = NaN;
end
if ~ifoversamp
    for j = 1:nsurfers
        novers{j} = NaN*novers{j};
    end
end

% Assert that opdims(1) is constant across all source blocks and that
% opdims(2) is consistent for each target block.
assert(all(opdims_mat(1,:) == opdims_mat(1,1)), ...
    'SURFEREVALMAT: opdims(1) is not constant across all source blocks');
for j = 1:nsurfers
    assert(opdims_mat(2,j) == opdims_mat(2,j), ...
        'SURFEREVALMAT: opdims(2) is not consistent for block-column %d', j);
end

ntarg   = size(targinfo.r(:,:), 2);
opdim1  = opdims_mat(1,1);

icollocs = zeros(nsurfers+1,1);
icollocs(1) = 1;
for j=1:nsurfers
   icollocs(j+1) = icollocs(j) + lsurfer(j)*opdims_mat(2,j);
end

nrows = ntarg * opdim1;
ncols = icollocs(end)-1;

if (~nonsmoothonly)
    sysmat = zeros(nrows,ncols);
else
    sysmat = sparse(nrows,ncols);
    isysmat = [];
    jsysmat = [];
    vsysmat = [];
end

%% Now build quadratures

for j = 1:nsurfers
    surferj = surfers{j};
    if (surferj.npts < 1 || ntarg < 1)
        sysmat_tmp = [];
        continue
    end

    opdims = opdims_mat(:,j);
    wts = repmat(surferj.wts(:).', opdims(2), 1);
    wts = wts(:).';

    if (size(kern) == 1)
        ktmp = kern;
    else
        ktmp = kern(j);
    end

    targinfoj = targinfo;
    onsurfj = onsurf;
    if onsurf && (isa(targinfo,'surfer') || nsurfers > 1) && ...
            ~isequal(targinfo,surferj)
        if isa(targinfo,'surfer')
            targinfoj = struct('r',targinfo.r,'n',targinfo.n, ...
                'du',targinfo.du,'dv',targinfo.dv);
            for field = ktmp.targ_fields(:).'
                targinfoj.(field{1}) = targinfo.(field{1});
            end
        end
        % Patch IDs and coordinates must refer to the current source.
        [xyz,pid,uv,dists,flags] = get_closest_pts(surferj, ...
            struct('r',targinfoj.r(:,:)), ...
            struct('tol',1e-13));
        rscale = max(abs([xyz;targinfoj.r(:,:)]),[],1).';
        valid = flags(:) == 0 & pid(:) > 0;
        rscale(valid) = max(rscale(valid),surferj.rads(pid(valid)));
        on = valid & dists(:) <= 2^-44*rscale;
        targinfoj.patch_id = -ones(ntarg,1);
        targinfoj.patch_id(on) = pid(on);
        targinfoj.uvs_targ = uv;
        onsurfj = any(on);
    end

    noversj = novers{j};
    if ismethod(surferj,'oversample') && ~any(isnan(noversj))
        [surferjover, xraw] = surferj.oversample(noversj);
    else
        novers{j} = NaN;
        surferjover = surferj;
        xraw = speye(surferj.npts);
    end
    xinterp = kron(xraw, eye(opdims(2)));
    surfers_over{j} = surferjover;
    xinterps{j}     = xinterp;

    wtsover = repmat(surferjover.wts(:).', opdims(2), 1);
    wtsover = wtsover(:).';

    if (~nonsmoothonly)
        if onsurfj
            sysmat_tmp = (ktmp.eval_mask(surferjover,targinfoj).*wtsover)*xinterp;
        else
            sysmat_tmp = (ktmp.eval(surferjover,targinfoj).*wtsover)*xinterp;
        end
    end

    if adaptive_correction && ~isempty(ktmp.getquad)
        sysmat_quad = ktmp.getquad(surferj,eps,targinfoj);
        if corrections
            [rp, ci] = get_rsc_pattern(surferj, sysmat_quad, opdims);
            sysmat_smth = smooth_sparse_quad(ktmp, targinfoj, surferj, rp, ci, {surferjover, xinterp});
            sysmat_quad = sysmat_quad-sysmat_smth;
        end

        if (~nonsmoothonly)
            inds = abs(sysmat_quad(:))>0;
            sysmat_tmp(inds) = sysmat_quad(inds);
        else
            sysmat_tmp = sysmat_quad;
        end
    end

    if (~nonsmoothonly)
        icolinds = icollocs(j):(icollocs(j+1)-1);
        sysmat(1:nrows,icolinds) = sysmat_tmp;
    else
        if adaptive_correction && ~isempty(ktmp.getquad)
            [isys,jsys,vsys] = find(sysmat_tmp);
            isysmat = [isysmat;isys];
            jsysmat = [jsysmat;jsys+icollocs(j)-1];
            vsysmat = [vsysmat;vsys];
        end
    end

end


if (nonsmoothonly)
    sysmat = sparse(isysmat,jsysmat,vsysmat,nrows,ncols);
end

if ifreturnovers
    objover = {surfers_over, xinterps};
else
    objover = novers;
end
end
