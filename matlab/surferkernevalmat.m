function [sysmat,objover] = surferkernevalmat(surferobj,kern, targobj, eps,opts)
%SURFERKERNEVALMAT build evaluation matrix for given kernel, surfer
% description of boundary, and off-surface target points.
%
% Syntax: [sysmat, objover] = surferkernevalmat(surferobj, kern, targobj, eps, opts)
%
% Input:
%   surferobj - array of surfer objects describing boundary
%   kern      - kernel3d object or vector of kernel3d objects (one per surfer)
%   targobj   - target point description: surfer object, struct with field
%               .r or numeric (3,:) array. Targets on a surfer need
%               patch_id and uvs_targ; which surfer they are on is
%               determined by checking if they are within
%               max(eps*(surfer radius), 1e-10*(patch radius)) of it.
%   eps       - quadrature tolerance
%
% Optional input:
%   opts  - options structure
%           opts.nonsmoothonly = (false) return only near-field entries as sparse
%           opts.corrections   = (false) return corrections to smooth rule as sparse
%           opts.adaptive_correction = (true) if false, skip the near-field
%                                quadrature and identity terms
%           opts.forcesmooth   = (false) smooth rule only, without identity
%                                terms; overrides adaptive_correction
%           opts.ifoversamp    = (1) if 0, skip oversampling
%           opts.objover       = ([]) custom oversampling orders: a vector,
%                                or a cell per source surfer
%           opts.ifreturnovers = (1) if 1, objover holds precomputed
%                                oversampled surfers, otherwise just the
%                                oversampling orders
%
% Output:
%   sysmat - evaluation matrix (dense, or sparse if nonsmoothonly/corrections)
%   objover - oversampling info, shaped by opts.ifreturnovers, suitable
%             for passing straight into surferkerneval
%
% Author: Tristan Goodwill

if iscell(surferobj)
    surfers = surferobj;
else
    surfers = num2cell(surferobj(:).',1);
end

if ~isa(kern,'kernel3d')
        error('SURFERKERNEVALMAT: second input kern not of supported type');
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
if isfield(opts,'forcesmooth') && opts.forcesmooth, adaptive_correction = false; end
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
objover_in = [];
if isfield(opts,'objover'), objover_in = opts.objover; end
if iscell(objover_in) && numel(objover_in) == 2 && ~isnumeric(objover_in{1})
    % precomputed oversampled surfers: use their orders
    so = objover_in{1};
    if ~iscell(so), so = num2cell(so); end
    objover_in = cellfun(@(s) s.norders(:), so(:), 'UniformOutput', false);
end
if ~iscell(objover_in) && ~isempty(objover_in)
    objover_in = {objover_in(:)};
end
if isscalar(objover_in)
    objover_in = repmat(objover_in, nsurfers, 1);
end

for j=1:nsurfers
    lsurfer(j) = surfers{j}.npts;

    if numel(kern) == 1
        ktmp = kern;
    else
        ktmp = kern(j);
    end
    opdims_mat(:,j) = ktmp.opdims;
    if ~isempty(objover_in)
        novers{j} = objover_in{j};
    elseif ismethod(surfers{j},'oversample') && ifoversamp
        novers{j} = ktmp.get_overs_orders(surfers{j},targinfo,eps);
    else
        novers{j} = NaN;
    end
end
if ~ifoversamp
    for j = 1:nsurfers
        novers{j} = NaN*novers{j};
    end
end

% All source blocks write to the same target rows, so opdims(1) must agree.
assert(all(opdims_mat(1,:) == opdims_mat(1,1)), ...
    'SURFERKERNEVALMAT: opdims(1) is not constant across all source blocks');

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

matched = false(ntarg,1);   % on-surface targets that lie on some source
for j = 1:nsurfers
    surferj = surfers{j};
    if ntarg < 1, continue, end

    opdims = opdims_mat(:,j);

    if numel(kern) == 1
        ktmp = kern;
    else
        ktmp = kern(j);
    end

    targinfoj = targinfo;
    onsurfj = onsurf;
    if onsurf && ~isequal(targinfo,surferj)
        % keep patch_id/uvs_targ only for targets that lie on surferj there
        if isa(targinfo,'surfer')
            targinfoj = struct('r', targinfo.r(:,:));
            fields = ktmp.targ_fields;
            if isempty(fields), fields = {}; end
            for f = union({'n','du','dv'}, fields(:).')
                targinfoj.(f{1}) = targinfo.(f{1});
            end
        end
        pin = targinfo.patch_id(:);
        targinfoj.patch_id = -ones(ntarg,1);
        targinfoj.uvs_targ = targinfo.uvs_targ(:,:);
        cand = find(pin > 0 & pin <= surferj.npatches);
        if ~isempty(cand)
            xi = interpolate_data(surferj, surferj.r(:,:), pin(cand), ...
                targinfoj.uvs_targ(:,cand));
            rt = targinfoj.r(:,:);   % (2,nt) for targets in the plane
            rsurf = norm(max(surferj.r(:,:),[],2) - min(surferj.r(:,:),[],2))/2;
            on = vecnorm(xi(1:size(rt,1),:) - rt(:,cand)).' <= ...
                max(eps*rsurf, 1e-10*surferj.rads(pin(cand)));
            targinfoj.patch_id(cand(on)) = pin(cand(on));
        end
        onsurfj = any(targinfoj.patch_id > 0);
    end
    if onsurfj, matched = matched | targinfoj.patch_id(:) > 0; end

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

    sysmat_tmp = [];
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

    % identity term D(x)*sigma(x) at on-surface targets, as in surfermat,
    % with sigma interpolated to x
    if adaptive_correction && onsurfj && isa(ktmp.diag, 'function_handle')
        m = opdims(1); n = opdims(2);
        on = find(targinfoj.patch_id(:) > 0);
        Dp = permute(reshape(ktmp.diag(targinfoj), m, ntarg, n), [1 3 2]);
        [A, B, P] = ndgrid(1:m, 1:n, 1:numel(on));
        Dblk = sparse((on(P(:))-1)*m + A(:), (P(:)-1)*n + B(:), ...
            reshape(Dp(:,:,on), [], 1), m*ntarg, n*numel(on));
        M = interpolate_data(surferj, [], targinfoj.patch_id(on), ...
            targinfoj.uvs_targ(:,on));
        if isempty(sysmat_tmp), sysmat_tmp = sparse(nrows, n*surferj.npts); end
        sysmat_tmp = sysmat_tmp + Dblk*kron(M, speye(n));
    end

    if (~nonsmoothonly)
        icolinds = icollocs(j):(icollocs(j+1)-1);
        sysmat(1:nrows,icolinds) = sysmat_tmp;
    elseif ~isempty(sysmat_tmp)
        [isys,jsys,vsys] = find(sysmat_tmp);
        isysmat = [isysmat;isys];
        jsysmat = [jsysmat;jsys+icollocs(j)-1];
        vsysmat = [vsysmat;vsys];
    end

end


if onsurf && any(targinfo.patch_id(:) > 0 & ~matched)
    warning('SURFERKERNEVALMAT:patchid', ['%d targets have patch_id > 0 but do ' ...
        'not lie on any source surfer at (patch_id, uvs_targ); they are ' ...
        'treated as off-surface.'], nnz(targinfo.patch_id(:) > 0 & ~matched));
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

