function dens_int = interpolate_data(obj, dens, ipatch_ids, uvs_targ)
% INTERPOLATE_DATA interpolates a density on surfer object
%
% dens_int = interpolate_data(obj,dens,ipatch_ids,uvs_targ) interpolates
% dens at the given patch IDs and uvs.

% M = interpolate_data(obj,[],ipatch_ids,uvs_targ) returns the sparse
% interpolation matrix, with size (ntarg,obj.npts).
%
% Input: obj    - a surfer object
%        dens   - (obj.npts,k) or (k,obj.npts) density, or [] for the matrix
%        ipatch_ids - patch IDs of targets, from 1 to obj.npatches
%        uvs_targ - (2,ntarg) parametric coordinates
%
% Output: interpolated values, in the same orientation as dens, or M.
% For column densities dens_int = M*dens; for row densities dens_int = dens*M.'.

ntarg = numel(ipatch_ids);
if ~isnumeric(ipatch_ids) || ~isreal(ipatch_ids) || ...
        any(ipatch_ids(:) < 1 | ipatch_ids(:) > obj.npatches | ...
        ipatch_ids(:) ~= fix(ipatch_ids(:)))
    error('INTERPOLATE_DATA:patch_id', 'Patch IDs must be integers from 1 to %d.', obj.npatches);
end

matrix_only = isempty(dens);
fl = false;
if ~matrix_only
    if ismatrix(dens) && size(dens,1) == obj.npts
        % Columns are densities.
    elseif ismatrix(dens) && size(dens,2) == obj.npts
        dens = dens.';
        fl = true;
    else
        error('INTERPOLATE_DATA:size', 'Density must have obj.npts rows or columns.');
    end
    dens_int = zeros(ntarg,size(dens,2));
end
if ntarg == 0
    if matrix_only, dens_int = sparse(0,obj.npts); end
    if fl, dens_int = dens_int.'; end
    return
end
if ~ismatrix(uvs_targ) || size(uvs_targ,1) ~= 2 || size(uvs_targ,2) ~= ntarg
    error('INTERPOLATE_DATA:uvs_targ', 'Target coordinates must have size (2,ntarg).');
end

% Group targets once, retaining their original row indices.
[ids,perm] = sort(ipatch_ids(:));
first = [1;find(diff(ids) ~= 0)+1;ntarg+1];
patches = ids(first(1:end-1));
ixyzs = obj.ixyzs;
norders = obj.norders(patches);
iptypes = obj.iptype(patches);
[types,representatives,itype] = unique([norders(:),iptypes(:)],'rows');
v2cs = cell(size(types,1),1);
bases = cell(size(types,1),1);

% Patches with the same order and type use the same nodal transform.
for k = 1:size(types,1)
    p = patches(representatives(k));
    src_inds = ixyzs(p):ixyzs(p+1)-1;
    uvs = obj.uvs_targ(:,src_inds);
    switch types(k,2)
        case 1
            bases{k} = @koorn.coefs2vals;
            v2cs{k} = koorn.vals2coefs(types(k,1),uvs);
        case 11
            bases{k} = @polytens.lege.coefs2vals;
            v2cs{k} = polytens.lege.vals2coefs(types(k,1),uvs);
        case 12
            bases{k} = @polytens.cheb.coefs2vals;
            v2cs{k} = polytens.cheb.vals2coefs(types(k,1),uvs);
        otherwise
            error('INTERPOLATE_DATA:iptype', 'Unsupported patch type %d.', types(k,2));
    end
end

if matrix_only
    nentries = sum(diff(first).*(ixyzs(patches+1)-ixyzs(patches)));
    rows = zeros(nentries,1);
    cols = zeros(nentries,1);
    weights = zeros(nentries,1);
    offset = 0;
end
for j = 1:numel(patches)
    p = patches(j);
    src_inds = ixyzs(p):ixyzs(p+1)-1;
    targ_inds = perm(first(j):first(j+1)-1);
    k = itype(j);
    c2v = bases{k}(types(k,1),uvs_targ(:,targ_inds));
    if matrix_only
        block = c2v*v2cs{k};
        inds = offset+(1:numel(block));
        [ii,jj] = ndgrid(targ_inds,src_inds);
        rows(inds) = ii(:);
        cols(inds) = jj(:);
        weights(inds) = block(:);
        offset = offset+numel(block);
    else
        dens_int(targ_inds,:) = c2v*(v2cs{k}*dens(src_inds,:));
    end
end
if matrix_only
    dens_int = sparse(rows,cols,weights,ntarg,obj.npts);
elseif fl
    dens_int = dens_int.';
end

end
