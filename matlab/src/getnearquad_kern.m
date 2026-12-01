function [xmat,nover] = getnearquad_kern(obj, kern, eps, getnearquad, targinfo, opts)
%
%  [xmat, nover] = getnearquad_kern(obj, kern, eps, getnearquad)
%  [xmat, nover] = getnearquad_kern(obj, kern, eps, getnearquad, targinfo)
%  [xmat, nover] = getnearquad_kern(obj, kern, eps, getnearquad, targinfo, opts)
%
%  Compute the near-field quadrature correction matrix for the kernel kern
%  on the surface obj, optionally evaluated at off-surface target points.
%
%  Input arguments:
%    obj          - surfer or chunkie object
%    kern         - kernel function handle or kernel object
%    eps          - quadrature accuracy requested
%    getnearquad  - function handle to the near-field quadrature routine;
%                   returns all prod(opdims)*nquad packed weights
%    targinfo     - (optional) struct with target point information.
%                   Defaults to the self-interaction targets on obj.
%    opts         - (optional) options struct with fields:
%        opts.nover    - oversampling order (default obj.norders+2)
%        opts.subtract - if false, do not subtract the smooth oversampled
%                        quadrature; just return the raw near correction
%                        (default true)
%
%  Output arguments:
%    xmat         - sparse near-field correction matrix (opdims(1)*ntarg x
%                   opdims(2)*npts)
%    nover        - oversampling order

    try
        kernuse = kern.eval;
    catch
        kernuse = kern;
    end

    % Parse opts
    if nargin < 6 || isempty(opts)
        opts = [];
    end
    if ~isfield(opts, 'nover') || isempty(opts.nover)
        nover = obj.norders + 2;
    else
        nover = opts.nover;
    end

    if ~isfield(opts, 'subtract') || isempty(opts.subtract)
        subtract = true;
    else
        subtract = opts.subtract;
    end

    if nargin < 5 || isempty(targinfo)
        targinfo = [];
        targinfo.r = obj.r;
        targinfo.patch_id = obj.patch_id;
        targinfo.uvs_targ = obj.uvs_targ;
        % and the target fields a kernel3d declares, e.g. normals
        if isa(kern, 'kernel3d')
            for field = kern.targ_fields(:).'
                targinfo.(field{1}) = obj.(field{1});
            end
        end
    end

    [ndtarg,ntarg] = size(targinfo.r(:,:));
    
    if isfield(targinfo,'patch_id') || isprop(targinfo,'patch_id')
      patch_id = targinfo.patch_id;
    else
      patch_id = zeros(ntarg,1);
    end
    if isempty(patch_id), patch_id = zeros(ntarg,1); end

    if isfield(targinfo,'uvs_targ') || isprop(targinfo,'uvs_targ')
      uvs_targ = targinfo.uvs_targ;
    else
      uvs_targ = zeros(2,ntarg);
    end
    if isempty(uvs_targ), uvs_targ = zeros(2,ntarg); end

    loc_field = fieldnames(targinfo)';
    loc_field_use = {};
    for i = 1:length(loc_field)
        if mod(size(targinfo.(loc_field{i})(:,:),2), size(targinfo.r(:,:),2)) == 0 && ~isempty(targinfo.(loc_field{i}))
        loc_field_use{length(loc_field_use)+1} = loc_field{i};
        end
    end

    targdim = [];
    for field = loc_field_use
        targdim.(field{1}) = targinfo.(field{1})(:,1);
    end
    % fields a kernel3d declares, sliced along their point axis like the
    % smooth rule, (d, ntarg) or (ntarg, d), e.g. mean_curv (ntarg, 1);
    % raw weights (subtract = false) keep the slice above and only add the
    % declared fields it skipped
    if isa(kern, 'kernel3d')
        for field = kern.targ_fields(:).'
            f = field{1};
            if (isfield(targinfo, f) || isprop(targinfo, f)) && ...
                    (subtract || ~isfield(targdim, f))
                v = first_point(targinfo.(f), ntarg);
                if ~isempty(v), targdim.(f) = v; end
            end
        end
    end
    % probe source at the origin, with the source fields a kernel3d declares
    srcdim = struct('r', [0;0;0]);
    if isa(kern, 'kernel3d')
        for field = kern.src_fields(:).'
            v = first_point(obj.(field{1}), obj.npts);
            if ~isempty(v), srcdim.(field{1}) = v; end
        end
    end
    tmp = kernuse(srcdim, targdim);
    opdims = size(tmp);

    [srcvals,srccoefs,norders,ixyzs,iptype,~] = extract_arrays(obj);
    npatches = obj.npatches;
    npts = obj.npts;

    rsc = getnear(obj, targinfo);

    nnz = length(rsc.col_ind);
    nquad = rsc.iquad(end) - 1;
    wnear = zeros(prod(opdims), nquad);

    iquadtype = 1;

    if nnz > 0
        wnear = getnearquad(npatches,norders,ixyzs, ...
              iptype,npts,srccoefs,srcvals,targinfo,patch_id,uvs_targ,eps,...
              iquadtype,nnz,rsc.row_ptr,rsc.col_ind,rsc.iquad,rsc.rfac0, ...
              nquad);
        if size(wnear, 1) == nquad
            wnear = wnear.';
        end
        % the callback may also return the packed weights as one column
        wnear = reshape(wnear, prod(opdims), nquad);
    end

    if subtract
        % Build the kernel from kern.eval as before (eval wrappers, custom
        % kernels) with the probed opdims, and keep the field lists of a
        % kernel3d so that e.g. target normals reach the smooth rule.
        % wsmth is packed like wnear: rsc_interleave_full is row-major, as
        % unpack_wnear.
        ksm = kernel3d(kernuse);
        ksm.opdims = opdims;
        if isa(kern, 'kernel3d')
            ksm.src_fields = kern.src_fields;
            ksm.targ_fields = kern.targ_fields;
        end
        wsmth = smooth_sparse_quad(ksm, targinfo, obj, rsc.row_ptr, rsc.col_ind, nover);
        wnear = wnear - wsmth;
    end

    xmat = unpack_wnear(obj, rsc, wnear, opdims);


end


function xmat = unpack_wnear(obj,rsc,wnear,opdims)
    npols = obj.ixyzs(2:end)-obj.ixyzs(1:end-1);
    npts_col = npols(rsc.col_ind);

    [nt,~] = size(rsc.row_ptr);
    ntarg = nt-1;
    nrep = zeros(ntarg,1);
    istarts =  rsc.row_ptr(1:end-1);
    iends =  rsc.row_ptr(2:end)-1;
    icol_ind = zeros(sum(npts_col),1);
    isrcinds = cell(obj.npatches,1);
    for i=1:obj.npatches
        isrcinds{i} = obj.ixyzs(i):obj.ixyzs(i+1)-1;
    end

    istart = 1;
    for i=1:ntarg
        nrep(i) = sum(npts_col(istarts(i):iends(i))); 
        iinds = horzcat(isrcinds{rsc.col_ind(istarts(i):iends(i))});
        nelem = length(iinds);
        icol_ind(istart:istart+nelem-1) = iinds;
        istart = istart+nelem;
    end
    irow_ind = repelem((1:ntarg)',nrep);
    irow_indopdim = (1:opdims(1)).' + opdims(1)*(irow_ind(:).'-1);
    icol_indopdim = 0*(1:opdims(1)).' + (icol_ind.');
    irow_indopdim = irow_indopdim(:);
    icol_indopdim = icol_indopdim(:);
    irow_indopdim = 0*(1:opdims(2)).' + (irow_indopdim.');
    icol_indopdim = (1:opdims(2)).' + opdims(2)*(icol_indopdim.'-1);
    irow_indopdim = irow_indopdim(:);
    icol_indopdim = icol_indopdim(:);
   xmat = sparse(irow_indopdim,icol_indopdim, wnear(:), opdims(1)*ntarg, opdims(2)*obj.npts);


end



function v = first_point(A, npts)
% values at the first point of a field, sliced along its point axis like
% slice_field in smooth_sparse_quad: (d, npts) or (npts, d), as a column;
% empty if no dimension matches npts
if ~ismatrix(A), A = A(:,:); end
if size(A, 2) == npts
    v = A(:, 1);
elseif size(A, 1) == npts
    v = A(1, :).';
else
    v = [];
end
end
