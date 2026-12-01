function [Kpxy, nbr] = proxyfun(surfers, kern, targs, proxy, varargin)
%PROXYFUN  FLAM proxy function for kernels defined on arrays of surfers.
%
% pxyfun = @(varargin) byindex.proxyfun(surfers, kern, targs, proxy, varargin{:});
%
% The FLAM arguments are passed through varargin, so the same handle works
% for every FLAM routine:
%
%   [Kpxy, nbr] = pxyfun(x, slf, nbr, l, ctr)            % rskelf
%   [Kpxy, nbr] = pxyfun(rc, rx, cx, slf, nbr, l, ctr)    % rskel, ifmm
%   pxyfunlvl   = pxyfun(lvl)                             % opts.proxybylevel
%
% The last form is used by the fastalgorithms fork of FLAM with
% opts.proxybylevel = true, and rebuilds the proxy surface for that level.
%
% The proxy shells are stretched with FLAM's boxes, so a box l and its
% neighbors are a unit cube and its neighbors in x./l. proxy is either one
% surface from byindex.proxy_points, used for boxes of the same shape, or
% the table of FLAM's levels from byindex.flamfuns. Other box shapes are
% an error.
%
% Matrix indices follow byindex.kernbyindex (targs = []) or
% byindex.kernbyindexeval (off-surface targs).
%
% Input:
%   surfers - surfer object or array of surfer objects. Sources, and also
%             targets if targs is empty.
%   kern    - kernel3d object. If targs is empty, scalar or
%             nsurfers x nsurfers; otherwise as in byindex.kernbyindexeval.
%   targs   - [] for on-surface matrices, or off-surface targets as in
%             byindex.kernbyindexeval
%   proxy   - proxy surface from byindex.proxy_points, or funs.proxy
%             from byindex.flamfuns. Optional fields:
%     proxy.kern_out - (kern) kernel from slf to the proxies, spanning
%                      the far field of kern
%     proxy.kern_in  - (kern) kernel from the proxies to slf, likewise
%     proxy.l2scale  - (false) use sqrt weights at sources, targets and
%                      proxies. Target weights are one when not provided.
%
%   FLAM arguments:
%   x, rx, cx - point for each row/column index
%   rc        - 'c' to compress columns (sources), 'r' to compress rows
%               (targets)
%   slf       - indices in the current box
%   nbr       - indices in the neighboring boxes
%   l         - box size, scalar or one size per dimension
%   ctr       - box center
%   lvl       - tree level
%
% Output:
%   Kpxy - interactions of slf with the proxy points, one copy of them per
%          block row of kern_out (rc = 'c') or column of kern_in (rc = 'r'):
%            rc = 'c': slf sources to proxy targets
%            rc = 'r': proxy sources (weighted by proxy.w) to slf targets
%          For lvl, the proxy function for that level.
%   nbr  - nbr without the indices outside the proxy surface

% Proxy function for level lvl, rebuilding the surface for levels below
% the one it was built for (proxy.lvl, default 1, for a single surface)
if numel(varargin) == 1
    lvl = varargin{1};
    p = proxy;
    kp = kern;
    if isfield(p, 'kern_out'), kp = p.kern_out; end
    searchopts = p.opts;
    if isfield(p, 'kern_in'), searchopts.kern_in = p.kern_in; end
    if isfield(p, 'lvls')
        if lvl <= size(p.lvls, 2) && p.isurf(lvl) > 0 && p.surflvl(p.isurf(lvl)) < lvl
            p.surf{end+1}  = byindex.proxy_points(kp, p.leff(:, lvl), p.eps, searchopts);
            p.surflvl(end+1) = lvl;
            p.isurf(lvl)   = numel(p.surf);
        end
    else
        lvl0 = 1;
        if isfield(p, 'lvl'), lvl0 = p.lvl; end
        if lvl > lvl0
            p = byindex.proxy_points(kp, proxy.width/2^(lvl-1), proxy.eps, searchopts);
            for f = intersect(fieldnames(proxy), {'kern_out', 'kern_in', 'l2scale'}).'
                p.(f{1}) = proxy.(f{1});
            end
        end
    end
    Kpxy = @(varargin) byindex.proxyfun(surfers, kern, targs, p, varargin{:});
    nbr = [];
    return
end

l2scale = false;
if isfield(proxy, 'l2scale'), l2scale = proxy.l2scale; end
ifaddtrans = false;
if numel(varargin) == 5
    [rx, slf, nbr, l, ctr] = varargin{:};
    cx = rx;
    rc = 'c';
    ifaddtrans = proxy.ifaddtrans;
elseif numel(varargin) == 7
    [rc, rx, cx, slf, nbr, l, ctr] = varargin{:};
else
    error('BYINDEX.PROXYFUN: expected 1, 5 or 7 FLAM arguments, got %d', ...
        numel(varargin));
end

nsurfers = length(surfers);
if isempty(targs)
    targs = surfers;
elseif isnumeric(targs)
    targs = struct('r', targs);
end
nrow = numel(targs);

% opdims_mat(:, irow, isrc), irow over block rows
if numel(kern) == 1
    opdims_mat = repmat(kern.opdims(:), 1, nrow, nsurfers);
else
    kern = reshape(kern, nrow, nsurfers);
    opdims_mat = reshape([kern.opdims], 2, nrow, nsurfers);
end
% Kernels at the proxies. nout(k) is the number of rows per proxy point
% of block row k of kout, and nin(k) the columns of block column k of kin,
% counting a one-component kernel once per component of kern.
kout = kern;
kin  = kern;
if isfield(proxy, 'kern_out'), kout = proxy.kern_out; end
if isfield(proxy, 'kern_in'),  kin  = proxy.kern_in;  end
if size(kout, 2) ~= 1 && size(kout, 2) ~= nsurfers
    error('BYINDEX:proxyfun:proxyKernel', 'BYINDEX.PROXYFUN: kern_out needs one block column, or one per source surfer');
end
if size(kin, 1) ~= 1 && size(kin, 1) ~= nrow
    error('BYINDEX:proxyfun:proxyKernel', 'BYINDEX.PROXYFUN: kern_in needs one block row, or one per target group');
end
nout = zeros(size(kout, 1), nsurfers);
for j = 1:nsurfers
    for k = 1:size(kout, 1)
        od = kout(k, min(j, end)).opdims;
        if od(2) ~= 1 && od(2) ~= opdims_mat(2, 1, j)
            error('BYINDEX:proxyfun:proxyKernel', 'BYINDEX.PROXYFUN: kern_out(%d,%d) needs %d source components, or one', ...
                k, j, opdims_mat(2, 1, j));
        end
        nout(k, j) = od(1)*(1 + (od(2) == 1)*(opdims_mat(2, 1, j) - 1));
    end
end
nin = zeros(nrow, size(kin, 2));
for i = 1:nrow
    for k = 1:size(kin, 2)
        od = kin(min(i, end), k).opdims;
        if od(1) ~= 1 && od(1) ~= opdims_mat(1, i, 1)
            error('BYINDEX:proxyfun:proxyKernel', 'BYINDEX.PROXYFUN: kern_in(%d,%d) needs %d target components, or one', ...
                i, k, opdims_mat(1, i, 1));
        end
        nin(i, k) = od(2)*(1 + (od(1) == 1)*(opdims_mat(1, i, 1) - 1));
    end
end
if any(nout ~= nout(:, 1), 'all') || any(nin ~= nin(1, :), 'all')
    error('BYINDEX:proxyfun:proxyKernel', 'BYINDEX.PROXYFUN: each proxy block needs the same components for every surfer');
end
nout = nout(:, 1);
nin  = nin(1, :);

% Row and column offsets
irowlocs = ones(nrow+1, 1);
icollocs = ones(nsurfers+1, 1);
for k = 1:nsurfers
    icollocs(k+1) = icollocs(k) + surfers(k).npts * opdims_mat(2, 1, k);
end
for k = 1:nrow
    irowlocs(k+1) = irowlocs(k) + size(targs(k).r(:,:), 2) * opdims_mat(1, k, 1);
end

% Surface for this box: from the table by FLAM's box size, or the given
% one. leff is l, except that sides FLAM never split may be longer. In 2D
% (FLAM's points have two rows) the proxies are rings in the plane z = 0.
dim = numel(ctr);
l = l(:) .* ones(dim, 1);
if isfield(proxy, 'lvls')
    k = find(all(abs(proxy.lvls - l) <= 1e-10*max(l), 1), 1);
    if isempty(k)
        error(['BYINDEX.PROXYFUN: box size %s is not one of FLAM''s levels ' ...
            'from byindex.flamfuns; pass FLAM the same points and no opts.ext'], ...
            mat2str(l.', 4));
    end
    leff = proxy.leff(:, k);
    p = proxy.surf{proxy.isurf(k)};
else
    leff = l;
    p = proxy;
end
if any(abs(leff/max(leff) - p.width/max(p.width)) > 1e-8)
    error('BYINDEX.PROXYFUN: box shape %s does not match the proxy surface %s', ...
        mat2str(leff.'/max(leff), 4), mat2str(p.width.'/max(p.width), 4));
end

% Scale proxy points/weights (lengths on rings, areas on shells)
sc = max(leff)/max(p.width);
pxy = [];
pxy.r = p.r*sc + [ctr(:); zeros(3-dim, 1)];
pxy.n = p.n;
pxy.du = p.du*sc;
pxy.dv = p.dv*sc^(dim-2);
if isfield(p, 'd'), pxy.d = p.d*sc; end
pxy.mean_curv = zeros(size(p.r, 2), 1);
pw = p.w*sc^(dim-1);
npxy = size(pxy.r, 2);

% Keep only the neighbors inside the proxy surface. For rc = 'c' these
% are rows, for rc = 'r' columns.
if rc == 'c'
    xnbr = rx(:, nbr);
else
    xnbr = cx(:, nbr);
end
nbr = nbr(vecnorm((xnbr - ctr(:))./leff, 2, 1) < p.radius);

% Sources in slf -> proxy targets, one copy of the proxy points per block
% row of kout
if rc == 'c'
    prow = [0; cumsum(npxy*nout)] + 1;
    Kpxy = zeros(prow(end)-1, length(slf));

    for isrc = 1:nsurfers
        srfj = surfers(isrc);
        f_col = slf >= icollocs(isrc) & slf < icollocs(isrc+1);
        if ~any(f_col), continue; end
        opdims_src = opdims_mat(2, 1, isrc);
        [juni, ijuni2] = decode(double(slf(f_col)) - icollocs(isrc), opdims_src);

        wsrc = repmat(srfj.wts(juni).', opdims_src, 1);
        wsrc = wsrc(:).';

        srcp = ptinfo(srfj, juni, unique([{}, kout(:, min(isrc, end)).src_fields]));

        for irow = 1:size(kout, 1)
            ktmp = kout(irow, min(isrc, end));
            matuni = ktmp.eval(srcp, pxy);
            if ktmp.opdims(2) == 1, matuni = kron(matuni, eye(opdims_src)); end
            if l2scale
                matuni = repelem(sqrt(pw(:)), nout(irow)).*matuni.*sqrt(wsrc);
            else
                matuni = matuni .* wsrc;
            end
            Kpxy(prow(irow):prow(irow+1)-1, f_col) = matuni(:, ijuni2);
        end
    end
end

% Proxy sources -> targets in slf, one copy of the proxy points per block
% column of kin
if rc == 'r' || ifaddtrans
    pcol = [0, cumsum(npxy*nin)] + 1;
    Ktrg = zeros(length(slf), pcol(end)-1);

    for irow = 1:nrow
        f_row = slf >= irowlocs(irow) & slf < irowlocs(irow+1);
        if ~any(f_row), continue; end
        opdims_trg = opdims_mat(1, irow, 1);
        [iuni, iiuni2] = decode(double(slf(f_row)) - irowlocs(irow), opdims_trg);

        targinfo = ptinfo(targs(irow), iuni, unique([{}, kin(min(irow, end), :).targ_fields]));
        if l2scale
            wtarg = ones(numel(iuni),1);
            if isfield(targs(irow), 'wts') || isprop(targs(irow), 'wts')
                w = targs(irow).wts(:);
                wtarg = sqrt(w(iuni));
            end
            wtarg = repelem(wtarg, opdims_trg);
        end

        for isrc = 1:size(kin, 2)
            ktmp = kin(min(irow, end), isrc);
            matuni = ktmp.eval(pxy, targinfo);
            if ktmp.opdims(1) == 1, matuni = kron(matuni, eye(opdims_trg)); end
            if l2scale
                matuni = wtarg.*matuni.*repelem(sqrt(pw(:).'), nin(isrc));
            else
                matuni = matuni .* repelem(pw(:).', nin(isrc));
            end
            Ktrg(f_row, pcol(isrc):pcol(isrc+1)-1) = matuni(iiuni2, :);
        end
    end

    if rc == 'r'
        Kpxy = Ktrg;
    else
        Kpxy = [Kpxy; Ktrg.'];
    end
end

end


function [uni, ind] = decode(k, opdim)
% Zero-based dof indices k -> unique points uni, and the row/col of each
% dof in the matrix over (uni, components)
k = k(:);
pts = floor(k/opdim) + 1;
[uni, ~, iuni] = unique(pts);
ind = (iuni - 1)*opdim + (k - (pts - 1)*opdim) + 1;
end


function info = ptinfo(obj, pts, fields)
% Point info at pts. Fields may be stored as (:, npts), (:, k, nch) as in
% chunkers, or (npts, :).
npts = size(obj.r(:,:), 2);
info = [];
info.r = obj.r(:, pts);
for k = 1:numel(fields)
    f = fields{k};
    A = obj.(f);
    if size(A(:,:), 2) == npts
        info.(f) = A(:, pts);
    elseif size(A, 1) == npts
        info.(f) = A(pts, :).';
    else
        error('BYINDEX: no dimension of field %s matches npts', f);
    end
end
end
