classdef kernel3d
%KERNEL3D   Integral operator kernel on surfers.
%
%   A kernel3d object describes one integral operator: its kernel
%   values, near-singular quadrature, FMM, and an optional identity
%   term. A matrix of kernel3d objects describes a block system, with
%   K(i,j) acting from surfer j to surfer i.
%
%   Constructors (see e.g. "help kernel3d.helm3d" for the types):
%      kernel3d('lap',  type, [coefs])      Laplace
%      kernel3d('helm', type, zk, [coefs])  Helmholtz
%      kernel3d('stok', type, [coefs])      Stokes
%      kernel3d('em',   type, zk, [alpha])  Maxwell; alpha is required
%                                           for 'nrccie-bc'
%      kernel3d('bel',  type, [zk])         Beltrami; the remainder
%                                           types include the identity term
%      kernel3d('lap2d', type, [coefs])     2D Laplace, surfer in z = 0
%      kernel3d('helm2d', type, zk, [coefs])
%                                           2D Helmholtz, surfer in z = 0
%      kernel3d('flex2d', type, zk, [nu])   2D plate, surfer in z = 0
%      kernel3d(@green, type, ...)          radial Green's function
%      kernel3d('radpp', @green, rmax, type) fit of a radial Green's
%                                           function
%      kernel3d('eye', [D])                 identity term D*sigma(x)
%      kernel3d('zero', [m n])              zero
%      kernel3d('ones', m, n)               constant
%      kernel3d(@f)                         custom kernel with eval = f;
%                                           set getquad, fmm, and
%                                           get_overs_orders as needed
%
%   Jumps:
%   Kernels give the principal value on the surface, without any jump.
%   The jump terms can be added explicitly with kernel3d('eye'). For
%   example, the boundary operator for an exterior Neumann problem is
%      kernel3d('lap', 'sp') + kernel3d('eye', -0.5)
%
%   Kernels support many common operations, such as arithmetic:
%      K1 + K2, K1 - K2, c*K, A.*K, M*K, K*N (see KERNEL3D/MTIMES)
%   and assembly into block systems:
%      K = [K11 K12; K21 K22]
%   Laplace, Helmholtz, radgreen, and radpp kernels also support target
%   derivatives:
%      grad(K), normaltrace(K)
%
%   Densities and outputs are interleaved by point: for opdims = [m n],
%   component a of target i is row (i-1)*m + a.
%
%   Properties (nt targets, ns sources):
%      opdims       [m n], outputs per target and inputs per source
%      eval         @(src, targ) -> (m*nt x n*ns) kernel values
%      getquad      @(S, eps, targ, opts) -> sparse near-field
%                   quadrature, replacing the smooth rule
%      fmm          @(eps, src, targ, sigma) -> potential of the
%                   density sigma
%      diag         [] or @(targ) -> (m*nt x n) identity blocks,
%                   typically built by kernel3d('eye')
%      kernel_order -1, 0 or 1, like S, D or D'; used to choose
%                   oversampling
%      get_overs_orders  (hidden) @(S, targ, eps) -> (npatches x 1)
%                   oversampling orders for the smooth rule
%      src_fields, targ_fields  fields eval needs besides r, e.g. {'n'}
%      name, type   strings identifying the kernel
%
%   Methods:
%      eval_mask    K.eval_mask(src, targ), eval with coincident
%                   source and target points set to zero
%
%   See also SURFERMAT, SURFERMATAPPLY, SURFERMATSOLVE, SURFERKERNEVAL,
%   SURFERKERNEVALMAT, KERNEL3D.EYE, KERNEL3D.RADGREEN.
%
    properties

        name           % Name of the kernel
        type           % Type of the kernel
        eval           % Function handle for kernel evaluation
        getquad        % Function handle to get quadrature corrections
        fmm            % Function handle for FMM call
        kernel_order   % Kernel order: -1 (single layer), 0 (double layer), 1 (derivative of double layer)
        opdims = [0 0] % Dimension of the operator [m n]
        src_fields     % Ptinfo fields required at sources, i.e. {'n'} for double layer
                       % the location 'r' is implicitly added
        targ_fields    % Ptinfo fields required at targets
                       % the location 'r' is implicitly added
        diag = []      % Identity/self term: @(t) -> (opdims(1)*nt x opdims(2)), or []

    end

    properties (Hidden = true)
        zk      = 0    % Wavenumber for oversampling purposes (largest wavenumber in the probelm)
        ifcomplex = 0  % 0 = real-valued kernel, 1 = complex-valued kernel
        get_overs_orders % Function handle to get oversampling orders
        isnan  = false % Boolean, true for NaN kernels
        iszero = false % Boolean, true for zero kernels
        params         % Structure of kernel parameters
    end
    methods

        function obj = kernel3d(kern, varargin)

            if ( nargin < 1 )
                return
            end

            if ( isa(kern, 'string') || isa(kern, 'char') )
                switch lower(kern)
                    case {'laplace', 'lap', 'l'}
                        obj = kernel3d.lap3d(varargin{:});
                    case {'helmholtz', 'helm', 'h'}
                        obj = kernel3d.helm3d(varargin{:});
                    case {'maxwell', 'em3d', 'em'}
                        obj = kernel3d.em3d(varargin{:});
                    case {'stokes', 'stok3d', 'stok'}
                        obj = kernel3d.stok3d(varargin{:});
                    case {'beltrami', 'belpde', 'bel'}
                        obj = kernel3d.belpde(varargin{:});
                    case {'radpp'}
                        obj = kernel3d.radpp(varargin{:});
                    case {'z', 'zero', 'zeros'}
                        if ~isempty(varargin)
                            obj = kernel3d.zeros(varargin{1});
                        else
                            obj = kernel3d.zeros();
                        end
                    case {'lap2d'}
                        obj = kernel3d.lap2d(varargin{:});
                    case {'helm2d'}
                        obj = kernel3d.helm2d(varargin{:});
                    case {'flex2d', 'plate'}
                        obj = kernel3d.flex2d(varargin{:});
                    case {'eye', 'identity'}
                        obj = kernel3d.eye(varargin{:});
                    case {'o', 'one', 'ones'}
                        if ~isempty(varargin)
                            obj = kernel3d.ones(varargin{:});
                        else
                            obj = kernel3d.ones();
                        end
                    otherwise
                        error('KERNEL3D: kernel ''%s'' not found.', kern);
                end
            elseif ( isa(kern, 'function_handle') && ~isempty(varargin) )
                % radial Green's function and a type, see KERNEL3D.RADGREEN
                obj = kernel3d.radgreen(kern, varargin{:});
            elseif ( isa(kern, 'function_handle') )
                obj.eval = kern;
                try
                    s = []; s.r = randn(3,1); s.n = randn(3,1);
                    s.du = randn(3,1); s.dv = randn(3,1);
                    s.d = randn(3,1); s.d2 = randn(3,1);
                    t = []; t.r = randn(3,1); t.n = randn(3,1);
                    t.du = randn(3,1); t.dv = randn(3,1);
                    t.d = randn(3,1); t.d2 = randn(3,1);
                    obj.opdims = size(kern(s,t));
                catch
                    % unable to determine opdims automatically
                end
            elseif ( isa(kern, 'kernel3d') )
                if ( numel(kern) == 1 )
                    obj = kern;
                else
                    obj = kernel3d.interleave(kern);
                end
            else
                error('KERNEL3D: first input not of a supported type.');
            end

        end

        val    = eval_mask(obj,src,targ);

    end

    methods ( Static )

        obj    = lap3d(varargin);
        obj    = helm3d(varargin);
        obj    = em3d(varargin);
        obj    = stok3d(varargin);
        obj    = belpde(varargin);
        obj    = radpp(green, rmax, type, varargin);
        obj    = radgreen(green, type, varargin);
        [err, Q, Qs] = check_quad(K, eps, opts);
        obj    = zeros(opdims);
        obj    = lap2d(varargin);
        obj    = helm2d(varargin);
        obj    = flex2d(varargin);
        obj    = ones(m, n);
        obj    = eye(dvals);
        K      = interleave(kerns);
        novers = kernel3d_getnear_overs(S,t,eps,zk,sing);
        Q      = addquad(Qa,Qb,c);
        Q      = scalequad(Q,c);
        ri     = rsc_interleave_full(m, n, nker, entries);
        ri     = rsc_interleave_symmetric3();
        ri     = rsc_interleave_nrccie_eval(zk);
        obj    = tangent_kern(kernin, ids, jds);

    end

end
