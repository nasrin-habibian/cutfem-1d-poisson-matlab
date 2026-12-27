function out = cutfem1d_poisson(N, a, b, f, g, opts)
%CUTFEM1D_POISSON P1 CutFEM for -u'' = f on (a,b), with Dirichlet data.
%   The physical interval (a,b) is embedded in the background mesh [0,1].
%   Dirichlet data are imposed weakly with symmetric Nitsche terms and
%   cut-cell conditioning is controlled by a derivative-jump ghost penalty.
%
%   out = cutfem1d_poisson(N,a,b,f,g,opts)
%   f : function handle, f(x) evaluated at vector x
%   g : scalar or function handle, boundary value g(x)
%   opts.penalty : Nitsche parameter (default 20)
%   opts.ghost   : ghost penalty parameter (default 0.1)
%
%   This is an educational P1 implementation. The ghost penalty is applied
%   on the interior face adjacent to each cut boundary element.

    if nargin < 6 || isempty(opts), opts = struct(); end
    if ~isfield(opts,'penalty'), opts.penalty = 20; end
    if ~isfield(opts,'ghost'), opts.ghost = 0.1; end
    validateattributes(N,{'numeric'},{'scalar','integer','positive'});
    validateattributes(a,{'numeric'},{'scalar','>=',0});
    validateattributes(b,{'numeric'},{'scalar','<=',1});
    validateattributes(opts.penalty,{'numeric'},{'scalar','positive'});
    validateattributes(opts.ghost,{'numeric'},{'scalar','nonnegative'});
    if ~(a < b)
        error('Require 0 <= a < b <= 1.');
    end

    x = linspace(0,1,N+1)';
    h = 1/N;
    tol = 100*eps;
    active = find(x(1:end-1) < b-tol & x(2:end) > a+tol);
    if isempty(active), error('The physical domain does not intersect the mesh.'); end
    eFirst = active(1); eLast = active(end);
    nodes = (eFirst:eLast+1)';
    ndof = numel(nodes);
    K = sparse(ndof,ndof); F = zeros(ndof,1);

    % Three-point Gauss-Legendre rule on [-1,1].
    qx = [-sqrt(3/5), 0, sqrt(3/5)];
    qw = [5/9, 8/9, 5/9];

    % Integrate only over the physical part of each active background cell.
    for e = active(:)'
        xl = x(e); xr = x(e+1);
        lo = max(xl,a); hi = min(xr,b);
        if hi <= lo, continue; end
        ids = [e,e+1] - eFirst + 1;
        dphi = [-1/h; 1/h];
        Ke = (hi-lo)*(dphi*dphi');
        Fe = zeros(2,1);
        for q = 1:3
            xx = (lo+hi)/2 + (hi-lo)/2*qx(q);
            phi = [(xr-xx)/h; (xx-xl)/h];
            Fe = Fe + qw(q)*(hi-lo)/2*f(xx)*phi;
        end
        K(ids,ids) = K(ids,ids) + Ke;
        F(ids) = F(ids) + Fe;
    end

    % Symmetric Nitsche enforcement at both physical endpoints.
    boundaries = [a,b]; normals = [-1,1];
    for ib = 1:2
        xb = boundaries(ib); n = normals(ib);
        if ib == 1
            e = min(max(floor(xb/h)+1,1),N); % element to the right of a
        else
            e = min(max(ceil(xb/h),1),N);     % element to the left of b
        end
        xl = x(e); xr = x(e+1);
        ids = [e,e+1] - eFirst + 1;
        phi = [(xr-xb)/h; (xb-xl)/h];
        dnphi = n*[-1/h;1/h];
        gb = boundary_value(g,xb);
        beta = opts.penalty;
        Kne = -(dnphi*phi' + phi*dnphi') + (beta/h)*(phi*phi');
        Fne = -dnphi*gb + (beta/h)*phi*gb;
        K(ids,ids) = K(ids,ids) + Kne;
        F(ids) = F(ids) + Fne;
    end

    % Ghost penalty: gamma*h*([u'] [v']) on faces next to cut cells.
    % In 1D, [u'] = u'_{left} - u'_{right}.
    ghostFaces = [];
    leftIsCut = abs(a/h-round(a/h)) > 100*eps;
    rightIsCut = abs(b/h-round(b/h)) > 100*eps;
    if leftIsCut && eFirst < eLast, ghostFaces(end+1) = eFirst+1; end %#ok<AGROW>
    if rightIsCut && eLast > eFirst, ghostFaces(end+1) = eLast; end %#ok<AGROW>
    ghostFaces = unique(ghostFaces);
    G = sparse(ndof,ndof);
    for face = ghostFaces
        % Face is the node x(face), shared by elements face-1 and face.
        ids = (face-1:face+1) - eFirst + 1;
        jump = [-1/h; 2/h; -1/h];
        G(ids,ids) = G(ids,ids) + opts.ghost*h*(jump*jump');
    end
    K = K + G;

    uh = K\F;
    out.x = x(nodes);
    out.u = uh;
    out.K = K;
    out.F = F;
    out.G = G;
    out.ghostFaces = ghostFaces;
    out.activeElements = active;
    out.h = h;
    out.domain = [a,b];
    out.options = opts;
end

function val = boundary_value(g,x)
    if isa(g,'function_handle'), val = g(x); else, val = g; end
end
