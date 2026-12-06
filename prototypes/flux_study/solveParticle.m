function [tau, C, Cs, Cavg, delta] = solveParticle(fluxFcn, fFcn, opts)
%SOLVEPARTICLE  Solve radial diffusion in one spherical particle with pdepe.
%
%   [tau, C, Cs, Cavg, delta] = solveParticle(fluxFcn, fFcn, opts)
%
%   Same equation and boundary conditions as givePDEPESol.m, but the applied
%   flux and the diffusivity are passed in as FUNCTION HANDLES, so you can try
%   any input shape without editing giveDeltafortau.m.
%
%   INPUTS
%     fluxFcn  @(tau) -> delta(tau),  the applied surface flux
%     fFcn     @(C)   -> f(C),        the dimensionless diffusivity
%     opts     struct, all optional:
%                .C0      initial concentration          (default 0.90)
%                .tauMax  end time                       (default 4.0)
%                .rNodes  radial grid points             (default 400)
%                .tNodes  time points stored             (default 1600)
%
%   OUTPUTS
%     tau    tNodes-by-1   time grid
%     C      tNodes-by-rNodes  concentration field
%     Cs     tNodes-by-1   surface concentration, C(r = 1)
%     Cavg   tNodes-by-1   volume-average concentration = 3*int r^2 C dr
%     delta  tNodes-by-1   the applied flux, at the same instants
%
%   The governing equation is
%       dC/dtau = (1/r^2) d/dr [ r^2 f(C) dC/dr ]
%   with  dC/dr = 0 at r = 0  and  f(C) dC/dr = -delta(tau) at r = 1.

if nargin < 3, opts = struct(); end
if ~isfield(opts,'C0'),     opts.C0     = 0.90; end
if ~isfield(opts,'tauMax'), opts.tauMax = 4.0;  end
if ~isfield(opts,'rNodes'), opts.rNodes = 400;  end
if ~isfield(opts,'tNodes'), opts.tNodes = 1600; end

r   = linspace(0, 1, opts.rNodes);
tau = linspace(0, opts.tauMax, opts.tNodes).';

    function [c, f, s] = pde(~, ~, u, dudx)
        c = 1;
        f = fFcn(u) * dudx;      % Fick's first law
        s = 0;
    end
    function u0 = ic(~)
        u0 = opts.C0;
    end
    function [pl, ql, pr, qr] = bc(~, ~, ~, ~, t)
        pl = 0;               ql = 1;          % symmetry at the centre
        pr = fluxFcn(t);      qr = 1;          % applied flux at the surface
    end

sol = odeset('RelTol',1e-9,'AbsTol',1e-11);
C   = pdepe(2, @pde, @ic, @bc, r, tau, sol);   % m = 2 is spherical geometry

Cs    = C(:, end);
Cavg  = 3 * trapz(r, C .* (r.^2), 2);
delta = arrayfun(fluxFcn, tau);

% --- correctness checks you should never skip --------------------------------
massIn  = Cavg(1) - Cavg(end);
massOut = trapz(tau, 3*delta);
if abs(massIn - massOut) > 1e-3
    warning('solveParticle:mass', ...
        'Mass balance off by %.2e. Cavg should fall by exactly 3*int(delta) dtau.', ...
        abs(massIn - massOut));
end
if min(C(:)) < -1e-3 || max(C(:)) > 1 + 1e-3
    warning('solveParticle:range', ...
        'Concentration left the physical range 0..1 (min %.4f, max %.4f). Reduce the flux.', ...
        min(C(:)), max(C(:)));
end
end
