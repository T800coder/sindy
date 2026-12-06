function R = runReducedModel(taupoints, delta, f, Cavg0)
%RUNREDUCEDMODEL  Two-equation (parabolic / two-variable) reduced-order model.
%
% The model of Mishra, Subramanian and Suthar (J. Electrochem. Soc. 169
% 120532, 2022), Eqs. 9 and 10, for CONSTANT dimensionless diffusivity f:
%
%     dCavg/dtau = -3 delta(tau)                              (mass balance)
%     Cs         = Cavg - delta(tau) / (5 f)                  (flux BC)
%
% The underlying assumption is that the radial profile is parabolic,
% C(r,tau) = a(tau) + b(tau) r^2, but only Cavg and Cs are needed and only
% those are returned.
%
% This file does NOT touch the PDE solver. It is a standalone approximation
% evaluated on whatever time vector the PDE solution already used, so the
% two can be compared point by point.
%
% INPUTS
%   taupoints : time vector, the SAME one the PDE solution was saved on
%   delta     : applied flux at those times (vector, same length)
%   f         : constant dimensionless diffusivity
%   Cavg0     : initial average concentration (1 for a full particle)
%
% OUTPUTS  (struct R)
%   R.taupoints, R.delta
%   R.Cavg  : average concentration, length(taupoints) x 1
%   R.Cs    : surface concentration, length(taupoints) x 1
%
% Written 2026-09-26.

taupoints = taupoints(:);
delta     = delta(:);
if numel(delta) ~= numel(taupoints)
    error('delta must have the same length as taupoints.');
end
if ~isscalar(f) || f <= 0
    error('f must be a positive scalar (this model assumes constant diffusivity).');
end

% --- Equation 1: mass balance, integrated on the given time grid ---------
% cumtrapz on the supplied grid keeps the ROM on exactly the same time
% points as the PDE, which is what makes a point-by-point error meaningful.
Cavg = Cavg0 - 3*cumtrapz(taupoints, delta);

% --- Equation 2: algebraic surface relation -----------------------------
Cs = Cavg - delta./(5*f);

R = struct('taupoints',taupoints, 'delta',delta, ...
           'Cavg',Cavg, 'Cs',Cs, 'f',f, 'Cavg0',Cavg0);
end
