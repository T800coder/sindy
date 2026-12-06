function G = runGalerkinModel(taupoints, deltaFun, f, Cavg0, Cs0)
%RUNGALERKINMODEL  Two-equation Galerkin model, parabolic profile C = a + b r^2.
%
%   G = runGalerkinModel(taupoints, deltaFun, f, Cavg0, Cs0)
%
% Model (derived by the Galerkin method with weights 1 and r^2, constant f):
%
%     dCavg/dtau = -3 delta(tau)
%     dCs/dtau   = -35 f (Cs - Cavg) - 10 delta(tau)
%
% INPUTS
%   taupoints : output times (vector)
%   deltaFun  : function handle, delta = deltaFun(tau)
%   f         : constant dimensionless diffusivity
%   Cavg0,Cs0 : initial values (1 and 1 for a uniform, full particle)
%
% OUTPUT struct G: taupoints, delta, Cavg, Cs, f

taupoints = taupoints(:);
rhs = @(t,y) [ -3*deltaFun(t) ;
               -35*f*(y(2) - y(1)) - 10*deltaFun(t) ];
opts = odeset('RelTol',1e-10,'AbsTol',1e-12);
[~, Y] = ode15s(rhs, taupoints, [Cavg0; Cs0], opts);

G = struct('taupoints',taupoints, 'delta',deltaFun(taupoints), ...
           'Cavg',Y(:,1), 'Cs',Y(:,2), 'f',f);
end
