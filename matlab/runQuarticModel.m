function Q = runQuarticModel(taupoints, deltaFun, ddeltaFun, f, Cavg0, Cs0)
%RUNQUARTICMODEL  Two-equation model with the surface equation in
%differential form (the quartic model of Subramanian et al., Mishra et al.
%2022 Eqs. 9, 14 and 15, with q-bar eliminated).
%
% In the project's variables, for a CONSTANT dimensionless diffusivity f:
%
%     dCavg/dtau = -3 delta(tau)
%     dCs/dtau   = -30 f (Cs - Cavg) - 9 delta(tau) - (1/(35 f)) d(delta)/dtau
%
% For a slowly varying flux the second equation settles to
% Cs = Cavg - delta/(5f), the algebraic two-variable model.
%
% INPUTS
%   taupoints : time vector to report the solution on (use the PDE's own)
%   deltaFun  : function handle, delta(tau)
%   ddeltaFun : function handle, d(delta)/dtau
%   f         : constant dimensionless diffusivity
%   Cavg0,Cs0 : initial values (1 and 1 for a full, uniform particle)
%
% OUTPUT (struct Q): Q.taupoints, Q.delta, Q.Cavg, Q.Cs

taupoints = taupoints(:);
rhs = @(t,y) [ -3*deltaFun(t) ;
               -30*f*(y(2)-y(1)) - 9*deltaFun(t) - ddeltaFun(t)/(35*f) ];
opts = odeset('RelTol',1e-10,'AbsTol',1e-12);
[~, Y] = ode15s(rhs, taupoints, [Cavg0; Cs0], opts);

Q = struct('taupoints',taupoints, 'delta',deltaFun(taupoints), ...
           'Cavg',Y(:,1), 'Cs',Y(:,2), 'f',f);
end
