function A = projectModes(C, rpoints, Cf, eta)
%PROJECTMODES  Turn a full concentration field into Galerkin mode amplitudes.
%
%   A = projectModes(C, rpoints, Cf, eta)
%
%   This is the step that converts the 1000-node PDE answer into the handful
%   of numbers the reduced model uses. Because the P_i are orthogonal,
%
%       alpha_i(tau) = 3 * int_0^1 r^2 C(r,tau) P_i(r) dr  /  eta_i
%
%   INPUTS
%     C        nt-by-nr concentration from pdepe (rows = time, cols = radius)
%     rpoints  1-by-nr radial grid, from 0 to 1
%     Cf, eta  from symOrthoPolys
%   OUTPUT
%     A        nt-by-N matrix of mode amplitudes
%
%   SANITY CHECK: A(:,1) must equal the volume-average concentration, because
%   P_1 = 1. If it does not, something is wrong before you go any further.

N  = numel(eta);
nt = size(C,1);
A  = zeros(nt, N);
r  = rpoints(:).';
for i = 1:N
    w = 3 * r.^2 .* evalP(Cf, i, r);          % integrand weight
    for k = 1:nt
        A(k,i) = trapz(r, C(k,:) .* w) / eta(i);
    end
end
end
