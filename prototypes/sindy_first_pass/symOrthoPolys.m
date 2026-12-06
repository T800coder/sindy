function [Cf, eta, K, Psurf] = symOrthoPolys(N)
%SYMORTHOPOLYS  Symmetric orthogonal polynomials for spherical Galerkin models.
%
%   [Cf, eta, K, Psurf] = symOrthoPolys(N)
%
%   Builds P_1..P_N, the symmetric polynomials in even powers of r that are
%   orthogonal on [0,1] with weight r^2 (thesis Eqs. 11-13), and returns the
%   three constant matrices every Galerkin model of this family needs.
%
%   No toolboxes required.
%
%   OUTPUTS
%     Cf    N-by-N.  Row i holds the coefficients of P_i:
%                    P_i(r) = Cf(i,1) + Cf(i,2)*r^2 + Cf(i,3)*r^4 + ...
%     eta   N-by-1.  eta_i = 3*int_0^1 r^2 P_i^2 dr   (the mass-matrix diagonal;
%                    thesis Eq. 37 shows 1, 0.19048, 0.077576 for N = 3)
%     K     N-by-N.  K_ij = 3*int_0^1 P_i' P_j' r^2 dr  (the stiffness matrix)
%     Psurf N-by-1.  P_i(1), the value of each polynomial at the surface
%
%   With these, the CONSTANT-DIFFUSIVITY Galerkin model is exactly
%
%       eta_i * dalpha_i/dtau = -3*Psurf(i)*delta(tau) - sum_j K(i,j)*alpha_j
%
%   which reproduces thesis Eq. 37 for N = 3.

% ---- inner products of the raw monomials r^(2j) ---------------------------
% <r^2j, r^2k> = int_0^1 r^2 * r^2j * r^2k dr = 1/(2j+2k+3)
G = zeros(N);
for j = 0:N-1
    for k = 0:N-1
        G(j+1,k+1) = 1/(2*j + 2*k + 3);
    end
end

% ---- Gram-Schmidt on {1, r^2, r^4, ...}, normalised so P_i(0) = 1 ---------
Cf = zeros(N);
for i = 1:N
    v = zeros(N,1);  v(i) = 1;            % start from the monomial r^(2(i-1))
    for k = 1:i-1
        p = Cf(k,:).';
        v = v - ((p.'*G*v)/(p.'*G*p)) * p;
    end
    Cf(i,:) = (v / v(1)).';               % scale so the constant term is 1
end

% ---- eta_i = 3 * int r^2 P_i^2 dr ----------------------------------------
eta = zeros(N,1);
for i = 1:N
    eta(i) = 3 * (Cf(i,:) * G * Cf(i,:).');
end

% ---- K_ij = 3 * int P_i' P_j' r^2 dr -------------------------------------
% P_i' = sum_p 2p*Cf(i,p+1)*r^(2p-1), and int r^(2p-1) r^(2q-1) r^2 dr
%      = 1/(2p+2q+1)
K = zeros(N);
for i = 1:N
    for j = 1:N
        s = 0;
        for p = 1:N-1
            for q = 1:N-1
                s = s + (2*p*Cf(i,p+1)) * (2*q*Cf(j,q+1)) / (2*p + 2*q + 1);
            end
        end
        K(i,j) = 3*s;
    end
end

% ---- P_i(1) --------------------------------------------------------------
Psurf = sum(Cf, 2);
end
