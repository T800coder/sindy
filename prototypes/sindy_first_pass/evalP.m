function y = evalP(Cf, i, r)
%EVALP  Evaluate the i-th orthogonal polynomial at radial positions r.
%   Cf comes from symOrthoPolys. r may be a vector.
N = size(Cf,2);
y = zeros(size(r));
for j = 1:N
    y = y + Cf(i,j) * r.^(2*(j-1));
end
end
