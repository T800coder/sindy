function xi = exp6STLSQ(Theta, y, lambda, nIter)
%EXP6STLSQ  Sequential thresholded least squares for Experiment 6.
%
%   xi = exp6STLSQ(Theta, y, lambda, nIter)
%
% Each library column is scaled to unit length and the target is scaled to
% unit length. The threshold lambda is applied to the coefficients in these
% scaled units, so one lambda means the same thing for every term.
% Steps: fit, set every scaled coefficient below lambda to zero, refit with
% the terms that are left, repeat. The coefficients are returned in the
% original units.

if nargin < 4, nIter = 10; end
s  = sqrt(sum(Theta.^2, 1));
ny = norm(y);
Tn = Theta ./ s;
yn = y(:) / ny;

xi = Tn \ yn;
for it = 1:nIter
    small = abs(xi) < lambda;
    xi(small) = 0;
    big = ~small;
    if ~any(big), break; end
    xi(big) = Tn(:,big) \ yn;
end
xi = xi(:) * ny ./ s(:);
end
