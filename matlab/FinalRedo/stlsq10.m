function Xi = stlsq10(Theta, dXdt, lambda, nIter)
%STLSQ10  Sequentially thresholded least squares (same as stlsqSINDy.m):
%   least squares; zero every |coefficient| < lambda; refit each equation on
%   the remaining terms; repeat nIter times (stops early once nothing changes,
%   which gives the same result).
if nargin < 4; nIter = 10; end
Xi = Theta \ dXdt;
smallOld = [];
for it = 1:nIter
    small = abs(Xi) < lambda;
    if ~isempty(smallOld) && isequal(small, smallOld); break; end
    Xi(small) = 0;
    for k = 1:size(dXdt, 2)
        big = ~small(:, k);
        if any(big); Xi(big, k) = Theta(:, big) \ dXdt(:, k); end
    end
    smallOld = small;
end
end
