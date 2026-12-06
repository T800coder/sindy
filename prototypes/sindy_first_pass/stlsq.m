function Xi = stlsq(Theta, dxdt, lambda, nIter)
%STLSQ  Sequential thresholded least squares - the engine of SINDy.
%
%   Xi = stlsq(Theta, dxdt, lambda, nIter)
%
%   Fit; delete every coefficient smaller than lambda; refit on what is left;
%   repeat. That pruning loop IS the "sparse" idea - it forces a short
%   equation rather than a long one that merely memorises the data.
%
%   lambda is in the units of the recovered coefficients. Sweep it: too small
%   keeps junk terms, too large deletes real physics. Report the range of
%   lambda over which the answer does not change - that stability is the
%   evidence your result is real.

if nargin < 4, nIter = 30; end
s  = sqrt(sum(Theta.^2, 1));    s(s == 0) = 1;   % column scaling
Tn = Theta ./ repmat(s, size(Theta,1), 1);
Xi = Tn \ dxdt(:);
for it = 1:nIter
    small = abs(Xi(:) ./ s(:)) < lambda;
    Xi(small) = 0;
    big = ~small;
    if ~any(big), break; end
    Xi(big) = Tn(:,big) \ dxdt(:);
end
Xi = Xi(:) ./ s(:);
end
