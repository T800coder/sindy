function Xi = stlsqSINDy(Theta, dXdt, lambda, nIter)
%STLSQSINDY  Sequential thresholded least squares (Brunton et al. 2016).
%
%   Xi = stlsqSINDy(Theta, dXdt, lambda, nIter)
%
% Theta : N x p library, dXdt : N x n derivatives, lambda : threshold.
% Steps: least-squares fit; set every coefficient with |value| < lambda to
% zero; refit each equation using only the terms left; repeat nIter times.
% The threshold is applied to the coefficients as they are (no scaling),
% as in the authors' published code.

if nargin < 4; nIter = 10; end
Xi = Theta \ dXdt;
for it = 1:nIter
    small = abs(Xi) < lambda;
    Xi(small) = 0;
    for k = 1:size(dXdt,2)
        big = ~small(:,k);
        Xi(big,k) = Theta(:,big) \ dXdt(:,k);
    end
end
end
