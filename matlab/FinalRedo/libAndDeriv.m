function [Th, dX] = libAndDeriv(X, E, dt, c, fvec)
% Library and derivative for case c: 1 exact, 2 C2 (ends dropped), 3 C4 (ends dropped)
switch c
    case 1; idx = (1:size(X,1))';  dX = fvec(X);
    case 2; [dX, idx] = dCentral(X, dt, 2);
    case 3; [dX, idx] = dCentral(X, dt, 4);
end
Xs = X(idx, :);
Th = ones(size(Xs,1), size(E,1));
for k = 2:size(E,1); Th(:,k) = prod(Xs .^ E(k,:), 2); end
end
