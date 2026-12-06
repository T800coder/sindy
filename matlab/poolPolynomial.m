function [Theta, names] = poolPolynomial(X, order, varNames)
%POOLPOLYNOMIAL  Library of all monomials of the columns of X up to 'order'.
%
%   [Theta, names] = poolPolynomial(X, order, varNames)
%
% X is N x n (one state per column). Theta has a constant column first, then
% every product of the states of degree 1, 2, ..., order. For the Lorenz
% system (n = 3, order = 5) this gives 56 columns, as in Brunton et al. 2016.

[N, n] = size(X);
if nargin < 3; varNames = arrayfun(@(k) sprintf('x%d',k), 1:n, 'UniformOutput', false); end
Theta = ones(N,1);  names = {'1'};
for p = 1:order
    C = combsRep(n, p);                  % all non-decreasing index tuples of length p
    for i = 1:size(C,1)
        Theta(:,end+1) = prod(X(:, C(i,:)), 2); %#ok<AGROW>
        names{end+1}   = strjoin(varNames(C(i,:)), '*'); %#ok<AGROW>
    end
end
end

function C = combsRep(n, p)
% Combinations with repetition of 1..n taken p at a time, in order.
if p == 1; C = (1:n)'; return; end
C = [];
for i = 1:n
    S = combsRep(n - i + 1, p - 1) + i - 1;
    C = [C; i*ones(size(S,1),1) S]; %#ok<AGROW>
end
end
