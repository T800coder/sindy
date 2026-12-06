function [Theta, E, names] = poolPolyE(X, order, varNames)
%POOLPOLYE  All monomials of the columns of X up to 'order' (same order as
%   poolPolynomial.m), plus the exponent matrix E (one row per term).
[N, n] = size(X);
E = zeros(1, n);
for p = 1:order
    C = combsRep(n, p);
    for i = 1:size(C, 1)
        e = zeros(1, n);
        for j = C(i, :); e(j) = e(j) + 1; end
        E(end+1, :) = e; %#ok<AGROW>
    end
end
Theta = ones(N, size(E, 1));
for k = 2:size(E, 1)
    Theta(:, k) = prod(X .^ E(k, :), 2);
end
names = cell(size(E, 1), 1);
for k = 1:size(E, 1)
    s = '';
    for j = 1:n
        if E(k, j) == 1; s = [s varNames{j}]; elseif E(k, j) > 1; s = [s sprintf('%s^%d', varNames{j}, E(k, j))]; end %#ok<AGROW>
    end
    if isempty(s); s = '1'; end
    names{k} = s;
end
end

function C = combsRep(n, p)
if p == 1; C = (1:n)'; return; end
C = [];
for i = 1:n
    S = combsRep(n - i + 1, p - 1) + i - 1;
    C = [C; i*ones(size(S, 1), 1) S]; %#ok<AGROW>
end
end
