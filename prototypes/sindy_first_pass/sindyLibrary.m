function [Theta, names] = sindyLibrary(A, delta, maxDeg)
%SINDYLIBRARY  Build the candidate-term matrix Theta for SINDy.
%
%   [Theta, names] = sindyLibrary(A, delta, maxDeg)
%
%   Columns are: a constant, every monomial in the mode amplitudes up to
%   degree maxDeg, and the forcing term delta. For the thesis Eq. 38 case
%   (f(C) = 0.1 - 0.09*C^2) the correct answer lives inside maxDeg = 3.
%
%   INPUTS
%     A       nt-by-N mode amplitudes
%     delta   nt-by-1 applied surface flux at the same instants
%     maxDeg  highest total polynomial degree to include (use 1 for constant
%             diffusivity, 3 for a quadratic f(C))

if nargin < 3, maxDeg = 3; end
[nt, N] = size(A);
Theta = ones(nt,1);
names = {'1'};

idx = {[]};
for d = 1:maxDeg
    newIdx = {};
    for c = 1:numel(idx)
        start = 1;
        if ~isempty(idx{c}), start = idx{c}(end); end
        for j = start:N
            newIdx{end+1} = [idx{c} j];                                  %#ok
        end
    end
    for c = 1:numel(newIdx)
        combo = newIdx{c};
        col = ones(nt,1);
        nm  = '';
        for k = 1:numel(combo)
            col = col .* A(:,combo(k));
            if k == 1, nm = sprintf('a%d',combo(k));
            else,      nm = sprintf('%s*a%d',nm,combo(k)); end
        end
        Theta(:,end+1) = col;   %#ok
        names{end+1}   = nm;    %#ok
    end
    idx = newIdx;
end
Theta(:,end+1) = delta(:);
names{end+1}   = 'delta';
end
