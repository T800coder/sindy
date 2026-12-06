function ax = subtightplot(m, n, kk, gap, marg_h, marg_w)
% SUBTIGHTPLOT  Compact subplot placement with support for spanned tiles.
% ax = subtightplot(m,n,kk,[v_gap h_gap],[bottom top],[left right])
%
% This implementation avoids tiledlayout position side-effects and computes
% axes positions directly. kk may be scalar or a vector of subplot indices
% using MATLAB subplot's row-wise numbering.

if nargin < 4 || isempty(gap),    gap = [0.06 0.06]; end
if nargin < 5 || isempty(marg_h), marg_h = [0.07 0.05]; end
if nargin < 6 || isempty(marg_w), marg_w = [0.07 0.03]; end

if isscalar(gap), gap = [gap gap]; end
if isscalar(marg_h), marg_h = [marg_h marg_h]; end
if isscalar(marg_w), marg_w = [marg_w marg_w]; end

v_gap = gap(1);
h_gap = gap(2);
bottom = marg_h(1);
top = marg_h(2);
left = marg_w(1);
right = marg_w(2);

kk = kk(:).';
rows = ceil(kk / n);
cols = mod(kk - 1, n) + 1;

row1 = min(rows);
row2 = max(rows);
col1 = min(cols);
col2 = max(cols);

tile_w = (1 - left - right - (n - 1) * h_gap) / n;
tile_h = (1 - bottom - top - (m - 1) * v_gap) / m;

width = (col2 - col1 + 1) * tile_w + (col2 - col1) * h_gap;
height = (row2 - row1 + 1) * tile_h + (row2 - row1) * v_gap;
x = left + (col1 - 1) * (tile_w + h_gap);
y = 1 - top - row2 * tile_h - (row2 - 1) * v_gap;

ax = axes('Position', [x y width height]);
end
