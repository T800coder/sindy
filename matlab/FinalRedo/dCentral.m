function [d, idx] = dCentral(X, dt, order)
%DCENTRAL  Central differences of every column of X, end points dropped.
%   order 2: (X(i+1) - X(i-1))/(2 dt), rows 2..n-1
%   order 4: (-X(i+2) + 8X(i+1) - 8X(i-1) + X(i-2))/(12 dt), rows 3..n-2
n = size(X, 1);
if order == 2
    idx = (2:n-1)';
    d = (X(3:n,:) - X(1:n-2,:)) / (2*dt);
else
    idx = (3:n-2)';
    d = (-X(5:n,:) + 8*X(4:n-1,:) - 8*X(2:n-3,:) + X(1:n-4,:)) / (12*dt);
end
end
