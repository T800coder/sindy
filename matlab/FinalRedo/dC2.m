function d = dC2(x, dt)
%DC2  Second-order differences: central inside, one-sided second order at the two ends.
x = x(:);  n = numel(x);  d = zeros(n, 1);
d(2:n-1) = (x(3:n) - x(1:n-2)) / (2*dt);
d(1)     = (-3*x(1) + 4*x(2) - x(3)) / (2*dt);
d(n)     = ( 3*x(n) - 4*x(n-1) + x(n-2)) / (2*dt);
end
