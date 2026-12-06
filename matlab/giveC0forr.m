function u0 = giveC0forr(x, C0vsrprofile, paramStruct)
% GIVEC0FORR  Return initial concentration at radial location x.
%   u0 = giveC0forr(x, C0vsrprofile, paramStruct)
%
%   - x: scalar radial coordinate (as pdepe provides)
%   - C0vsrprofile: either an N-by-2 array [r, C] or a function handle @(r)C
%   - paramStruct: optional struct for parameters (unused here, but available)

% Use function handle if provided
if isa(C0vsrprofile, 'function_handle')
    u0 = C0vsrprofile(x);
    return
end

% If it's an array, interpret as [r, C] and interpolate
if isnumeric(C0vsrprofile) && size(C0vsrprofile,2) >= 2
    r_vals = C0vsrprofile(:,1);
    C_vals = C0vsrprofile(:,2);
    % allow extrapolation using nearest value
    u0 = interp1(r_vals, C_vals, x, 'linear', 'extrap');
    return
end

% Fallback: use a constant from paramStruct if present, otherwise zero
if isstruct(paramStruct) && isfield(paramStruct, 'C0')
    u0 = paramStruct.C0;
else
    u0 = 0;
end
end
