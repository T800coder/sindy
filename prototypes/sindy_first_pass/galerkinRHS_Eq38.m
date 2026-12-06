function da = galerkinRHS_Eq38(t, a, flux, eta)
%GALERKINRHS_EQ38  Thesis Eq. 38: the N = 3 Galerkin model for f(C) = 0.1 - 0.09C^2.
%   Used ONLY to generate test data whose governing equation is already known,
%   so that STEP 1 can check the SINDy machinery against a certain answer.
a1 = a(1); a2 = a(2); a3 = a(3);
d  = flux(t);

da    = zeros(3,1);
da(1) = -3.0*d;

da(2) = ( 0.600000*a1^2*a2 - 0.480000*a1^2*a3 - 0.228571*a1*a2^2 ...
        + 0.640000*a1*a2*a3 - 0.186182*a1*a3^2 + 0.097354*a2^3 ...
        - 0.167157*a2^2*a3 + 0.181806*a2*a3^2 - 0.039698*a3^3 ...
        - 0.666667*a2 + 0.533333*a3 + 2.000000*d ) / eta(2);

da(3) = (-0.480000*a1^2*a2 + 1.075200*a1^2*a3 + 0.640000*a1*a2^2 ...
        - 0.968145*a1*a2*a3 + 0.473188*a1*a3^2 - 0.105589*a2^3 ...
        + 0.446041*a2^2*a3 - 0.273767*a2*a3^2 + 0.104070*a3^3 ...
        + 0.533333*a2 - 1.194667*a3 - 1.600000*d ) / eta(3);
end
