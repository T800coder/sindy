function fh = fluxLibrary(name, d0, tauMax, omega)
%FLUXLIBRARY  Return a flux profile delta(tau) as a function handle.
%
%   fh = fluxLibrary(name, d0, tauMax, omega)
%
%   All profiles below are scaled so that they remove the SAME total lithium
%   over 0..tauMax.  That is deliberate: it means any difference you see in the
%   surface concentration is caused by the SHAPE of the current, not by how much
%   charge was drawn. Removing that confound is what makes the comparison mean
%   something.
%
%   name is one of:
%     'constant'   flat, delta = d0
%     'step'       zero, then 2*d0 between tauMax/4 and 3*tauMax/4, then zero
%     'rampUp'     rises linearly from 0 to 2*d0
%     'rampDown'   falls linearly from 2*d0 to 0
%     'sinusoidal' d0*(1 + sin(omega*tau))
%     'cosine'     d0*(1 - cos(omega*tau))
%
%   d0     mean flux level          (default 0.05)
%   tauMax end of the run           (default 4.0)
%   omega  angular frequency        (default 4*pi/tauMax, i.e. two full cycles)

if nargin < 2 || isempty(d0),     d0     = 0.05;  end
if nargin < 3 || isempty(tauMax), tauMax = 4.0;   end
if nargin < 4 || isempty(omega),  omega  = 4*pi/tauMax; end

switch name
    case 'constant',   fh = @(t) d0;
    case 'step',       fh = @(t) 2*d0 * double(t >= tauMax/4 && t < 3*tauMax/4);
    case 'rampUp',     fh = @(t) 2*d0 * (t/tauMax);
    case 'rampDown',   fh = @(t) 2*d0 * (1 - t/tauMax);
    case 'sinusoidal', fh = @(t) d0 * (1 + sin(omega*t));
    case 'cosine',     fh = @(t) d0 * (1 - cos(omega*t));
    otherwise, error('fluxLibrary:name','Unknown profile "%s".', name);
end
end
