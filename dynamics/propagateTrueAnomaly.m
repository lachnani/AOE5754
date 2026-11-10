function [nu] = propagateTrueAnomaly(a,e,n,nu0,dt)
%PROPAGATETRUEANOMALY Propagates orbit true anomaly
%   Inputs:
%   - a: orbit semimajor axis
%   - e: orbit eccenetricity
%   - n: orbit mean motion
%   - nu0: initial true anomaly
%   - dt: delta-time
%
%   Outputs:
%   - nu: final true anomaly
%
%   References:
%
%   Author: Hakim Lachnani
%   Date: 2026/11/01

arguments (Input)
    a
    e
    n
    nu0
    dt
end

arguments (Output)
    nu
end

% True anomaly to initial eccentric anomaly E0
E0 = 2 * atan(sqrt((1 - e) / (1 + e)) * tan(nu0 / 2));

% Initial mean anomaly M0
M0 = E0 - e * sin(E0);

% Mean motion n and new mean anomaly M
M = M0 + n * dt;

% Solve Kepler's equation M = E - e*sin(E) for E using fzero
keplerEq = @(E) E - e * sin(E) - M;
E_new = fzero(keplerEq, M); % Initial guess around M

% Eccentric anomaly to new true anomaly nu_new
nu = 2 * atan(sqrt((1 + e) / (1 - e)) * tan(E_new / 2));
nu = mod(nu, 2 * pi);

end