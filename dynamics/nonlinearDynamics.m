function [xDot] = nonlinearDynamics(mu,x,oec,aExt)
%NONLINEARDYNAMICS ODE for nonlinear relative equations of motion
%   Inputs:
%   - mu: gravitational parameter 
%   - x: 6-DOF state vector
%   - oec: chief classical orbit elements [a;e;i;RAAN;w;nu]
%   - aExt: external force (control and perturbations)
%
%   Outputs:
%   - xDot: 6-DOF state vector time derivative
%
%   References:
%   1. Rogers, "Optimization-Based Guidance For Satellite Relative Motion,"
%   Chapter 2
%
%   Author: Hakim Lachnani
%   Date: 2026/11/01

%% Declare arguments

arguments (Input)
    mu
    x
    oec
    aExt
end

arguments (Output)
    xDot
end

%% Unpack orbit elements

a = oec(1); % Semi-major axis
e = oec(2); % eccentricity
nu = oec(6); % True anomaly
theta = oec(5) + oec(6); % argument of latitude

%% Compute derived chief orbit parameters
% See Eq (2.5) of Ref 1

% 1 + e*cos(nu)
onePCosNu = 1 + e*cos(nu);

% Chief position magnitude
rc = a*(1-e^2)/(onePCosNu);

% Mean motion
n = sqrt(mu/a^3);

% argument of latitude rate
thetaDot = n*(onePCosNu)^2/(1-e^2)^(3/2);

% argument of latitude acceleration
thetaDotDot = -2*n^2*e*sin(nu)*onePCosNu^3/(1-e^2)^3;

%% Compute accelerations (vectorized for multi-column x)
% See Eq (2.11) of Ref 1

% Initialize state derivative
xDot = zeros(size(x));
xDot(1:3,:) = x(4:6,:);

[~,col] = size(x);
for ii = 1:col
    % Pre-allocations for speed
    murd = mu./((rc+x(1,ii)).^2+x(2,ii).^2+x(3,ii).^2).^(3/2);
    
    % Compute accelerations
    xDot(4,ii) = 2*thetaDot*x(5,ii)...
            + thetaDotDot*x(2,ii)...
            + thetaDot^2*x(1,ii)...
            + mu/rc^2 ...
            - (rc+x(1,ii)).*murd;
    
    xDot(5,ii) = -2*thetaDot*x(4,ii) ...
            - thetaDotDot*x(1,ii)...
            + thetaDot^2*x(2,ii)...
            - x(2,ii).*murd;
    
    xDot(6,ii) = -x(3,ii).*murd;
end

% Add external acceleration
if isequal(size(aExt), [3, col])
    xDot(4:6,:) = xDot(4:6,:) + aExt;
end


end

