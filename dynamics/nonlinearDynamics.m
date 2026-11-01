function [xDot] = nonlinearDynamics(mu,x,oec)
%NONLINEARDYNAMICS ODE for nonlinear relative equations of motion
%   Inputs:
%   - mu: gravitational parameter 
%   - x: 6-DOF state vector
%   - oec: chief classical orbit elements [a;e;i;RAAN;w;nu]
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
end

arguments (Output)
    xDot
end

%% Unpack orbit elements

a = oec(1); % Semi-major axis
e = oec(2); % eccentricity
theta = oec(5) + oec(6); % argument of latitude

%% Compute derived chief orbit parameters
% See Eq (2.5) of Ref 1

% Chief position magnitude
rc = a*(1-e^2)/(1+e*cos(theta));

% argument of latitude rate
thetaDot = e*mu*sin(theta)/sqrt(mu*a*(1-e^2));

% argument of latitude acceleration
thetaDotDot = 2*mu*e*(1+cos(theta))^3*sin(theta)/(a^3*(1-e^2)^3);

%% Compute accelerations
% See Eq (2.11) of Ref 1

% Initialize state derivative
xDot = [x(4:6);zeros(3,1)];

% Pre-allocations for speed
murd = mu/((rc+x(1))^2+x(2)^2+x(3)^2)^(3/2);

% Compute accelerations
xDot(4) = 2*thetaDot*x(5)...
        + thetaDotDot*x(2)...
        + thetaDot^2*x(1)...
        + mu/rc^2 ...
        - (rc+x(1))*murd;

xDot(5) = -2*thetaDot*x(4) ...
        - thetaDotDot*x(1)...
        + thetaDor^2*x(2)...
        - x(2)*murd;

xDot(6) = -x(3)*murd;


end

