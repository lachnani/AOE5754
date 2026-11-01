function [xDot] = linearDynamics(x,n)
%LINEARDYNAMICS ODE for linear relative equations of motion (HCW)
%   Inputs:
%   - x: 6-DOF state vector
%   - n: chief mean motion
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
    x
    n
end

arguments (Output)
    xDot
end

%% Compute accelerations
% See Eq (2.11) of Ref 1

% Initialize state derivative
xDot = [x(4:6);zeros(3,1)];

% Compute accelerations
xDot(4) = 3*n^2*x(1) + 2*n*x(5);

xDot(5) = -2*n*x(4);

xDot(6) = -n^2*x(3);


end

