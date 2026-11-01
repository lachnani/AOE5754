function [A,B,C,D] = linearStateSpace(n)
%LINEARDYNAMICS state space model for linear relative equations of motion (HCW)
%   Inputs:
%   - n: chief mean motion
%
%   References:
%   1. Jewison, "Guidance and Control for Multi-stage Rendezvous and
%   Docking Operations in the Presence of Uncertainty"
%
%   Author: Hakim Lachnani
%   Date: 2026/11/01

%% Declare arguments

arguments (Input)
    n
end

arguments (Output)
    A
    B
    C
    D
end

%% Compute state matrices

% A
A = zeros(6,6);
A(1:3,4:6) = eye(3);
A(4,1) = 3*n^2;
A(4,5) = 2*n;
A(5,4) = -2*n;
A(6,3) = -n^2;

% B
B = [zeros(3,3);eye(3)];

%% Compute output matrices

% C
C = eye(6);

% D
D = zeros(6,3);

end

