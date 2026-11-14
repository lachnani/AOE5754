function [u] = relativeMotionSMC(x,xd,oec,K,d,k,a,b0,e)
%RELATIVEMOTIONSMC Sliding mode control for relative motion
%   Inputs:
%   - x: RIC state [r;v]
%   - xd: desired RIC state
%   - oec: chief classical orbit elements
%   - K: gain matrix (3x3)
%   - d: disturbance vector bound such that ||dist|| < a*||d|| + k*||vTilde|| (3x1)
%   - k: disturbance vector bound such that ||dist|| < a*||d|| + k*||vTilde|| 
%   - a: disturbance vector bound such that ||dist|| < a*||d|| + k*||vTilde|| 
%   - b0: saturation scaling control
%   - e: saturation size control
%
%   Outputs:
%   - u: control vector (3x1)
%
%   References:
%   1. Rogers, "Optimization-Based Guidance For Satellite Relative Motion,"
%   Chapter 4
%
%   Author: Hakim Lachnani
%   Date: 2026/11/10

%% Declare arguments

arguments (Input)
    x
    xd
    oec
    K
    d
    k
    a
    b0
    e
end

arguments (Output)
    u
end

%% Constants

mu = 398600.435507; % km^3/s^2

%% Compute fb

% fb = @(eta,xsi) A*x + N;
xDot = nonlinearDynamics(mu,[x,xd],oec,zeros(3,2));
fb = @(eta,xsi) xDot(4:6,1) - xDot(4:6,2);

%% Calculate control using generic SMC

eta = x(1:3) - xd(1:3);
xsi = x(4:6) - xd(4:6);
u = slidingModeControl(fb,eta,xsi,K,d,k,a,b0,e);

end