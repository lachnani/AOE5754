function [u] = slidingModeControl(fb,eta,xsi,K,d,k,a,b0,e)
%SLIDINGMODECONTROL Generic sliding mode control law 
%   Inputs:
%   - fb: state error derivative function such that xsiDot = fb(eta,xsi) in
%   the absence of control or disturbances (function handle)
%   - eta: state error (nx1)
%   - xsi: state error derivative (nx1)
%   - K: gain matrix (nxn)
%   - d: disturbance vector bound such that ||dist|| < a*||d|| + k*||vTilde|| (nx1)
%   - k: disturbance vector bound such that ||dist|| < a*||d|| + k*||vTilde|| 
%   - a: disturbance vector bound such that ||dist|| < a*||d|| + k*||vTilde|| 
%   - b0: saturation scaling control
%   - e: saturation size control
%
%   Outputs:
%   - u: control vector (nx1)
%
%   References:
%   1. Rogers, "Optimization-Based Guidance For Satellite Relative Motion,"
%   Chapter 4
%   2. Woolsey, "Topic 10: Sliding Mode Control," AOE 5774 Course Notes
%
%   Author: Hakim Lachnani
%   Date: 2026/11/01

%% Declare arguments

arguments (Input)
    fb
    eta
    xsi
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

%% Define Sliding Manifold
% See Eq (4.30) of Ref 1

z = xsi + K*eta;

%% Compute control
% See Eq (4.42) of Ref 1 

% u = -fb(eta,xsi) - K*xsi - (1/(k-1))*(a*norm(d)+b0)*sat(-z,e);
u = - K*xsi - (1/(k-1))*(a*norm(d)+b0)*sat(-z,e);
% u = - K*xsi;

end

%% Supporting functions

function [xs] = sat(x,e)
%SAT is the saturation function of width e, an approximation to the signum
%function.

% Initialize Output
xs = sign(x);

% Indices for scaling
indScale = abs(x) <= e;

% Scale those indices
xs(indScale) = x(indScale)/e;

end
