function [dv] = hcwTargeting(x0,xf,n,dt)
%HCWTARGETING Determines burns for two-impulse HCW transfer
%   
% INPUTS:
%   x0 - initial 6DOF state [pos;vel]
%   xf - final 6DOF state [pos;vel]
%   n - chief mean motion
%   dt - time between states
%
% OUTPUTS:
%   dv - burn array
%
% REFS: 
%
% AUTHOR: Hakim Lachnani
% DATE: 04/12/2026

% State transition matrix
phi = hcwStm(n,dt);
phi_rr = phi(1:3,1:3);
phi_rv = phi(1:3,4:6);
phi_vr = phi(4:6,1:3);
phi_vv = phi(4:6,4:6);

% Extract position and velocity
r0 = x0(1:3);
v0 = x0(4:6);
rf = xf(1:3);
vf = xf(4:6);

% Burn calculations
dv = zeros(3,2);
dv(:,1) = phi_rv\(rf - phi_rr*r0) - v0;
dv(:,2) = vf - phi_vr*r0 - phi_vv*(v0 + dv(:,1));

end