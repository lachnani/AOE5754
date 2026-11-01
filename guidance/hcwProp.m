function [xf] = hcwProp(x0,n,dt)
%HCWSTM Propagates 6 DOF relative state using HCW model
%   
% INPUTS:
%   x0 - initial 6DOF state [pos;vel]
%   n - chief mean motion
%   dt - timestep
%
% OUTPUTS:
%   xf - final 6DOF state [pos;vel]
%
% REFS: 
%
% AUTHOR: Hakim Lachnani
% DATE: 04/05/2026

phi = hcwStm(n,dt);
xf = phi*x0;

end