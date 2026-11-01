function [phi] = hcwStm(n,dt)
%HCWSTM Computes HCW State transition matrix
%   
% INPUTS:
%   n - chief mean motion
%   dt - timestep
%
% OUTPUTS:
%   phi - HCW state transition matrix
%
% REFS: 
%
% AUTHOR: Hakim Lachnani
% DATE: 04/05/2026

phi = [4-3*cos(n*dt) 0 0 sin(n*dt)/n 2/n - 2*cos(n*dt)/n 0;
    -6*n*dt+6*sin(n*dt) 1 0 -2/n+2*cos(n*dt)/n 4*sin(n*dt)/n-3*dt 0;
    0 0 cos(n*dt) 0 0 1*sin(n*dt)/n;
    3*n*sin(n*dt) 0 0 cos(n*dt) 2*sin(n*dt) 0;
    -6*n+6*n*cos(n*dt) 0 0 -2*sin(n*dt) -3+4*cos(n*dt) 0;
    0 0 -n*sin(n*dt) 0 0 cos(n*dt)];

end