%% Cleanup

clear all;
clc;

%% User Inputs

% Initial RIC position and velocity
dr0 = [0;-20;-5]; % km
dv0 = [0;0;0]; % km/s

% Final RIC position 
drf = [0;0;0]; % km
dvf = [0;0;0]; % km/s

% Transfer Time
dtTransfer = 8*3600; % s

% Control frequency
dt = 10; % s

% Dynamics
dynamics = 'linear';

% Controller
controller = 'smc';

% Disturbance acceleration (assumed to be a 3 sigma std value)
disturbanceAccel = 1e-7*ones(3,1);

% Initial error 
initStateError = [1;1;1;0;0;0]; 
dvError = 0.05; % ratio

%% Define constants

% Earth gravitational parameter
mu_Earth = 398600.435507; % km^3/s^2

% Chief orbit (inclined GEO)
a = 42000; % km
ecc = 0.01;
incl = 52; % deg
RAAN = 95; % deg
argp = 93; % deg
nu = 300; % deg
oec = [a,ecc,incl,RAAN,argp,nu];

% Mean motion
nc = sqrt(mu_Earth/a^3);

%% Compute initial RIC state (including DV)

% Initial and Final state vectors
x0 = [dr0;dv0];
xf = [drf;dvf];

% Burns assuming HCW dynamics
[dv] = hcwTargeting(x0,xf,nc,dtTransfer);

% Append initial state with DV
x0(4:6) = x0(4:6) + dv(:,1);

%% Compute Guidance Trajectory

% Array of times
n = ceil(dtTransfer/dt) + 1;
t = linspace(0,dtTransfer,n);

% Guidance trajectory assuming HCW dynamics
xGuidance = zeros(6,n);
for ii = 1:n
    xGuidance(:,ii) = hcwProp(x0,nc,t(ii));
end

%% Run simulation

% Initialize truth
xTruth = zeros(6,n);
xTruth(:,1) = x0 + initStateError;

% Initialize Error
xError = zeros(6,n);
xError(:,1) = xTruth(:,1) - xGuidance(:,1);

% Initialize Control
u = zeros(3,n);

% Save linear state function for speed
% [A,B,C,D] = linearStateSpace(n);
% sys = ss(A,B,C,D);
% sysd = c2d(sys, dt, 'zoh');
% [Ad, Bd, Cd, Dd] = ssdata(sysd);

% Simulate dynamics
for ii = 2:n
    % Propagate state to the next epoch
    switch dynamics
        case 'linear'
            xTruth(:,ii) = hcwProp(xTruth(:,ii-1),nc,dt);
        case 'nonlinear'

    end
    % Compute the state error
    xError(:,ii) = xTruth(:,ii) - xGuidance(:,ii);
    % Control
    switch controller
        case 'none'
            % Do nothing; leave u alone
        case 'lqr'
            
        case 'smc'

    end
end

%% Plots

% Axes Labels
axLabels = {'R [km]','I [km]','C [km]'};

% Truth vs Guidance
figure;
title('Guidance vs Truth Trajectory')
for ii = 1:3
    subplot(3,1,ii);
    hold on;
    plot(t,xGuidance(ii,:));
    plot(t,xTruth(ii,:));
    grid on;
    ylabel(axLabels{ii});
end
xlabel('Time')
legend('Guidance','Truth')

% Error
figure;
title('Guidance Error')
for ii = 1:3
    subplot(3,1,ii);
    hold on;
    plot(t,xError(ii,:));
    grid on;
    ylabel(axLabels{ii});
end
xlabel('Time')