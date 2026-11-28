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
dynamics = 'nonlinear';

% Controller
controller = {'lqr','smc'};

% Disturbance
disturbance = 'fixedEci';

% Disturbance acceleration
disturbanceAccelStd = 1e-7/3;
disturbanceAccelMag = 1e-7;
disturbanceRicAxis = ones(3,1);
disturbanceEciAxis = [1;0;0];

% Initial error 
initStateError = [1;1;1;0;0;0]; 
dvError = 0.05; % ratio

% PD settings
Kp = 1e-6;
Kd = 1e-3;

% LQR settings
Q = diag([1e-6*ones(3,1);1e-3*ones(3,1)]);
R = 1e6*eye(3);

% SMC settings
smc.K = 1e-3*eye(3);
smc.k = 0.99;
smc.a = 1;
smc.d = 1e-7*ones(3,1);
smc.b0 = 1e-7;
smc.e = 1e-2;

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
oec(3:6) = deg2rad(oec(3:6));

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

for kk = 1:length(controller)

    % Initialize truth
    xTruth = zeros(6,n);
    xTruth(:,1) = x0 + initStateError;
    
    % Initialize Error
    xError = zeros(6,n);
    xError(:,1) = xTruth(:,1) - xGuidance(:,1);
    
    % Initialize Control
    u = zeros(3,n);
    
    % Initialize Perturbations
    switch disturbance
        case 'none'
            aPert = zeros(3,n);
        case 'randomWalk'
            steps = disturbanceAccelStd*randn(3, n);
            aPert = [zeros(1, 3); cumsum(steps', 1)]';
        case 'random'
            aPert = disturbanceAccelStd*randn(3, n);
        case 'fixedRic'
            aPert = repmat(disturbanceAccelMag*disturbanceRicAxis,[1,n]);
        case 'fixedEci'
            angEciToRic = t*nc;
            aPert = disturbanceAccelMag*[cos(angEciToRic);sin(angEciToRic);zeros(1,n)];
    end
    
    % Save linear state function for speed
    [A,B,C,D] = linearStateSpace(nc);
    sys = ss(A,B,C,D);
    sysd = c2d(sys, dt, 'zoh');
    [Ad, Bd, Cd, Dd] = ssdata(sysd);
    
    % Compute LQR gain
    [K,P,poles] = lqr(A,B,Q,R);
    
    % Pre-allocate accumulators
    fuelUsed = zeros(1,n);
    lqrCost = zeros(1,n);
    lqrCost(1) = xTruth(:,1)'*Q*xTruth(:,1);
    
    % Simulate dynamics
    for ii = 2:n
        % Propagate chief state to the next epoch
        oec(6) = propagateTrueAnomaly(oec(1),oec(2),nc,oec(6),dt);
        % Propagate relative state to the next epoch
        switch dynamics
            case 'linear'
                xTruth(:,ii) = Ad*xTruth(:,ii-1) + Bd*u(:,ii-1);
            case 'nonlinear'
                % Integrate nonlinear dynamics function and add random walk
                xTruth(:,ii) = dt*(nonlinearDynamics(mu_Earth,xTruth(:,ii-1),oec,...
                    u(:,ii-1) + aPert(:,ii-1))) + xTruth(:,ii-1);
    
        end
        % Compute the state error
        xError(:,ii) = xTruth(:,ii) - xGuidance(:,ii);
        % Control
        switch controller{kk}
            case 'none'
                % Do nothing; leave u alone
            case 'pd'
                u(:,ii) = -Kp*xError(1:3,ii) - Kd*xError(4:6,ii);
            case 'lqr'
                u(:,ii) = -K*xError(:,ii);
            case 'smc'
                u(:,ii) = relativeMotionSMC(xTruth(:,ii),xGuidance(:,ii),oec,...
                    smc.K,smc.d,smc.k,smc.a,smc.b0,smc.e);
        end
        % Compute the costs
        fuelUsed(ii) = fuelUsed(ii-1) + norm(u(:,ii));
        lqrCost(ii) = lqrCost(ii-1) + xTruth(:,ii)'*Q*xTruth(:,ii) + u(:,ii)'*R*u(:,ii);
    end

    sim(kk).xTruth = xTruth;
    sim(kk).xError = xError;
    sim(kk).u = u;
    sim(kk).fuelUsed = fuelUsed;
    sim(kk).lqrCost = lqrCost;
end

%% Plots

% Constant
sec2hr = 1/3600;

% Axes Labels
axLabels = {'R','I','C'};

% Truth vs Guidance
figure;
for ii = 1:3
    subplot(3,1,ii);
    hold on;
    plot(t*sec2hr,xGuidance(ii,:),'LineWidth',2);
    plot(t*sec2hr,sim(1).xTruth(ii,:),'LineWidth',2);
    plot(t*sec2hr,sim(2).xTruth(ii,:),'LineWidth',2,'LineStyle','--');
    grid on;
    ylabel([axLabels{ii},' [km]']);
end
xlabel('Time [hr]')
legend('Guidance','Truth w/ LQR','Truth w/ SMC')
sgtitle('Guidance vs Truth Trajectory')

% Error
figure;
for ii = 1:3
    subplot(3,1,ii);
    hold on;
    plot(t*sec2hr,sim(1).xError(ii,:),'LineWidth',2);
    plot(t*sec2hr,sim(2).xError(ii,:),'LineWidth',2,'LineStyle','--');
    grid on;
    ylabel([axLabels{ii},' [km]']);
end
xlabel('Time [hr]')
legend('LQR','SMC')
sgtitle('Guidance Error')

% Control Effort
figure;
for ii = 1:3
    subplot(3,1,ii);
    hold on;
    plot(t(2:end)*sec2hr,sim(1).u(ii,2:end)*1000,'LineWidth',2);
    plot(t(2:end)*sec2hr,sim(2).u(ii,2:end)*1000,'LineWidth',2,'LineStyle','--');
    grid on;
    ylabel([axLabels{ii},' [m/s^2]']);
end
xlabel('Time [hr]')
legend('LQR','SMC')
sgtitle('Control Effort')

% Fuel used
figure; hold on;
plot(t*sec2hr,sim(1).fuelUsed*1000,'LineWidth',2);
plot(t*sec2hr,sim(2).fuelUsed*1000,'LineWidth',2,'LineStyle','--');
grid on;
ylabel('[m/s]')
xlabel('Time [hr]')
legend('LQR','SMC')
title('Fuel Used')

% LQR Cost
figure; hold on;
plot(t*sec2hr,sim(1).lqrCost,'LineWidth',2);
plot(t*sec2hr,sim(2).lqrCost,'LineWidth',2,'LineStyle','--');
grid on;
ylabel('')
xlabel('Time [hr]')
legend('LQR','SMC')
title('LQR Cost')

%% Zoom in plots

% Error
figure;
for ii = 1:3
    subplot(3,1,ii);
    hold on;
    plot(t*sec2hr,sim(1).xError(ii,:),'LineWidth',2);
    plot(t*sec2hr,sim(2).xError(ii,:),'LineWidth',2,'LineStyle','--');
    grid on;
    ylabel([axLabels{ii},' [km]']);
    ylim([-0.12,0.12])
end
xlabel('Time [hr]')
legend('LQR','SMC')
sgtitle('Guidance Error')

% Control Effort
figure;
for ii = 1:3
    subplot(3,1,ii);
    hold on;
    plot(t(2:end)*sec2hr,sim(1).u(ii,2:end)*1000,'LineWidth',2);
    plot(t(2:end)*sec2hr,sim(2).u(ii,2:end)*1000,'LineWidth',2,'LineStyle','--');
    grid on;
    ylabel([axLabels{ii},' [m/s^2]']);
    ylim([-1.5e-4,1.5e-4])
end
xlabel('Time [hr]')
legend('LQR','SMC')
sgtitle('Control Effort')