% Second ERM Session
clear; clc

% Problem Setup

% The ERM equations are 
% dTheta1/dT = omega1 + K * sin(theta2 - theta1);
% dTheta2/dT = omega2 + K * sin(theta2 - theta1);
    % omega1 = 1, and omega2 = 1.2, K = 0.20

% Initial theta = [0; 0.2], rotor two is 0.2 rad ahead
% dTheta1/dT = 1 + 0.20 * sin(0.2)
% dTheta2/dT = 1.2 - 0.20 * sin(0.2), using sin(-0.20) = -sin(0.20)

% Parameters
omega1 = 1;
omega2 = 1.5;
K = 0.2;

% Initial Rates
theta = [0; 0.2];

% Function
phaseRate = @(~,theta) [omega1 + K*sin(theta(2) - theta(1));
    omega2 + K * sin(theta(1) - theta(2))];

% Simulation Time
Tspan = linspace(0, 50,500);

[T, thetaFin] = ode45(phaseRate, Tspan, theta);
gap = thetaFin(:,2) - thetaFin(:,1);

plot(T,gap)


% Stability Analysis
% Subtract equation 1 from equation 2, rest will be in word
