% This code simulates the system of ERMs
% Hitesh Ghera, University of Maryland
clear; clc

% # of oscillators
N = 3;

% Laplacian
W = [0 1 1
    1 0 1
    1 1 0];

% Dimensionless coupling coefficient
kc = 0.0032;

% Laplacian used in the mechanical equations
L = diag(sum(W,2)) - W;

% Coupling Coefficients
A = 0.184534;
BH = 0.081372;

% Phase interactions
H = @(delta) A * sin(delta) + BH * (cos(delta) - 1);

% Carrier phase equation, equation 21 from the report
thetaDot = @(theta) kc * sum(W .* H(theta.' - theta), 2);


theta0 = [0; 0.2; 0.5]; % Initial rotor phase
Tspan = [0, 400];       % Simulation time

options = odeset('RelTol',1e-8,'AbsTol',1e-10);
[T, theta] = ode45(@(~, theta) thetaDot(theta), Tspan, theta0, options);

gap21 = theta(:,2) - theta(:,1);
gap31 = theta(:,3) - theta(:,1);

figure(1)
plot(T, gap21, 'LineWidth', 1.5)
hold on
plot(T, gap31, '--', 'LineWidth', 1.5)
yline(0, ':', 'HandleVisibility', 'off')
xlabel('Carrier-averaged time T')
ylabel('Phase difference (rad)')
legend('\theta_2 - \theta_1', '\theta_3 - \theta_1')
title('Identical rotors on an equal-spring triangle')
grid on

% Average the three unit phasors at each time point
R = abs(mean(exp(1i * theta), 2));

figure(2)
plot(T, R, 'LineWidth', 1.5)
yline(1, ':')
xlabel('Carrier-averaged time T')
ylabel('Order parameter R')
title('Phase coherence of the three-rotor triangle')
ylim([0.97, 1.005])
grid on

% Linearized phase dynamics near in-phase synchrony
Jsync = -kc * A * L;

% Growth rates of small phase disturbances
ratesSync = sort(eig(Jsync));
disp(ratesSync)

% Combine the two independent gaps into one measure of phase spread.
gapSize = hypot(gap21, gap31);

% Fit the late-time decay, when the phase gaps are small.
fitWindow = T >= 180 & T <= 350;
fitLine = polyfit(T(fitWindow), log(gapSize(fitWindow)), 1);

measuredRate = fitLine(1);
predictedRate = -3 * kc * A;

fprintf('Measured rate:  %.6f per unit T\n', measuredRate)
fprintf('Predicted rate: %.6f per unit T\n', predictedRate)