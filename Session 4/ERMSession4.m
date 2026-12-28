% Session 4
clear; clc

% ERM Session 3
clear; clc

% Problem Statement
% Extending earlier work to the triangular network
% dTheta1/dT = omega1 + K * sin(theta2 - theta1) + K * sin(theta3 - theta1)

% Parameters
omega = [1; 1; 1];
K = 0.2;
theta0 = [0; 0.2; 0.5];

% Three oscillator function
phaseRate = @(~,y) [
    omega(1) + K * sin(y(2) - y(1)) + K * sin(y(3) - y(1));
    omega(2) + K * sin(y(1) - y(2)) + K * sin(y(3) - y(2));
    omega(3) + K * sin(y(1) - y(3)) + K * sin(y(2) - y(3))
    ];

initialRates = phaseRate(0, theta0);
disp(initialRates)

Tquery = linspace(0, 12, 401);
options = odeset('RelTol',1e-9,'AbsTol',1e-11);
[T, theta] = ode45(phaseRate, Tquery, theta0,options);

gap21 = theta(:,2) - theta(:,1);
gap31 = theta(:,3) - theta(:,1);

R = abs(mean(exp(1i * theta),2));

figure
tiledlayout(1,2)

nexttile
plot(T, gap21, T, gap31, '--', 'LineWidth',1.6)
xlabel('Model time T'); ylabel('Phase gap (rad)');
legend('Rotor 2 rel to Rotor 1', 'Rotor 3 rel to Rotor 1');
grid on

nexttile
plot(T, R,'LineWidth',1.6);
yline(1,'--'); xlabel('Model time T'); ylabel('Order Parameter R');
ylim([0.975 1.003])
grid on

fitWindow = T >= 2 & T <= 8;
fitLine = polyfit(T(fitWindow), log(abs(gap21(fitWindow))),1);

measuredRate = fitLine(1);
predictedRate = -3*K;