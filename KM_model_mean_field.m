%% Kuramoto model
clear; clc; close all

N = 100;     % # of oscillators

% Get the same omega and thetas
rng(1)
omega = randn(N,1);         % Frequencies (rad/s)
theta0 = 2*pi*rand(N,1);    % Phases      (rad)
tspan = 0:0.01:100;            % Timespan

% Switch case to runm
runType = 'constant';


% Switch to see if we want to model a constant K or variable K
switch runType
    case 'constant'
    K = 2.2;
    
    % Calls the ODE function
    [t,theta] = ode45(@(t,theta) KM(t, theta, K, N, omega), tspan, theta0);

    r = zeros(length(theta),1);
    z = zeros(length(theta),1);

    % Calculate the order parameter
    for m = 1:length(t)
        z(m) = (1/N) * sum(exp(1i * theta(m,:)));
        r(m) = abs(z(m));
    end

    % Fraction locked
    dtheta = diff(theta(end-100:end,:)) / 0.01;
    omega_each = mean(dtheta, 1);
    
    psi_end = unwrap(angle(z(end-100:end)));
    omega_coll = mean(gradient(psi_end, 0.01));
    
    tol = 0.1;
    fraction_locked = sum(abs(omega_each - omega_coll) < tol) / N;
    fprintf('Percent of oscillators frequency locked: %.4f\n', fraction_locked)
    % 
    figure(1)
    subplot(2,1,1)
    plot(t,theta)
    title('Phase Trajectory')
    xlabel('Time [s]'); ylabel('Phase')


    subplot(2,1,2)
    plot(t,r,'k')
    xlabel("Time [s]"); ylabel("Order Parameter, r")
    % 
    figure(3)
    plot(real(z), imag(z),'k',LineWidth=1)
    title('Order Parameter Complex Plane','FontSize',15)
    xlabel('Real (z)','FontSize',15); ylabel('Imag (z)','FontSize',15)
    % axis('equal')
    set(gca, 'FontSize', 12, 'FontWeight', 'bold')

    case 'sweep'
    % Declaring the ODE function
    dt = 0.10;  % timestep
    K = 0:dt:3; % k sweep

    % For loop to sweep over K values
    r = zeros(N,1);
    z = zeros(length(K),1);

    for i = 1:length(K)
        % ODE function
        [t,theta] = ode45(@(t,theta) KM(t, theta, K(i), N, omega), tspan, theta0);

        for l = 1:size(theta,1)
            r(l,i) = 1/N * sum(exp(1i*theta(l,:)));    % Average of the oscillator phases at each time step
        end
    z(i) = mean(abs(r(end-1000:end,i)));    
    end

    % Critical coupling for a gaussian distribution
    sigma = 1;
    g0 = 1/(sigma*sqrt(2*pi));
    Kc = 2/(pi*g0);
    disp(Kc)

    % plot of K vs r
    plot(K, z,'k',LineWidth=1); 
    xlabel('Coupling, K'); ylabel('Order Parameter, r')
    xline(Kc,'g--',LineWidth=1)
    text(Kc+0.05,0.65,'Critical Coupling, Kc')
    title('Coupling vs Coherence Plot')
    grid on


end


% The KM function
function dthetadt = KM(t, theta, K, N, omega)
        dthetadt = zeros(N,1);
        z = (1/N) * sum(exp(1i * theta));
        r = abs(z);
        psi = angle(z);
        for j = 1:N
            dthetadt(j) = omega(j) + K * r * sin(psi - theta(j));
        end
end