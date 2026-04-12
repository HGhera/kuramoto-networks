%% Kuramoto model
clear; clc; close all

N = 1000;     % # of oscillators

% Get the same omega and thetas
rng(1)  % Generate the same natural frequencies & theta           
omega = randn(N,1);         % Frequencies (rad/s)
theta0 = 2*pi*rand(N,1);    % Phases      (rad)
tspan = 0:0.01:100;            % Timespan

% Switch case to run
runType = 'constant';


% Switch to see if we want to model a constant K or variable K
switch runType
    case 'constant'
    K = 1.4;
    
    % Calls the ODE function
    [t,theta] = ode45(@(t,theta) KM(t, theta, K, N, omega), tspan, theta0);

    r = zeros(length(theta),1);
    z = zeros(length(theta),1);

    % Calculate the order parameter
    psi = zeros(length(t),1);
    for m = 1:length(t)
        z(m) = (1/N) * sum(exp(1i * theta(m,:)));
        r(m) = abs(z(m));
    end
    
    
    

    % figure(1)
    % plot(t,theta)
    
    % First plot is the order parameter vs time
    % Second plot shows the cos vs i sin, which shows if the system reaches
    % a limit cycle or not
    figure(2)
    % subplot(1,2,1)
    % plot(t,r,'k')
    % title('Order Parameter vs Time')
    % xlabel("Time [s]"); ylabel("Order Parameter, r")
    % 
    % subplot(1,2,2)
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
    plot(K, z,'k',LineWidth=2); 
    xlabel('Coupling, K','FontSize',15); ylabel('Order Parameter, r','FontSize',15)
    xline(Kc,'g--',LineWidth=1.5)
    text(Kc+0.05,0.8,'Critical Coupling, Kc','FontSize',12)
    title('Coupling vs Coherence Plot','FontSize',15)
    set(gca, 'FontSize', 12, 'FontWeight', 'bold')


end


% The KM function
function dthetadt = KM(t, theta, K, N, omega)
        dthetadt = zeros(N,1);
        for j = 1:N
            dthetadt(j) = omega(j) + (K/N) * sum(sin(theta - theta(j)));
        end
end