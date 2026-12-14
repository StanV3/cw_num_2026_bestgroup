clear all
close all
clc

% dT/dt = k/(rho*c_p) * d^2T/dx^2
% alpha =  k/(rho*c_p)
% dT/dt = alpha *dt/dx^2
% A = W*H = constant

% params given:
R = 0.10; % m - radius of the disk
k = 20; % W m^-1 degC ^-1
rho = 2700; % kg m^-3
c_p = 900; % J/kg/degC
T_initial = 50; % deg C
T_air = 10; % deg C
% top and bottom are insulated, dT/dt = 0 ?

% model the heat transfer and estimate the transient behaviour of the heat
% transfer in cartesian one-dimensional system

alpha = k/(rho*c_p); % thermal diffusivity

%% now we need to create the discretisation

nx = 51; % number of nodes
dx = R/(nx -1); % the length of each node (doing the rad, bc of symmetry)

% time steps and simulation time boundary

dt = 0.4 * dx^2 / alpha; % STABLE IMPLICIT TIME-STEP (no idea what this means)
t_end = 1000; %total simulation time

x = linspace(0, R, nx)'; % first part of making the matrix/mesh

%% Making the A matrix - implicit method

A = zeros(nx,nx); %at fist its empty
for i = 2:nx-1
    A(i, i-1) = -alpha * dt/dx^2;
    A(i, i) = 2*alpha *dt/dx^2 +1;
    A(i, i+1) = - alpha * dt/dx^2;
end

% boundaries
% left boundary - insulated, therefore Neumann
A(1,1) = 2*alpha * dt/dx^2 +1;
%A(1,2) = -alpha *dt/dx^2;

A(1,2) = -2*alpha*dt/dx^2;


% right boundary - fixed temp = Dirichlet
A(nx,nx) = 2*alpha *dt/dx^2+1;

A(nx, nx-1) = - alpha *dt/dx^2;



%% Inital conditions
T_prev = T_initial *ones(nx,1); % this basically makes a matrix the size of matrix x with the initial condition's temperatures

%% Time loop
time = 0;
frame_id = 1; % no idea what this is

%% using the last equation on the powerpoint (given? or no?)

while time < t_end
    time = time +dt;
    % Build RHS vector B - no idea what this means either
    B = zeros(nx,1);
    % initial nodes
    B(2:nx-1) = T_prev(2:nx-1);
    % left boundary - insulated
    
    %B(1) = T_prev(1) + (alpha *dt/dx^2) * T_air;
    B(1) = T_prev(1);
    
    % right boundary - Dirichlet
    B(nx) = T_prev(nx) +(alpha *dt/dx^2) *T_air;
    
    % solve system
    T_curr = A\B;
    % store for next step
    T_prev = T_curr;
    
    % plotting every few steps
    if mod(frame_id,20) == 0
        figure(1)
        x_full = [-flipud(x(2:end)); x];
        T_full = [flipud(T_curr(2:end)); T_curr];
        plot(x_full, T_full, 'LineWidth', 2)
        %plot(x, T_curr, 'LineWidth',2)
        xlabel('Radius (m)')
        ylabel('Temperature (degC)')
        xlim([-R R])
        ylim([T_air T_initial])
        title(sprintf('Temperature profile at t = %.1f s', time))
        grid on
        drawnow
    end
    frame_id = frame_id+1;
end


