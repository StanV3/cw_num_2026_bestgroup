% Group 2:
% Stanislav Valev
% Elias Rice
% Miriam Mohammed
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear; clc; close all;
%% T1: base case

% initial case
% Pe = 1, 50x10 grid, dt = 0.005, omega = 1

%use the BIG function
results = run_simulation(50, 0.005, 1, 1);

% fprintf the good values
[C_peak, i_peak] = max(results.C_025(results.j_mid, :));
fprintf('T1 base case (Nx = 50, dt = 0.005, Pe = 1, omega = 1)\n');
fprintf('  run time                      = %.2f s\n', results.run_time);
fprintf('  total GS iterations           = %d\n', results.total_iter);
fprintf('  peak centreline C* at t* = 0.25 = %.4f at x* = %.2f\n', C_peak, results.x(i_peak));
fprintf('  M*/M*(0) at t* = 1            = %.4f\n', results.M_frac(end));


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% the base case will be written in one big funcion and all the variables can be changed

function results = run_simulation(Nx, dt, Pe, omega)
% run_simulation will solve the problem statemnt using IMPLICIT (looking back) backward Euler and GS
%
% the inputs:
% Nx - number of intervals in the x direction: Ny = Nx/5 (5 is the length)
% dt - the time step for the simulation
% Pe - the number to be varied for us - Peclet number
% omega - the relaxation factor used for GS
%
% the results - self explanatory
%% Parameters
% stating the required parameters for the simulation
% dimensionless lenths for the nodes
Lx = 5;
Ly = 1;
%Nx = 50; - this is from the old code
%Ny = 10;
% the cells need to be square AND the cells are specified in the function name
Ny = Nx/5;
% number of nodes in the x and y directions
nx = Nx + 1;
ny = Ny + 1;
% the grid spacing for the mesh: dx* = dy* = h* from the brief
h = Lx/Nx;
% final time:
t_end = 1;
% number of time steps
nt = round(t_end/dt);
% tolerance for Gauss-Seidel, Equation (13)
tolerance = 1e-6;

%% grid
% position of each node in both directions
x = linspace(0, Lx, nx)'; % x* between 0 and length of x specified (5), nx nodes
y = linspace(-Ly/2, Ly/2, ny)'; % y* between -0.5*width and 0.5*width, ny nodes

% centreline
j_midpoint = Ny/2 + 1;

% dimensionless Poiseuille velocity at each row j
% u*(y*) = 1.5 * Pe * (1 - 4 y*^2)
u = 1.5*Pe*(1 - 4*y.^2);

%% initial conditions
% solute cloud
x_coordinate_cloud = 0.9;
y_coordinate_cloud = 0;
Radius_cloud = 0.2;

% concentration array:
C = zeros(ny, nx);

%cosine distribution of the cloud:
for j = 1:ny
    for i = 1:nx
        % radial distance from the cloud - this was one of the equations
        r = sqrt((x(i) - x_coordinate_cloud)^2 + (y(j) - y_coordinate_cloud)^2);
        if r <= Radius_cloud
            C(j,i) = 0.5*(1 + cos(pi*r/Radius_cloud));
        else
            C(j,i) = 0;
        end
    end
end


%% Compute the initial mass of solute (2D trapezoidal rule)
% Specify the trapezoidal weights: 1/2 at the end points, 1 elsewhere
wx = ones(nx,1);
wx(1) = 0.5;
wx(nx) = 0.5;
wy = ones(ny,1);
wy(1) = 0.5;
wy(ny) = 0.5;

% Sum the weighted concentrations over all nodes
M0 = 0;
for j = 1:ny
    for i = 1:nx
        M0 = M0 + wx(i)*wy(j)*C(j,i);
    end
end

M0 = M0*h*h;

%% Compute the coefficients of the finite difference equation

% Coefficients that are the same at every node
aP = 1/dt + 4/h^2;
aN = 1/h^2;
aS = 1/h^2;

% Coefficients that depend on the velocity in row j
aE = 1/h^2 - u/(2*h);
aW = 1/h^2 + u/(2*h);

%% Preallocate arrays to store results

% Time at each step (including t = 0)
t = (0:nt)'*dt;

% Fraction of solute remaining at each step
M_frac = zeros(nt+1, 1);
M_frac(1) = 1;

% number of GS iteration at each time step
iter_count = zeros(nt,1);

% step numbers for saving the snapshots
n_025 = round(0.25/dt);
n_050 = round(0.50/dt);
n_100 = round(1.00/dt);

%% time loop for the simulation:

tic;
for n = 1:nt
    C_old = C;
    
    error = 100;
    iterations = 0;
    while error > tolerance
        iterations = iterations + 1;
        C_prev = C; % store the prev values to check for convergence
        for j = 1:ny
            for i = 2:nx
                b = C_old(j,i)/dt;
                
                %% nodes!
                if i == nx && j == ny
                    % Top-right corner (ghosts east and north)
                    C_GS = (aW(j)*C(j,i-1) + aS*C(j-1,i) + b) / (aP - aE(j) - aN);
                    
                elseif i == nx && j == 1
                    % Bottom-right corner (ghosts east and south)
                    C_GS = (aW(j)*C(j,i-1) + aN*C(j+1,i) + b) / (aP - aE(j) - aS);
                    
                elseif i == nx
                    % Outlet (ghost east)
                    C_GS = (aW(j)*C(j,i-1) + aN*C(j+1,i) + aS*C(j-1,i) + b) / (aP - aE(j));
                    
                elseif j == ny
                    % Top wall (ghost north)
                    C_GS = (aE(j)*C(j,i+1) + aW(j)*C(j,i-1) + aS*C(j-1,i) + b) / (aP - aN);
                    
                elseif j == 1
                    % Bottom wall (ghost south)
                    C_GS = (aE(j)*C(j,i+1) + aW(j)*C(j,i-1) + aN*C(j+1,i) + b) / (aP - aS);
                    
                else
                    % Interior node
                    C_GS = (aE(j)*C(j,i+1) + aW(j)*C(j,i-1) + aN*C(j+1,i) + aS*C(j-1,i) + b) / aP;
                end
                
                % Apply the relaxation factor and update in place
                C(j,i) = (1 - omega)*C(j,i) + omega*C_GS;
            end
        end
        
        % relative convergence (after the full sweep over all nodes)
        error = max(abs(C(:) - C_prev(:))) / max(abs(C(:)));
        
    end
    
    iter_count(n) = iterations;
    
    % compute the mass at every time step using the trapezoidal rule
    M = 0;
    for j = 1:ny
        for i = 1:nx
            M = M + wx(i)*wy(j)*C(j,i);
        end
    end
    M = M*h*h;
    M_frac(n+1) = M/M0;
    
    % Save snapshots of the concentration field at the required times
    if n == n_025
        C_025 = C;
    elseif n == n_050
        C_050 = C;
    elseif n == n_100
        C_100 = C;
    end
end

run_time = toc;
% results
results.x          = x;
results.y          = y;
results.h          = h;
results.j_mid      = j_midpoint;
results.t          = t;
results.C_025      = C_025;
results.C_050      = C_050;
results.C_100      = C_100;
results.M_frac     = M_frac;
results.iter_count = iter_count;
results.total_iter = sum(iter_count);
results.run_time   = run_time;

end
