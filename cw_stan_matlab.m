% Group 2:
% Stanislav Valev
% Elias Rice
% Miriam Mohammed
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear; clc; close all;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 1 - problem description
% 2 D rectangular channel
% cloud of solute - transported by fluid motion, advection, and spreads due to molecular diffusion, D - coefficient
% D is constant and isotropic, so the same in all directions
% no chemical reactions are considered

% governing equation for solute transport:
% dc/dt + u(y)*dc/dx = D * (dc/dx^2+dc/dy^2)
% C - solute concentration
% t, r and the x and y coordinates are dimensionless
% incomplressible fluid flow

% fully developed laminar flow conditions
% implicit - backward method
% y changes - it is in the middle
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 2 - nondimensionalisation
% all dimensionless variables should be denoted with *
% vary Pe by changing the average fluid velocity - the channel dimensions and molecular diffusion coefficient are kept constant

% all scales have been derived and are described in the report
% t = t_star * W^2/D
% u = u_star * D/W
% C_star = C/C_ref
% C = C_star*C_ref
% x_star = x/W
% x = x_star*W
% y_star = y/W
% y = y_star*W

% so dC/dt becomes:
% dC/dt = d(C_star*C_ref)/d(t_star*W^2/D) = (C_ref*D/W^2) * dC_star/dt_star

% advective term u*dC/dx becomes:
% u*dC/dx = (u_star*D/W) * d(C_star*C_ref)/d(x_star*W) = (C_ref*D/W^2) * u_star*dC_star/dx_star

% diffusive terms D*(d2C/dx2 + d2C/dy2) become:
% D*d2C/dx2 = D * d2(C_star*C_ref)/d(x_star*W)^2 = (C_ref*D/W^2) * d2C_star/dx_star^2
% D*d2C/dy2 = D * d2(C_star*C_ref)/d(y_star*W)^2 = (C_ref*D/W^2) * d2C_star/dy_star^2

% substitute into eq (2):
% (C_ref*D/W^2)*[dC_star/dt_star + u_star*dC_star/dx_star] = (C_ref*D/W^2)*[d2C_star/dx_star^2 + d2C_star/dy_star^2]

% divide through by C_ref*D/W^2:
% dC_star/dt_star + u_star(y_star)*dC_star/dx_star = d2C_star/dx_star^2 + d2C_star/dy_star^2

% convert the velocity profile u(y) to dimensionless form:
% u(y) = 3/2 * u_bar * (1 - 4*(y/W)^2)
% Pe = u_bar*W/D -> u_bar = Pe*D/W
% u = u_star*D/W and y/W = y_star, so:
% u_star*D/W = 3/2 * (Pe*D/W) * (1 - 4*y_star^2)
% u_star(y_star) = 3/2 * Pe * (1 - 4*y_star^2)

% dimensionless domain: 0 <= x_star <= 5,  -0.5 <= y_star <= 0.5
% Pe is the only parameter left in the equation, so Pe = 1, 5, 10 is set through u_bar only for the next tasks
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% T1: base case

% Parameters needed
Pe = 1; % Peclet number
dt = 0.005; % dimensionless time step

R = 0.2; % cloud radius
xc = 0.9; % cloud centre in the x direction
yc = 0; % cloud centre in the y direction

t_end = 1; % run to t* = 1
omega = 1; % relaxation factor
tol = 1e-6; % Gauss-Seidel tolerance, Equation (13)

W = 1; % channel width
L = 5*W; % channel length

% grid/boundary conditions
Nx = 50;
Ny = 10;
h = 5/Nx; % grid spacing for the mesh, dx* = dy* = h*

x = linspace(0, 5, Nx+1); % x* between 0 and 5
y = linspace(-0.5, 0.5, Ny+1); % y* between -0.5 and 0.5
[X, Y] = meshgrid(x, y); % using the meshgrid command

% initial conditions
r = sqrt((X - xc).^2 + (Y - yc).^2); % radial distance
C = 0.5*(1 + cos(pi*r/R)) .* (r <= R); % cosine distribution
C(:,1) = 0; % inlet conc

% figure plot for the initial case to check if everything is working!
figure
contourf(x, y, C, 30, 'LineStyle', 'none')
axis equal tight
colormap(jet)
xlabel('x^*')
ylabel('y^*')
title('Initial concentration C^*, t^* = 0')

% discretised equation variables - this i dont understand %%%%%%%%%
lam = dt/h^2; % lambda = dt/h^2
u = 1.5*Pe*(1 - 4*y.^2); % u*(y*), zero at both walls
sig = u*dt/(2*h); % sigma_j = u_j*dt/(2h), one value per row j

% step to t* = 0.25 to check first
for n = 1:round(0.25/dt)
    [C, iters] = gs_step(C, lam, sig, omega, tol, 20000);
end
jc = Ny/2 + 1; % centreline row
[Cpk, ipk] = max(C(jc,:));
fprintf('t* = 0.25: peak centreline C* = %.4f at x* = %.2f (%d GS iterations in last step)\n', Cpk, x(ipk), iters);






%% T2: spatial grid convergence



%% T3: time step sensitivity



%% T4: influence of Pe



%% T5 Influence of the Relaxation Factor



%% T6 Treatment of Neumann Boundary Conditions



%% local functions
% this function will be used for all the cases to save
function [C, k] = gs_step(C_old, lam, sig, omega, tol, maxIter)
% One backward Euler time step, solved by Gauss-Seidel
% inlet i = 1 is fixed at 0
% walls and outlet use ghost nodes with ghost = boundary value
[nRows, nCols] = size(C_old);
Ny = nRows - 1;
Nx = nCols - 1;
C = C_old; % initial guess: previous time level

for k = 1:maxIter
    C_prev = C; % values from iteration k-1 (like Told)
    % 1. Interior nodes
    aP = 1 + 4*lam;
    for j = 2:Ny
        for i = 2:Nx
            rhs = C_old(j,i) + (lam + sig(j))*C(j,i-1) + (lam - sig(j))*C(j,i+1) + lam*(C(j-1,i) + C(j+1,i));
            C(j,i) = omega*(rhs/aP) + (1 - omega)*C(j,i);
        end
    end
    
    % 2. Lower wall (j = 1) ghost below = C(1,i), u = 0 so sigma = 0
    j = 1;
    aP = 1 + 3*lam;
    for i = 2:Nx
        rhs = C_old(j,i) + lam*(C(j,i-1) + C(j,i+1)) + lam*C(j+1,i);
        C(j,i) = omega*(rhs/aP) + (1 - omega)*C(j,i);
    end
    
    % 3. Upper wall (j = Ny+1) ghost above = C(Ny+1,i), sigma = 0
    j = Ny + 1;
    aP = 1 + 3*lam;
    for i = 2:Nx
        rhs = C_old(j,i) + lam*(C(j,i-1) + C(j,i+1)) + lam*C(j-1,i);
        C(j,i) = omega*(rhs/aP) + (1 - omega)*C(j,i);
    end
    
    % 4. Outlet (i = Nx+1): ghost east = C(j,Nx+1)
    i = Nx + 1;
    for j = 2:Ny
        aP = 1 + 3*lam + sig(j);
        rhs = C_old(j,i) + (lam + sig(j))*C(j,i-1) + lam*(C(j-1,i) + C(j+1,i));
        C(j,i) = omega*(rhs/aP) + (1 - omega)*C(j,i);
    end
    
    % 5. Outlet, lower corner (i = Nx+1, j = 1): two ghosts, sigma = 0
    i = Nx + 1;  j = 1;
    aP = 1 + 2*lam;
    rhs = C_old(j,i) + lam*C(j,i-1) + lam*C(j+1,i);
    C(j,i) = omega*(rhs/aP) + (1 - omega)*C(j,i);
    
    % 6. Outlet, upper corner (i = Nx+1, j = Ny+1): two ghosts, sigma = 0
    i = Nx + 1;  j = Ny + 1;
    aP = 1 + 2*lam;
    rhs = C_old(j,i) + lam*C(j,i-1) + lam*C(j-1,i);
    C(j,i) = omega*(rhs/aP) + (1 - omega)*C(j,i);
    
    % convergence check, Equation (13), over all nodes
    if max(abs(C(:) - C_prev(:))) / max(abs(C(:))) < tol
        return
    end
end
warning('GS did not converge in %d iterations.', maxIter);
end