 % clear all contents, close all plots
clear all
close all
clc

% specify the length and width of the domain
L = 1;
W = 1;

% specify the number of discretized nodes on x and y direction respectively
nx = 11;
ny = 10;

% calculate the size of the interval on x and y direction respectively
dx = L/(nx-1);
dy = W/(ny-1);

% calculate the position of each node on the x direction
x = linspace(0,L,nx)';
y = linspace(0,W,ny)';

% specify the pressure on the top and bottom
P_top = 0;
P_bottom = 10000*sin(pi*x/L);

% define parameters
miu = 0.001;
k   = 10^(-12); 
phi = 0.2;
c   = 10^-9; 

% calculate the integrated parameter, denoted as a, which is used
% frequently in the equations
a = phi*miu*c/k;

% calculate the total number of the unknowns
n_total = nx*ny;

% determine the time step, dt, using the minimum of dx and dy
minimum_interval = min([dx,dy]);
dt = minimum_interval^2/a;

%% initialize matrix A and then start the construction of it
A = zeros(n_total);

% -------------------------------- inner nodes
for iy = 2:ny-1
    for ix = 2:nx-1
        ic = (iy-1)*nx + ix; % Cell Number
        A(ic,ic+nx) = 1/dy^2;
        A(ic,ic-nx) = 1/dy^2;
        A(ic,ic+1)  = 1/dx^2;
        A(ic,ic-1)  = 1/dx^2;
        A(ic,ic)    = -2/dx^2 - 2/dy^2 - a/dt;
    end
end

% -------------------------------- bottom nodes
iy = 1;
for ix = 2:nx-1
    ic = (iy-1)*nx + ix; % Cell Number
    A(ic,ic+nx) = 1/dy^2;
    A(ic,ic+1)  = 1/dx^2;
    A(ic,ic-1)  = 1/dx^2;
    A(ic,ic)    = -2/dx^2 - 2/dy^2 - a/dt;
end

% -------------------------------- top nodes
iy = ny;
for ix = 2:nx-1
    ic = (iy-1)*nx + ix; % Cell Number
    A(ic,ic-nx) = 1/dy^2;
    A(ic,ic+1)  = 1/dx^2;
    A(ic,ic-1)  = 1/dx^2;
    A(ic,ic)    = -2/dx^2 - 2/dy^2 - a/dt;
end

% -------------------------------- left nodes
ix = 1;
for iy=2:ny-1
    ic = (iy-1)*nx + ix; % Cell Number
    A(ic,ic+nx) = 1/dy^2;
    A(ic,ic-nx) = 1/dy^2;
    A(ic,ic+1)  = 1/dx^2;
    A(ic,ic)    = -1/dx^2 - 2/dy^2 - a/dt;
end

% -------------------------------- right nodes
ix = nx;
for iy=2:ny-1
    ic = (iy-1)*nx + ix; % Cell Number
    A(ic,ic+nx) = 1/dy^2;
    A(ic,ic-nx) = 1/dy^2;
    A(ic,ic-1)  = 1/dx^2;
    A(ic,ic)    = -1/dx^2 - 2/dy^2 - a/dt;
end

% -------------------------------- bottom left node
ix = 1; iy = 1;
ic = (iy-1)*nx + ix; % Cell Number
A(ic,ic+nx) = 1/dy^2;
A(ic,ic+1) = 1/dx^2;
A(ic,ic) = -1/dx^2 - 2/dy^2 - a/dt;

% -------------------------------- bottom right node
ix = nx; iy = 1;
ic = (iy-1)*nx + ix; % Cell Number
A(ic,ic+nx) = 1/dy^2;
A(ic,ic-1) = 1/dx^2;
A(ic,ic) = -1/dx^2 - 2/dy^2 - a/dt;

% -------------------------------- top left node
ix = 1; iy = ny;
ic = (iy-1)*nx + ix; % Cell Number
A(ic,ic-nx) = 1/dy^2;
A(ic,ic+1) = 1/dx^2;
A(ic,ic) = -1/dx^2 - 2/dy^2 - a/dt; 

% -------------------------------- top right node
ix = nx; iy = ny;
ic = (iy-1)*nx + ix; % Cell Number
A(ic,ic-nx) = 1/dy^2;
A(ic,ic-1) = 1/dx^2;
A(ic,ic) = -1/dx^2 - 2/dy^2 - a/dt;

%% another approach for constructing matrix A
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Select the commands below, right click and uncomment to execute these commands. By doing this
% the matrix A constructed from row 42 to row 122 will be overwritten and covered, but following 
% commands result in the same matrix A as from row 42 to row 122. You can also select and right 
% click to make row to 42 to row 122 as comments to have MATLAB not execute row 42 to row 122.
% For the built-in commands eye(), diag() and kron(), please check them online.

% diag_block = eye(nx)*(-2/dx^2 - 2/dy^2 - a/dt);
% diag_block = diag_block + diag(ones(nx-1,1)*1/dx^2,1);
% diag_block = diag_block + diag(ones(nx-1,1)*1/dx^2,-1);
% 
% A = kron(eye(ny-2),diag_block);
% A = A + diag(ones(n_total-nx,1)*1/dy^2,nx);
% A = A + diag(ones(n_total-nx,1)*1/dy^2,-(nx));
% for i = 1:ny-2
%     A((i-1)*nx+1,(i-1)*nx+1) = -1/dx^2 - 2/dy^2 - a/dt;
%     A(i*nx,i*nx) = -1/dx^2 - 2/dy^2 - a/dt;
% end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Computing

% initialize matrix B
B = zeros(n_total,1);

% initial condition
P_previous =zeros(n_total,1);

% initialize time step and start the loop
timestep = 0;

% initialize plotting settings
set(gca,'nextplot','replacechildren');
set(gcf,'Renderer','zbuffer');

while timestep < 10
    
    % assign new value for the time step
    timestep = timestep + 1;
    
    % calculate matrix B for the current time step
    B(1:nx) = -P_previous(1:nx)*a/dt - P_bottom/(dy^2);
    B((ny-1)*nx+1:end) = -P_previous((ny-1)*nx+1:end)*a/dt-P_top/(dy^2);
    B(nx+1:(ny-1)*nx) = -P_previous(nx+1:(ny-1)*nx)*a/dt;
    
    % calculate matrix P for the current time step using backslash
    P_current = A\B;
    
    % check the difference of pressure of each node between two consecutive timesteps
    difference_check = P_current-P_previous;
    
    % store matrix P for the current time step so that it can be used for the next time step
    
    P_previous = P_current;
    
    % convert the column P_current into 2D matrix for visualizing and plotting
    P_visualize = reshape(P_current,nx,ny)';
    P_plot = P_visualize;
    P_visualize(1:end,:) = P_visualize(end:-1:1,:);
    
    % plottings
    figure(1)
    surf(P_plot,'EdgeColor','None');
    colorbar;
    caxis([P_top max(P_bottom)]);
    strmin = ['Time = ',num2str((timestep-1)*dt,'%1.5f'),' s'];
    text(0.1,0.95,strmin,'HorizontalAlignment','left','units','normalized');
    view(2);
    xlabel('x');
    ylabel('y');
    title('Pressure field (Pa)')
    AllPressureMatrix(timestep)=getframe(gca);
    
    figure(2)
    modulus = mod(nx,2);
    if modulus ==0     % in this case, P_visualize(Nx/2,:) and P_visualize(Nx/2+1,:) have same values
        P_mid = P_plot(:,nx/2);
    elseif modulus ~=0 % in this case, take the middle value
        P_mid = P_plot(:,(nx+1)/2);
    end
    
    plot(y,P_mid);
    title('2-D Line Plot of Pressure ')
    xlabel('Distance in Y direction (m)')
    ylabel('Pressure (Pa)')
    hold on
end

hold off
figure(3)
movie(AllPressureMatrix,3);
