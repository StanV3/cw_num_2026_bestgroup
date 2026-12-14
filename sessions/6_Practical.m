clear;clc;close all;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% The indexing of each node is as following:

% (y direction)

%  j=ny  _______________________________________________________      
% j=ny-1 |________|________|________|________|________|________|      
%   .    |________|________|________|________|________|________|      
%   .    |________|________|________|________|________|________|      
%   .    |________|________|________|________|________|________|      
%  j=4   |________|________|________|________|________|________|      
%  j=3   |________|________|________|________|________|________|      
%  j=2   |________|________|________|________|________|________|      
%        |________|________|________|________|________|________|        
%     i(j)=1     i=2      i=3   .........  i=nx-2   i=nx-1   i=nx    
%                                                         (x direction)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Specify necessary parameters

% Specify the length of each side
Lx = input('Length in x direction (m), Lx='); % m
Ly = input('Length in y direction (m), Ly='); % m

% Specify number of discrete nodes in x and y directions
nx = input('Number of discrete nodes in x direction, nx='); % even
while mod(nx,2) ~= 0
    fprintf('Please input an even number for nx')
    fprintf('\n')
    nx = input('nx:');
end
ny = input('Number of discrete nodes in y direction, ny=');

% Compute the size of intervals between
% neighboring nodes in x and y directions
dx = Lx/(nx - 1);
dy = Ly/(ny - 1);

% Specify the given parameters
kx    = 1E-12; % m^2
ky    = 1E-13; % m^2
mu    = 1E-3;  % Pa*s
v_in     = 1E-6;  % m/s
P_bot = 0;     % Pa


%% Construction of matrix [A] and [B] in [A][T]=[B]

% Number of nodes in x direction: nx
% Number of nodes in y direction: ny

N_unknown = nx*ny; % Total number of unknowns

% Initialise [A] and [B]
A = zeros(N_unknown,N_unknown); 
B = zeros(N_unknown,1);

% 1. Inner nodes
for iy = 2:ny-1
    for ix = 2:nx-1

        ic = (iy - 1)*nx + ix;

        A(ic,ic)    = -2*kx/mu/dx^2 - 2*ky/mu/dy^2; % P(i,j)
        A(ic,ic-1)  = kx/mu/dx^2;                   % P(i-1,j)
        A(ic,ic+1)  = kx/mu/dx^2;                   % P(i+1,j)
        A(ic,ic-nx) = ky/mu/dy^2;                   % P(i,j-1)
        A(ic,ic+nx) = ky/mu/dy^2;                   % P(i,j+1)

        B(ic) = 0;

    end
end


% 2. Nodes on the left edge
ix = 1;
for iy = 2:ny-1

    ic = (iy - 1)*nx + ix;

    A(ic,ic)    = -1*kx/mu/dx^2 - 2*ky/mu/dy^2; % P(i,j)
    A(ic,ic+1)  = kx/mu/dx^2;                   % P(i+1,j)
    A(ic,ic-nx) = ky/mu/dy^2;                   % P(i,j-1)
    A(ic,ic+nx) = ky/mu/dy^2;                   % P(i,j+1)

    B(ic) = 0;

end


% 3. Nodes on the right edge
ix = nx;
for iy = 2:ny-1

    ic = (iy - 1)*nx + ix;

    A(ic,ic)    = -1*kx/mu/dx^2 - 2*ky/mu/dy^2; % P(i,j)
    A(ic,ic-1)  = kx/mu/dx^2;                   % P(i-1,j)
    A(ic,ic-nx) = ky/mu/dy^2;                   % P(i,j-1)
    A(ic,ic+nx) = ky/mu/dy^2;                   % P(i,j+1)

    B(ic) = 0;

end


% 4. Nodes on the top right edge
iy = ny;
for ix = nx/2+1 :nx-1

    ic = (iy - 1)*nx + ix;

    A(ic,ic)    = -2*kx/mu/dx^2 - 1*ky/mu/dy^2; % P(i,j)
    A(ic,ic-1)  = kx/mu/dx^2;                   % P(i-1,j)
    A(ic,ic+1)  = kx/mu/dx^2;                   % P(i+1,j)
    A(ic,ic-nx) = ky/mu/dy^2;                   % P(i,j-1)

    B(ic) = 0;

end


% 5. Nodes on the bottom left edge
iy = 1;
for ix = 2:nx/2

    ic = (iy - 1)*nx + ix;

    A(ic,ic)    = -2*kx/mu/dx^2 - 1*ky/mu/dy^2; % P(i,j)
    A(ic,ic-1)  = kx/mu/dx^2;                   % P(i-1,j)
    A(ic,ic+1)  = kx/mu/dx^2;                   % P(i+1,j)
    A(ic,ic+nx) = ky/mu/dy^2;                   % P(i,j+1)

    B(ic) = 0;

end


% 6. Nodes on the top left edge
iy = ny;
for ix = 2:nx/2

    ic = (iy - 1)*nx + ix;

    A(ic,ic)    = -2*kx/mu/dx^2 - 1*ky/mu/dy^2; % P(i,j)
    A(ic,ic-1)  = kx/mu/dx^2;                   % P(i-1,j)
    A(ic,ic+1)  = kx/mu/dx^2;                   % P(i+1,j)
    A(ic,ic-nx) = ky/mu/dy^2;                   % P(i,j-1)

    B(ic) = -v_in/dy;

end


% 7. Nodes on the bottom right edge
iy = 1;
for ix = nx/2+1:nx-1

    ic = (iy - 1)*nx + ix;

    A(ic,ic)    = -2*kx/mu/dx^2 - 2*ky/mu/dy^2; % P(i,j)
    A(ic,ic-1)  = kx/mu/dx^2;                   % P(i-1,j)
    A(ic,ic+1)  = kx/mu/dx^2;                   % P(i+1,j)
    A(ic,ic+nx) = ky/mu/dy^2;                   % P(i,j+1)

    B(ic) = -ky/mu*P_bot/dy^2;

end


% 8. Node on the top left corner
ix = 1;
iy = ny;

ic = (iy - 1)*nx + ix;

A(ic,ic)    = -1*kx/mu/dx^2 - 1*ky/mu/dy^2; % P(i,j)
A(ic,ic+1)  = kx/mu/dx^2;                   % P(i+1,j)
A(ic,ic-nx) = ky/mu/dy^2;                   % P(i,j-1)

B(ic) = -v_in/dy;


% 9. Node on the bottom right corner
ix = nx;
iy = 1;

ic = (iy - 1)*nx + ix;

A(ic,ic)    = -1*kx/mu/dx^2 - 2*ky/mu/dy^2; % P(i,j)
A(ic,ic-1)  = kx/mu/dx^2;                   % P(i-1,j)
A(ic,ic+nx) = ky/mu/dy^2;                   % P(i,j+1)

B(ic) = -ky/mu*P_bot/dy^2;


% 10. Node on the bottom left corner
ix = 1;
iy = 1;

ic = (iy - 1)*nx + ix;

A(ic,ic)    = -1*kx/mu/dx^2 - 1*ky/mu/dy^2; % P(i,j)
A(ic,ic+1)  = kx/mu/dx^2;                   % P(i+1,j)
A(ic,ic+nx) = ky/mu/dy^2;                   % P(i,j+1)

B(ic) = 0;


% 11. Node on the top right corner
ix = nx;
iy = ny;

ic = (iy - 1)*nx + ix;

A(ic,ic)    = -1*kx/mu/dx^2 - 1*ky/mu/dy^2; % P(i,j)
A(ic,ic-1)  = kx/mu/dx^2;                   % P(i-1,j)
A(ic,ic-nx) = ky/mu/dy^2;                   % P(i,j-1)

B(ic) = 0;



%% Solve for the unknown matrix [P]

P = A\B;
 
%% Reshape [P] and plot

P_reshape = reshape(P,nx,ny)';

x = linspace(0,Lx,nx);
y = linspace(0,Ly,ny);

subplot(1,2,1)
surf(x,y,P_reshape)
subplot(1,2,2)
[c,d]=contourf(x,y,P_reshape);
clabel(c,d)
colormap(jet)


figure
hold on
surf(P_reshape)
title('Pressure(Pa)')
xlabel('nx')
ylabel('ny')
colorbar
pbaspect([Lx/Ly 1 1])


