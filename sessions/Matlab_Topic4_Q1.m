clear;clc;close;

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

% Specify number of nodes in x and y directions
nx = 25;
ny = 25;

% Specify the length of each side
Lx = 1;
Ly = 1;

% Compute the size of intervals between
% neighboring nodes in x and y directions
dx = Lx/(nx - 1);
dy = Ly/(ny - 1);

% Specify the given boundary temperatures
T_top    = 600;
T_bottom = 900;
T_left   = 400;
T_right  = 800;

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
        ic = (iy -  1)*nx + ix;

        A(ic,ic) = -2/dx^2 - 2/dy^2; % T(i,j)
        A(ic,ic-1) = 1/dx^2;        % T(i-1,j)
        A(ic,ic+1) = 1/dx^2;        % T(i+1,j)
        A(ic,ic-nx) = 1/dy^2;       % T(i,j-1)
        A(ic,ic+nx) = 1/dy^2;       % T(i,j+1)

        B(ic) = 0;
    end
end

% 2. Nodes on the left edge
ix = 1;
for iy = 2:ny-1

    ic = (iy -  1)*nx + ix;

    A(ic,ic) = -2/dx^2 - 2/dy^2; % T(i,j)
    A(ic,ic+1) = 1/dx^2;        % T(i+1,j)
    A(ic,ic-nx) = 1/dy^2;       % T(i,j-1)
    A(ic,ic+nx) = 1/dy^2;       % T(i,j+1)

    B(ic) = -T_left/dx^2;
end

% 3. Node on the top left corner
ix = 1;
iy = ny;

ic = (iy -  1)*nx + ix;

A(ic,ic) = -2/dx^2 - 2/dy^2; % T(i,j)
A(ic,ic+1) = 1/dx^2;        % T(i+1,j)
A(ic,ic-nx) = 1/dy^2;       % T(i,j-1)

B(ic) = -T_left/dx^2 - T_top/dy^2;


% 4. Nodes on the right edge
ix = nx;
for iy = 2:ny-1
    ic = (iy-1)*nx + ix;

    A(ic,ic)   = -2/dx^2 - 2/dy^2;
    A(ic,ic-1) = 1/dx^2;
    A(ic,ic-nx) = 1/dy^2;
    A(ic,ic+nx) = 1/dy^2;

    B(ic) = -T_right/dx^2;
end


% 5. Nodes on the bottom edge
iy = 1;
for ix = 2:nx-1
    ic = (iy-1)*nx + ix;

    A(ic,ic)   = -2/dx^2 - 2/dy^2;
    A(ic,ic-1) = 1/dx^2;
    A(ic,ic+1) = 1/dx^2;
    A(ic,ic+nx) = 1/dy^2;

    B(ic) = -T_bottom/dy^2;
end


% 6. Nodes on the top edge
iy = ny;
for ix = 2:nx-1
    ic = (iy-1)*nx + ix;
    A(ic,ic)   = -2/dx^2 - 2/dy^2;
    A(ic,ic-1) = 1/dx^2;
    A(ic,ic+1) = 1/dx^2;
    A(ic,ic-nx) = 1/dy^2;

    B(ic) = -T_top/dy^2;
end


% 7. Node on the bottom left corner
ix = 1;
iy = 1;
ic = (iy-1)*nx + ix;

A(ic,ic)   = -2/dx^2 - 2/dy^2;
A(ic,ic+1) = 1/dx^2;
A(ic,ic+nx) = 1/dy^2;

B(ic) = -T_left/dx^2 - T_bottom/dy^2;


% 8. Node on the bottom right corner
ix = nx;
iy = 1;
ic = (iy-1)*nx + ix;

A(ic,ic)   = -2/dx^2 - 2/dy^2;
A(ic,ic-1) = 1/dx^2;
A(ic,ic+nx) = 1/dy^2;

B(ic) = -T_right/dx^2 - T_bottom/dy^2;



% 9. Node on the top right corner
ix = nx;
iy = ny;
ic = (iy-1)*nx + ix;

A(ic,ic)   = -2/dx^2 - 2/dy^2;
A(ic,ic-1) = 1/dx^2;
A(ic,ic-nx) = 1/dy^2;

B(ic) = -T_right/dx^2 - T_top/dy^2;

%% Solve for the unknown matrix [T]

error = 100;
iterations = 0;

T = ones(nx*ny,1)*100; 

Method = 1; % 1 means gauss_seidel and 2 means SOR

while error > 10^-6

    iterations = iterations + 1;
    % Transfer the temperature values to an array
    Told = T;
    %iterating through all the equations
    for iy = 1:ny

        for ix = 1:nx
            ic = (iy-1)*nx+ix;
            % sum the terms based on the updated temperature values
            sum1 = 0;
            for jc = 1:ic-1
                sum1 = sum1 + A(ic,jc)*T(jc);
            end
            % sum the terms based on the not updated temperature values
            sum2 = 0;
            for jc = ic+1:nx*ny
                sum2 = sum2 + A (ic,jc)*T(jc);
            end
            
            if Method == 1
                T(ic) = (1/(A(ic,ic)))*(B(ic)-sum1-sum2);
            elseif Method == 2
                Ome = 1.2;
                T(ic) = (1/(A(ic,ic)))*(Ome*(B(ic)-sum1-sum2))+(1-Ome)*T(ic);
            end

        end
    end

error = max(T(ic)-Told(ic));
end

 
%% Reshape [T] and plot

T_reshape = reshape(T,nx,ny)';

x = linspace(0,Lx,nx);
y = linspace(0,Ly,ny);

subplot(1,2,1)
surf(x,y,T_reshape)
subplot(1,2,2)
[c,d]=contourf(x,y,T_reshape);
clabel(c,d)
colormap(jet)
