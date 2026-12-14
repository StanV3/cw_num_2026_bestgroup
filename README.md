# cw_num_2026_bestgroup
Numerical methods 2026 coursework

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