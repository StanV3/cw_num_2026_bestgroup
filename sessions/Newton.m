function [fun_v, ite, root, rel_err] = Newton(x0, fun, tol, ite_max, dfun_dV)
%% Notations for inputs and outputs
% INPUTS:
% x0:       initial guess of the root
% fun:      function to be solved;
% tol:      tolerance for relative error
% ite_max:  maximum number of iteration allowed

% OUTPUTS:
% fun_v:    value of function
% ite:      number of iterations
% root:     root of the function
% rel_er:   relative error
% dfun_dV:  first order derivative of the function with respect to V
%
%% Loop to find roots until the stopping criterion is met

% initialize the variables used in the while loop
ite     = 0;
rel_err = 100;
x_i     = x0;

% loop to find roots
while rel_err >= tol

    x_i_plus_one = x_i - fun(x_i)/dfun_dV(x_i);
    rel_err = 100*abs((x_i_plus_one - x_i)/x_i_plus_one);
    x_i = x_i_plus_one;
    ite = ite + 1;
    
    if ite >= ite_max
        break
    end
    
end
%
%% Generate other outputs for the function

root = x_i;
fun_v = fun(x_i);
%
end

