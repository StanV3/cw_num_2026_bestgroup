function [fun_v, ite, root, rel_err] = Secant(x_i_minus_one, x_i, fun, tol, ite_max)
%% Notations for inputs and outputs
% INPUTS:
% x_i_minus_one:       x(i-1)
% x_i:       x(i)
% fun:      function to be solved;
% tol:      tolerance for relative error
% ite_max:  maximum number of iteration allowed

% OUTPUTS:
% fun_v:    value of function
% ite:      number of iterations
% root:     root of the function
% rel_er:   relative error
%
%% Loop to find roots until the stopping criterion is met

% initialize the variables used in the while loop
ite     = 0;
rel_err = 100;

% loop to find roots
while rel_err >= tol

    x_i_plus_one = x_i - fun(x_i)*(x_i_minus_one - x_i)/(fun(x_i_minus_one) - fun(x_i));
    rel_err = 100*abs((x_i_plus_one - x_i)/x_i_plus_one);
    x_i_minus_one = x_i;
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

