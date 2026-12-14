function [fun_v, ite, root, rel_err] = Bisection(xl, xu, fun, tol, ite_max)
%% Notations for inputs and outputs
% INPUTS:
% xl:       lower bound
% xu:       upper bound
% fun:      function to be solved;
% tol:      tolerance for relative error
% ite_max:  maximum number of iteration allowed

% OUTPUTS:
% fun_v:    value of function
% ite:      number of iterations
% root:     root of the function
% rel_er:   relative error
%
%% Check if initial points are feasible

fun_l = fun(xl);
fun_u = fun(xu);

if fun_l*fun_u >=0
    error('Please specify another lower/upper bound');
end
%
%% Loop to find roots until the stopping criterion is met

% initialize the variables used in the while loop
ite     = 0;
xr      = xl;
rel_err = 100;

% loop to find roots
while rel_err >= tol
    
    root_old = xr;
    root_new = (xl + xu)/2;
    rel_err = 100*abs((root_new - root_old)/root_new);
    fun_new = fun(root_new);
    
    if fun_new*fun(xl) <= 0
        xu = root_new;
    elseif fun_new*fun(xu) <= 0
        xl = root_new;
    end
    
    xr    = root_new;
    ite   = ite + 1;
    
    if ite >= ite_max
        break
    end
    
end
%
%% Generate other outputs for the function

root = root_new;
fun_v = fun(root_new);
%
end
