%% Clear comtent

clear all;
clc
%
%% Prepare the parameters used for calculation

% Read the data and assign the values of pressure and temperature
variables = load('data.dat');
P_all     = variables(:,1);
T_all     = variables(:,2) + 273.15;

% Input some parameters
A0  = 2.2789;
B0  = 0.05587;
a   = 0.01855;
b   = -0.01587;
c   = 128000;
R   = 0.08205;

% Calculate beta, gamma and delta with respect to different values of temperature
beta_all   = R.*T_all*B0 - A0 - R*c./T_all.^2;
gamma_all  = -R.*T_all*B0*b + A0*a - R*c*B0./T_all.^2;
delta_all  = R*B0*b*c./T_all.^2;

% Initialize the outputs of interest from each method as empty sets
solution = [];
function_value_at_final_iteration = [];
relative_error_at_final_iteration = [];

% Set the tolerance and maximum iteration number for termination
tol     = 0.0001;
ite_max = 1000;

% Select the method for solving the problem
method = 1; % Select 1 for bisection method
            % Select 2 for secant method
            % Select 3 for Newton method
%
%% Solve the problem sequencely from the first to the last pair of pressure and temperature
            
for i = 1:length(variables)
    
    % Select each pair of pressure and temperature
    T = T_all(i);
    P = P_all(i);
    
    % Select the corresponding beta, gamma and delta
    beta  = beta_all(i);
    gamma = gamma_all(i);
    delta = delta_all(i);
    
    % Construct the function with respect of V (the unknown)
    fun     = @(V) R*T./V + beta./V.^2 + gamma./V.^3 + delta./V.^4 - P;
    dfun_dV = @(V) -R*T./(V.^2) - 2*beta./(V.^3) - 3*gamma./(V.^4) - 4*delta./(V.^5);
    
    % Solve the problem generate outputs using different methods
    if method == 1
        xl = 0.01; xu = 100;
        [fun_v, ite, root, rel_er] = Bisection(xl, xu, fun, tol, ite_max);
        
        solution = [solution;root]; % This means append the root to the solution; 
        function_value_at_final_iteration = [function_value_at_final_iteration;fun_v];
        relative_error_at_final_iteration = [relative_error_at_final_iteration;rel_er];
    end
    
    if method == 2
        x1 = 0.01; x2 = 0.1;
        [fun_v, ite, root, rel_er] = Secant(x1, x2, fun, tol, ite_max);
        
        solution = [solution;root];
        function_value_at_final_iteration = [function_value_at_final_iteration;fun_v];
        relative_error_at_final_iteration = [relative_error_at_final_iteration;rel_er];
    end
    
    if method == 3
        x0 = 0.1;
        [fun_v, ite, root, rel_er] = Newton(x0, fun, tol, ite_max, dfun_dV);
        
        solution = [solution;root];
        function_value_at_final_iteration = [function_value_at_final_iteration;fun_v];
        relative_error_at_final_iteration = [relative_error_at_final_iteration;rel_er];
    end
    
end