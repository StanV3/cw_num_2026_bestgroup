clear;clc;

All_data    = importdata("data.dat");
A_B         = All_data.data;
A_B_initial = A_B;

[n, ~] = size(A_B); % get the size of square matrix A

% ------------ ABOUT size() FUNCTION ------------ :

% MATLAB built-in function [nRows, nCols] = size(A)
% returns the length of the dimension of matrix A;
% '~' means we don't need the second output argument 
% therefore it is omitted by being replaced by '~'
% ------------------------------------------------

%% Forward elimination
for i = 1:n-1
    ratio = A_B(i+1:n,i)/A_B(i,i);
    Rows_new = A_B(i+1:n,:) - ratio.*A_B(i,:);
    A_B = [A_B(1:i,:); Rows_new];
end
%% Backward substitution
x    = zeros(n,1);
x(n) = A_B(end,end)/A_B(n,n);

for i = n-1:-1:1
    x(i) = (A_B(i,end) - sum(A_B(i,i+1:n)'.*x(i+1:n))) / A_B(i,i);
end
