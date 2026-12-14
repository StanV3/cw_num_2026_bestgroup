clear all
clc

%read file
filename = 'data.dat';
Ab = importdata(filename);
Ab = Ab.data();
A=Ab(:,1:size(Ab,2)-1);
b=Ab(:,size(Ab,2));
%backup A and b
A0=A;
b0=b;

%-------LU Decomposition-------
[L,U] = lu(A);
Z = L\b;
x_LU = U\Z;

%-------Gauss Elimination-------

% Forward elimination
Ab = [A,b];
n = length(A);

for i = 1:n-1
    ratio = zeros(n-i,1);
    ratio(1:end) = Ab(i+1:n,i)./Ab(i,i);
    Ab(i+1:end,i:end) = Ab(i+1:end,i:end) - ratio(1:end).*Ab(i,i:end);
end

% Back substitution (1st approach)
A_GE_1 = Ab(:,1:end-1);
b_GE_1 = Ab(:,end);

x_GE_1 = zeros(n,1);
x_GE_1(n) = b_GE_1(n)/A_GE_1(n,n);
% The outer loop runs from the second-to-last row (n-1) up to the first row (1), moving upward in the matrix.
% The inner loop computes the sum of all known terms on the right side of the current equation.
for i = n-1:-1:1
    summation_1 = 0;
    for j = n-1:-1:i
        summation_1 = summation_1 + A_GE_1(i,j+1)*x_GE_1(j+1);
    end
    x_GE_1(i) = (b_GE_1(i) - summation_1)/A_GE_1(i,i);
end

% Back substitution (2nd approach)
A_GE_2 = Ab(:,1:end-1);
b_GE_2 = Ab(:,end);

x_GE_2 = zeros(n,1);
x_GE_2(n) = b_GE_2(n)/A_GE_2(n,n);

for i = n-1:-1:1
    column = A_GE_2(i,i+1:end)';
    s = column(1:end).*x_GE_2(i+1:end);
    summation_2 = sum(s,'all');
    x_GE_2(i) = (b_GE_2(i) - summation_2)/A_GE_2(i,i);
end