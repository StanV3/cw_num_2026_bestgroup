
% This script takes an array (A) and divides it by 5 via MATLABs built in
% mod function.
% 
% The output returns the remainder from the division. If the output is
% zero, this means there is no remainder and the number is divisible by 5.
% The statement will print 'is divisible' or 'is not divisible' depending
% on if the result is equal to zero or not equal to zero. 

if mod(A,5) == 0
    disp('is divisible by 5')
else mod(A,5)~= 0
    disp('is not divisible by 5')
end

% % % --------------------------------------------------------------------

% This version adds a user input to the script and sets the input to the first
% arguement of the mod function. 
prompt = "Enter your number: ";
A = input(prompt)

% fprintf allows the concatenation of a string and the output variable as
% shown below. %d is the placeholder for the variable which is stated in
% the second arguement
if mod(A,5) == 0
    fprintf('%d is divisible by 5\n',A)
elseif mod(A,5)~= 0
    fprintf('%d is not divisible by 5\n', A)
end
