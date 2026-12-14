
% This takes the user input and sets it as the number of desired terms to
% be returned
prompt = "Enter desired number of terms: ";
N = input(prompt)


% This changes the format of the output (not a requirement but this can be
% useful to know).
format long g

% Here we set the first 3 terms of the array to the first 3 in the
% Fibonacci sequence. From there, we can write a for loop (from 3 to N(the
% number stated by the user input)). For each iteration we then say that
% i-1 (the previous term in the array) + i-2 (the term 2 places back)
% equals the next term.
N = 100;
f(1) = 0;
f(2) = 1;
f(3) = 1;
 for i = 3:N
     f(i) = f(i-1) + f(i-2);
 end

 disp(f)