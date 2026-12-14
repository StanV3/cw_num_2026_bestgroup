
% Defining as a function called 'odd_even' which takes arguements A.
function B = odd_even(A)

% numel(A) gets the length of the array which we can then use to state how
% many times we run through the for loop. 
% 
% Then we can simply use the mod function to assess whether the given
% number (each one in the array) is odd or even by finding the remainder
% when dividing by 2.
% 
% We then output 1 or 0 dpending on if we get a remainder or not.
for i = 1:numel(A)
    if mod(i,2) == 0
        B(i) = 1;
    else 
        B(i) = 0;
    end
end

disp(B)