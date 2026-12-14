
% This generates a random number from 0 to 1. 
x = 0+(1-0)*rand(1);
y = 0.95;

% This loop says that while x is smaller than or equal to y, reset x and iterate again.
% This will only stop when this statement is untrue, i.e. when x is larger
% than y.
while x <= y
    disp(x);
    x = 0+(1-0)*rand(1);
end

% Display the final result. 
disp(x);


% Using an if statement inside a for loop to crreate an algorithm that
% works differently but to the same end as the previous while loop. 
% 
% Using this method, we can also explicitly state the number fo times we wish to iterate.  
for i = 1:100
    if x <= y
        disp(x)
        x = 0+(1-0)*rand(1);
    elseif x >= y
    end
end

disp(x);
