clear
clc
f = @ myParabola;
b = f([2,4,8],1);

%%

fun = @(V) R*T./V + beta./V.^2 + gamma./V.^3 + delta./V.^4 - P;
dfun_dV = @(V) -R*T./(V.^2) - 2*beta./(V.^3) - 3*gamma./(V.^4) - 4*delta./(V.^5);
fun_l = fun(1)



