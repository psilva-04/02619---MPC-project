function [x,info]=qpsolver(H,g,l,u,A,bl,bu,xinit)
% Drin's Problem 7 interface. Keep only the finite sides of bl <= A*x <= bu.
Ai=[A;-A]; bi=[bu;-bl]; keep=isfinite(bi);
options=optimset('Display','off','MaxIter',500);
[x,info.fval,info.exitflag,info.output]=quadprog(H,g,Ai(keep,:),bi(keep),...
    [],[],l,u,xinit,options);
end
