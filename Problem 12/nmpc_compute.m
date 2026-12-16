function [uk,d,plan,solveTime] = nmpc_compute(d,xhat,uPrev,r)
% xhat = [four masses; estimated F3; estimated F4].
% The two estimated inflows stay constant over the entire horizon.

opti = d.opti;
opti.set_value(d.x0,xhat(1:4));
opti.set_value(d.dist,repmat(xhat(5:6),1,d.N));
opti.set_value(d.ref,repmat(r,1,d.N));
opti.set_value(d.uPrev,uPrev);

opti.set_initial(d.x,d.Xguess);
opti.set_initial(d.u,d.Uguess);

tic
sol = opti.solve();
solveTime = toc;

plan.X = full(sol.value(d.x));
plan.U = full(sol.value(d.u));
uk = plan.U(:,1);

d.Xguess = [plan.X(:,2:end) plan.X(:,end)];
d.Uguess = [plan.U(:,2:end) plan.U(:,end)];
end
