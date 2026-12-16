function d = nmpc_design(p,xs,Fbar,Ts,N,M,pumpMax,moveMax)
% Multiple shooting OCP using the course's CasADi functions.

import casadi.*

us = [300;300];
model = @(x,u,dist,p) FourTankSystem(0,x,u,dist,p);
X0 = repmat(xs,1,N+1);
U0 = repmat(us,1,N);
D0 = repmat(Fbar,1,N);

[opti,x,u,dist,x0] = casadiMultipleShooting( ...
    model,X0,U0,Ts,M,xs,D0,p);

ref = opti.parameter(2,N);
uPrev = opti.parameter(2,1);

z = diag(1./(p(12)*p(5:6)))*x(1:2,2:end);
err = z-ref;
du = [u(:,1)-uPrev u(:,2:end)-u(:,1:end-1)];
uDev = u-repmat(us,1,N);

% Match LMPC P9 weights (10, 0.1 and 1, squared).
J = 0.5*(100*sum(err(:).^2) + ...
         0.01*sum(uDev(:).^2) + sum(du(:).^2));
opti.minimize(J);


opti.subject_to(u(:) >= 0);
opti.subject_to(u(:) <= pumpMax);
opti.subject_to(du(:) >= -moveMax);
opti.subject_to(du(:) <= moveMax);

opti.subject_to(x(:)>=1);

p_opts = struct('print_time',false);
s_opts = struct('print_level',0,'max_iter',250, ...
    'tol',1e-5,'acceptable_tol',1e-4);
opti.solver('ipopt',p_opts,s_opts);

d.opti = opti;
d.x = x; d.u = u; d.dist = dist; d.x0 = x0;
d.ref = ref; d.uPrev = uPrev;
d.N = N;
d.Xguess = X0;
d.Uguess = U0;
end
