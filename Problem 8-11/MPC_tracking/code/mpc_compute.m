function [u,plan]=mpc_compute(d,x,previous,r)
% At each sample, solve for a sequence. Only its first two entries are applied.
b=d.Phi*x; offset=d.E*previous; n=2*d.N;
g=d.GQ*(b-repmat(r,d.N,1))-d.L'*offset;
plan.lower=[]; plan.upper=[];
if d.problem==8
    U=-(d.R\(d.R'\g));                 % solve H*U = -g
else
    bl=offset-d.rate; bu=offset+d.rate;
    if d.problem==10
        bl=[bl;d.lo-b;-inf(n,1)]; bu=[bu;inf(n,1);d.hi-b];
        g=[g;zeros(2*n,1)];
    end
    [v,info]=qpsolver(d.H,g,d.lb,d.ub,d.A,bl,bu,[]);
    if info.exitflag<=0 || numel(v)~=numel(g) || any(~isfinite(v))
        error('P%d quadprog failed (exit flag %d).',d.problem,info.exitflag);
    end
    Av=d.A*v;
    violation=max([0;d.lb-v;v-d.ub;bl-Av;Av-bu]);
    assert(violation<=1e-5,'QP constraint residual exceeds 1e-5.');
    U=v(1:n);
    if d.problem==10
        plan.lower=reshape(v(n+1:2*n),2,[])/d.scale;
        plan.upper=reshape(v(2*n+1:end),2,[])/d.scale;
    end
end
u=U(1:2);
plan.U=reshape(U,2,[]);
[plan.Z,plan.du]=mpc_predict(d,x,U,previous);
end
