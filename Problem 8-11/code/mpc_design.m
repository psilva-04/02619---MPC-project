function d=mpc_design(m,p,problem,settings)
% Build the prediction and cost matrices once. Stack two variables per time.
N=settings.horizon;
d.problem=problem; d.N=N; n=2*N;
d.Phi=zeros(n,size(m.A,1)); d.Gamma=zeros(n);
C=m.Cz;
for i=1:N
    rows=2*i-1:2*i;
    d.Gamma(rows,1:2)=C*m.B;
    if i>1
        d.Gamma(rows,3:2*i)=d.Gamma(rows-2,1:2*i-2);
    end
    C=C*m.A;
    d.Phi(rows,:)=C;
end
difference=eye(N);
if N>1, difference=difference-diag(ones(N-1,1),-1); end
d.L=kron(difference,eye(2));
d.E=eye(n,2);                          % moves = L*U - E*u_previous
% Weight factors 10, 0.1, 1 are squared in the quadratic objective.
d.GQ=100*d.Gamma';
H=d.GQ*d.Gamma+0.01*eye(n)+d.L'*d.L;
d.H=(H+H')/2;
if problem==8
    d.R=chol(d.H);                     % R'*R = H
    return
end
d.lb=repmat(-p.us,N,1); d.ub=repmat(settings.pumpMax-p.us,N,1);
d.A=d.L; d.rate=settings.moveMax;
if problem==10
    d.lo=repmat(-p.hs(1:2),N,1); d.hi=settings.levelMax*ones(n,1);
    % Scale slack variables by sqrt(rho) for numerical conditioning.
    I=speye(n); O=sparse(n,n); rho=1e5;
    d.scale=sqrt(rho); d.H=blkdiag(sparse(d.H),I,I);
    d.A=[sparse(d.L) O O; sparse(d.Gamma) I/d.scale O; sparse(d.Gamma) O -I/d.scale];
    d.lb=[d.lb;zeros(2*n,1)]; d.ub=[d.ub;inf(2*n,1)];
end
end
