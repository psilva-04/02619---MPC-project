function a=simulate_loop(m,p,d,plant,flow,noise,r,levelMax)
% Problem 11. The MPC sees noisy level deviations and the previous command.
% The simulator alone knows the true mass deviations and inflow disturbances.
T=size(noise,2); ns=round(p.Ts/p.dt); ny=size(noise,1);
a.t=(0:T)*p.Ts; a.z=zeros(2,T+1); a.F=zeros(2,T);
a.predicted=zeros(2,T); a.inflows=p.ds+flow(:,1:ns:end);
a.slack=nan(1,T); a.firstSlack=nan(2,T);
a.predictedExcess=zeros(1,T);
mass=zeros(4,1); prior=zeros(size(m.A,1),1); prev=[0;0];
for k=1:T
    % 1. Correct the prior with the current noisy measurement.
    y=mass(1:ny)/p.area+noise(:,k);
    post=prior+m.K*(y-m.C*prior);
    % 2. Solve the horizon problem, record the first command and prediction.
    [u,plan]=mpc_compute(d,post,prev,r);
    a.F(:,k)=p.us+u; a.predicted(:,k)=plan.Z(:,1);
    a.predictedExcess(k)=max([0;plan.Z(:)-levelMax]);
    if d.problem==10
        both=max(plan.lower,plan.upper);
        a.slack(k)=max(both(:)); a.firstSlack(:,k)=both(:,1);
    end
    % 3. Hold the command over 4 s. Both plants get the same 0.1 s forcing.
    for j=(k-1)*ns+(1:ns)
        if strcmp(plant,'linear')
            mass=p.Af*mass+p.Bf*u+p.Ef*flow(:,j);
        else
            h=p.hs+mass/p.area;
            q=p.a*sqrt(2*p.g*h);
            dm=p.Bc*a.F(:,k)+p.Ec*(p.ds+flow(:,j))-q;
            dm(1:2)=dm(1:2)+q(3:4);
            mass=mass+p.dt*dm;
            assert(all(isfinite(mass)) && all(p.hs+mass/p.area>=0),'Invalid height.');
        end
    end
    % 4. Evaluate the noise-free output and prepare the next prior.
    a.z(:,k+1)=mass(1:2)/p.area;
    prior=m.A*post+m.B*u; prev=u;
end
a.du=diff([p.us a.F],1,2);
end
