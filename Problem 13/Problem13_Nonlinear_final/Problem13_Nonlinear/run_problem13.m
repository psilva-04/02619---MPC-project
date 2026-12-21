function results=run_problem13(mode,casadiDir)

if nargin<1, mode="all"; end
if nargin>1 && strlength(string(casadiDir))>0, addpath(char(casadiDir)); end
mode=string(mode); root=fileparts(mfilename('fullpath'));
dest=fullfile(root,'matlab_results');
if ~isfolder(dest), mkdir(dest); end
assert(~isempty(which('casadiMEX')),'Add the MATLAB CasADi binary folder to the path.');
assert(~isempty(which('linprog')),'Optimization Toolbox is required for LP comparisons.');
cases=readtable(fullfile(root,'data','cases.csv'),'TextType','string');

switch mode
    case "test"
        p13SelfTest(root,cases); results=table(); return
    case "one"
        cases=cases(1,:);
    case "report"
        cases=cases(ismember(cases.setName,["paired","extra"]),:);
    case {"paired","sensitivity","holdout","extra"}
        cases=cases(cases.setName==mode,:);
    case "all"
        % Every row of the fixed experiment design.
    otherwise
        error('Unknown run mode.');
end

rows=cell(height(cases),1);

for i=1:height(cases)
    j=cases(i,:);
    fprintf('%d/%d  %s\n',i,height(cases),j.key);
    [rows{i},d]=p13ClosedLoop(root,j,300);

    if j.seed==1 || (j.seed==5 && j.method=="E" && j.delta==2 && j.M==10)
        save(fullfile(dest,j.key+".mat"),'-struct','d');
    end
end

results=vertcat(rows{:});
writetable(results,fullfile(dest,mode+".csv"));

[G,summary]=findgroups(results(:,{'setName','scene','method','ny','delta','rho','N','M'}));

for field=["cost","litres","TV","hRMSE","dRMSE","oneRMSE","stored","seconds","cheap","peak","planRMS","witness","avoidable","dNom","maxSlack","primal","dual","comp"]
    summary.(field)=splitapply(@mean,results.(field),G);
end

summary.runs=splitapply(@numel,results.cost,G);
summary.failures=splitapply(@sum,results.fail,G);
summary.worst=splitapply(@max,results.peakDef,G);

disp(summary);
writetable(summary,fullfile(dest,mode+"_summary.csv"));

if ismember(mode,["report","paired","all"])
    p13Figures(dest,dest);
    p13Replay("matlab_results");
end
end


function y = FourTankHeights(x,p)
% Converts the four tank masses to levels.
% p = [a1 a2 a3 a4 A1 A2 A3 A4 gamma1 gamma2 g rho]'

A   = p(5:8);
rho = p(12);

h = x./(rho*A);

y = [
    h(1)
    h(2)
    h(3)
    h(4)
];
end


function [f,sigma] = FourTankSDE(t,xa,u,Fbar,aF,sigmaF,p,model)
% The augmented state is xa = [m1; m2; m3; m4; F3; F4].
% The stochastic differential equation is dxa = f dt + sigma dW.

m = xa(1:4);
F = xa(5:6);

dm = FourTankSystem(t,m,u,F,p);

switch lower(model)

    case 'brownian'
        driftF = zeros(2,1);

    case 'ou'
        driftF = aF*(Fbar - F);

    otherwise
        error('Unknown disturbance model.')
end

f = [
    dm
    driftF
];

sigma = [
    zeros(4,2)
    sigmaF*eye(2)
];
end


function dx = FourTankSystem(t,x,u,d,p)
% Deterministic nonlinear dynamics of the modified four-tank system.
% p = [a1 a2 a3 a4 A1 A2 A3 A4 gamma1 gamma2 g rho]'

a     = p(1:4);
A     = p(5:8);
gamma = p(9:10);
g     = p(11);
rho   = p(12);

F1 = u(1);
F2 = u(2);

F3 = d(1);
F4 = d(2);

h = x./(rho*A);

qout = a.*sqrt(2*g*h);

q1in = gamma(1)*F1;
q2in = gamma(2)*F2;
q3in = (1-gamma(2))*F2;
q4in = (1-gamma(1))*F1;

dx = rho * [
    q1in + qout(3) - qout(1)
    q2in + qout(4) - qout(2)
    q3in + F3      - qout(3)
    q4in + F4      - qout(4)
];
end


function p12CheckPumps(U,uPrevious,maxFlow,maxMove)
tolerance = 1e-3;

assert(all(isfinite(U),'all') && ...
    all(U>=-tolerance,'all') && ...
    all(U<=maxFlow+tolerance,'all'), ...
    'Pump magnitude bounds violated.');

assert(all(abs(diff([uPrevious U],1,2))<=maxMove+tolerance,'all'), ...
    'Pump move bounds violated.');
end


function [x,P,e,Re] = p12EKF(y,u,x,P,p,aF,sigma,elapsed,cfg)
% Same dynamics and Joseph update as Problem_12/FourTankCDEKF.m.

if elapsed>0
    [~,w] = ode45(@(t,w) predictionODE(t,w,u,p,cfg.Fbar,aF,sigma), ...
        [0 elapsed],[x;P(:)]);

    x = w(end,1:6)';
    P = reshape(w(end,7:end),6,6);
end

assert(isreal(x) && all(isfinite(x)) && all(x(1:4)>0), ...
    'P12:InvalidEKFState','Invalid predicted EKF state.');

P = (P+P')/2;

e = y-cfg.C*x;
Re = cfg.C*P*cfg.C'+cfg.R;
Re = (Re+Re')/2;

K = (P*cfg.C')/Re;

x = x+K*e;

IKC = eye(6)-K*cfg.C;
P = IKC*P*IKC'+K*cfg.R*K';
P = (P+P')/2;

assert(isreal(x) && all(isfinite(x)) && all(x(1:4)>0), ...
    'P12:InvalidEKFState','Invalid corrected EKF state.');
end


function x = p12SteadyMass(p,u,d)
% Solve the four steady-state balances from the top tanks down.

q3 = (1-p(10))*u(2)+d(1);
q4 = (1-p(9))*u(1)+d(2);

q = [
    p(9)*u(1)+q3
    p(10)*u(2)+q4
    q3
    q4
];

x = p(12)*p(5:8).*(q./p(1:4)).^2/(2*p(11));
end


function c=p13BuildLinear(cfg,N)
% Same P5 model, stacked inequalities and physical pricing as problem13_linear.

m=cfg.model;

n=2*N;
Phi=zeros(n,6);
G=zeros(n);
Z=m.C(1:2,:);

for i=1:N
    ix=2*i-1:2*i;
    Phi(ix,:)=Z*m.A^i;

    for j=1:i
        G(ix,2*j-1:2*j)=Z*m.A^(i-j)*m.B;
    end
end

D=kron(speye(N)-sparse(2:N,1:N-1,ones(1,N-1),N,N),speye(2));
O=sparse(n,n);

c.H=[D O;-D O;-sparse(G) -speye(n)];
c.lb=[-repmat(cfg.us,N,1);zeros(n,1)];
c.ub=[repmat(cfg.maxFlow-cfg.us,N,1);inf(n,1)];

c.G=G;
c.Phi=Phi;
c.N=N;

c.lp=optimoptions('linprog', ...
    'Display','none', ...
    'ConstraintTolerance',1e-8, ...
    'OptimalityTolerance',1e-9);
end


function c = p13BuildNMPC(p,cfg,N,pumpMax,moveMax,mode,penalty,M)
% Scaled masses and direct multiple shooting.
% The tracking branch is retained for a matched comparison.

import casadi.*

scale = p12SteadyMass(p,cfg.us,cfg.Fbar);

x = casadi.MX.sym('mass_scaled',4);
u = casadi.MX.sym('pump',2);
d = casadi.MX.sym('inflow',2);

drift = FourTankSystem(0,scale.*fmax(x,1e-8),u,d,p)./scale;

f = casadi.Function('p13_drift',{x,u,d},{drift});

xNext = x;
step = cfg.Ts/M;

for m = 1:M
    k1 = f(xNext,u,d);
    k2 = f(xNext+step*k1/2,u,d);
    k3 = f(xNext+step*k2/2,u,d);
    k4 = f(xNext+step*k3,u,d);

    xNext = xNext+step*(k1+2*k2+2*k3+k4)/6;
end

F = casadi.Function('p13_transition',{x,u,d},{xNext});
F = F.expand();

opti = casadi.Opti();

X = opti.variable(4,N+1);
U = opti.variable(2,N);

x0 = opti.parameter(4,1);
inflow = opti.parameter(2,1);
previous = opti.parameter(2,1);
reference = opti.parameter(2,1);

opti.subject_to(X(:,1)==x0);
opti.subject_to(X(:)>=repmat(1./scale,N+1,1));

opti.subject_to(U(:)>=0);
opti.subject_to(U(:)<=pumpMax);

moves = [U(:,1)-previous, U(:,2:end)-U(:,1:end-1)];

opti.subject_to(moves(:)>=-moveMax);
opti.subject_to(moves(:)<=moveMax);

% Independent shooting intervals.
residual = X(:,2:end)-F(X(:,1:end-1),U,repmat(inflow,1,N));
opti.subject_to(residual(:)==0);

Z = cfg.C(1:2,1:4)*diag(scale)*X(:,2:end);
gap = Z-repmat(reference,1,N);

if strcmp(mode,'E')

    price = opti.parameter(2,N);
    S = opti.variable(2,N);

    opti.subject_to(S(:)>=0);

    relaxed = gap+S;
    opti.subject_to(relaxed(:)>=0);

    J = cfg.Ts/1000*(price(:)'*U(:))+penalty*sum(S(:));

    c.price = price;
    c.S = S;

else

    assert(strcmp(mode,'T'));

    J = 0.5*(100*(gap(:)'*gap(:)) ...
        + 0.01*((U(:)-300)'*(U(:)-300)) ...
        + moves(:)'*moves(:));
end

opti.minimize(J);

c.gradL = gradient(opti.f,opti.x) ...
    + jtimes(opti.g,opti.x,opti.lam_g,true);

opts = struct( ...
    'max_iter',250, ...
    'tol',1e-8, ...
    'acceptable_iter',0, ...
    'print_level',0, ...
    'sb','yes', ...
    'bound_relax_factor',0, ...
    'mu_strategy','adaptive');

opti.solver('ipopt',struct('print_time',false),opts);

c.opti=opti;
c.X=X;
c.U=U;
c.x0=x0;
c.inflow=inflow;
c.previous=previous;
c.reference=reference;
c.scale=scale;
c.F=F;
c.N=N;
c.maxFlow=pumpMax;
c.maxMove=moveMax;
c.mode=mode;
c.penalty=penalty;
c.rollout=F.mapaccum(N);
end


function [row,data]=p13ClosedLoop(root,job,steps)
% Only the current measurement reaches the filter.

ny=job.ny;
N=job.N;
cfg=p13Config(root,ny);

dt=cfg.dt;
ns=cfg.substeps;
r=cfg.zmin+job.delta;

nonlinear=ismember(job.method,["E","T"]);
useKF=job.method=="P5";

assert(~useKF || ny==4);

linear=p13BuildLinear(cfg,N);

if nonlinear
    controller=p13BuildNMPC(cfg.p,cfg,N,cfg.maxFlow, ...
        cfg.maxMove,job.method,job.rho,job.M);
end

draws=load(fullfile(root,'data','noise.mat'), ...
    sprintf('dw%d',job.seed),sprintf('v%d',job.seed));

dW=draws.(sprintf('dw%d',job.seed));
rawV=draws.(sprintf('v%d',job.seed));

v=chol(cfg.R,'lower')*rawV(1:ny,:);

if job.scene~="C"
    dW(:)=0;
    v(:)=0;
end

assert(size(dW,2)>=ns*steps && size(v,2)>=steps);

price=ones(2,steps+N);

if ismember(job.scene,["B","C"])

    phase=mod((0:steps+N-1)*cfg.Ts,400);

    price(:,phase>=80 & phase<200)=0.6;
    price(:,phase>=200 & phase<320)=1.8;
end

xa=[cfg.xs;cfg.Fbar];
x=xa;
P=cfg.P0;
uPrevious=cfg.us;

Uold=[];
Xold=[];
m=cfg.model;

trace=zeros(steps,23);
fine=zeros(ns*steps,4);
info=zeros(steps,6);

planSS=0;
planMax=0;
minNode=inf;
slackGap=0;
witness=0;
avoidable=0;

A=cfg.p(5:8);

for k=1:steps

    t=(k-1)*cfg.Ts;

    if job.scene=="D"
        xa(5:6)=cfg.Fbar-145*(t>=400 && t<640);
    end

    y=cfg.C*xa+v(:,k);

    if useKF

        x=x+m.K*(y-m.C*x);
        P=m.post;

    else

        [x,P]=p12EKF(y,uPrevious,x,P,cfg.p,0, ...
            cfg.sigmaD,cfg.Ts*(k>1),cfg);
    end

    assert(min(eig(P))>-1e-7 && all(isfinite(x)), ...
        'Invalid filter state.');

    prices=price(:,k:k+N-1);

    try

        if nonlinear

            [U,X,S,info(k,:)]=p13SolveNMPC(controller, ...
                x(1:4),x(5:6),uPrevious,r,prices,Uold,Xold,cfg);

            Uold=U;
            Xold=X;

            Z=X(1:2,2:end)./A(1:2);
            minNode=min(minNode,min(X./A,[],'all'));

            if job.method=="E"

                % Same inputs and posterior for both open-loop rollouts.
                dev=U-cfg.us;

                lin=cfg.hs(1:2)+reshape( ...
                    linear.Phi*(x-[cfg.xs;cfg.Fbar]) ...
                    +linear.G*dev(:),2,N);

                planSS=planSS+sum((lin-Z).^2,'all');
                planMax=max(planMax,max(abs(lin-Z),[],'all'));
                slackGap=max(slackGap,max(abs(S-max(0,r-Z)),[],'all'));

                if max(S(:))<=1e-5

                    witness=witness+1;

                else

                    % Explicit feasible no-slack alternative.
                    ramp=min(cfg.maxFlow,uPrevious+cfg.maxMove*(1:N));

                    Xr=full(controller.rollout( ...
                        x(1:4)./controller.scale, ...
                        ramp,repmat(x(5:6),1,N)));

                    if min(cfg.hs(1:2).*Xr(1:2,:)-r,[],'all')>=-1e-7 ...
                            && all(Xr.*controller.scale>=1,'all')

                        witness=witness+1;
                        avoidable=avoidable+1;
                    end
                end
            end

        else

            [U,Z,S,info(k,:)]=p13SolveLinear( ...
                linear,cfg,x,uPrevious,r,prices,job.rho);
        end

    catch err

        error('P13:Solve','%s at t=%.1f s, seed %d. %s', ...
            job.method,t,job.seed,err.message);
    end

    u=U(:,1);

    trace(k,:)=[t; ...
        xa(1:4)./A; ...
        x(1:4)./A; ...
        xa(5:6); ...
        x(5:6); ...
        u; ...
        prices(1,1); ...
        S(:,1); ...
        max(S(:)); ...
        Z(:,1); ...
        sqrt(diag(P(1:2,1:2)))./A(1:2)]';

    if useKF

        x=[cfg.xs;cfg.Fbar] ...
            +m.A*(x-[cfg.xs;cfg.Fbar]) ...
            +m.B*(u-cfg.us);
    end

    sub=(k-1)*ns+(1:ns);

    means=repmat(cfg.Fbar,1,ns);

    if job.scene=="D"
        means=repmat(xa(5:6),1,ns);
    end

    [xa,path]=p13PlantStep(xa,u,means,dW(:,sub),cfg);

    fine(sub,:)=(path(1:4,:)./A)';

    uPrevious=u;
end

data=struct('trace',trace,'fine',fine(:,1:2), ...
    'log',info,'terminal',xa);

row=job;

F=trace(:,14:15);
total=sum(F,2);
tariff=trace(:,16);

moves=abs(diff([cfg.us';F],1,1));

reserve=fine(:,1:2)-cfg.zmin';
deficit=max(0,-reserve);

row.cost=(cfg.Ts/1000)*(tariff'*total);
row.litres=cfg.Ts/1000*sum(total);

row.peakDef=max(deficit(:));
row.fail=double(row.peakDef>1e-6);

row.seconds=dt*sum(max(deficit,[],2)>1e-6);
row.defArea=dt*sum(deficit(:));

row.minReserve=min(reserve(:));
row.stored=sum(xa(1:4)-cfg.xs)/1000;

row.TV=sum(moves(:));
row.cheap=0;
row.peak=0;

if any(tariff==.6)
    row.cheap=mean(total(tariff==.6));
    row.peak=mean(total(tariff==1.8));
end

row.maxSlack=max(trace(:,19));
row.firstSlack=max(trace(:,17:18),[],'all');

row.slackGap=slackGap;
row.witness=witness;
row.avoidable=avoidable;

rmsAll=@(v) sqrt(mean(v(:).^2));

row.hRMSE=rmsAll(trace(:,6:7)-trace(:,2:3));
row.upperRMSE=rmsAll(trace(:,8:9)-trace(:,4:5));

row.dRMSE=rmsAll(trace(:,12:13)-trace(:,10:11));
row.dNom=rmsAll(trace(:,10:11)-cfg.Fbar');

row.oneRMSE=rmsAll(trace(:,20:21)-fine(ns:ns:end,1:2));

row.minH=min(fine(:));
row.minNode=minNode;

if ~nonlinear
    row.minNode=0;
end

row.planRMS=sqrt(planSS/(2*N*steps));
row.planMax=planMax;

row.primal=max(info(:,1));
row.dual=max(info(:,2));
row.comp=max(info(:,3));

row.objerr=max(info(:,4));
row.meanTime=mean(info(:,5));
row.maxTime=max(info(:,5));

row.maxIter=max(info(:,6));
row.maxMove=max(moves(:));
row.minPump=min(F(:));
row.maxPump=max(F(:));

assert(row.maxMove<=cfg.maxMove+1e-5 ...
    && row.minPump>=-1e-5 ...
    && row.maxPump<=cfg.maxFlow+1e-5);
end


function cfg=p13Config(root,ny)
% Values shared by Problem 12 and the linear P13 study.

a=1.2272*ones(4,1);
At=380.1327*ones(4,1);

cfg.p=[a;At;0.6;0.7;981;1];

cfg.us=[300;300];
cfg.Fbar=[175;175];

cfg.xs=p12SteadyMass(cfg.p,cfg.us,cfg.Fbar);
cfg.hs=FourTankHeights(cfg.xs,cfg.p);

cfg.Ts=4;
cfg.dt=0.1;
cfg.substeps=round(cfg.Ts/cfg.dt);

cfg.stdF=17.5;
cfg.aF=1/40;
cfg.sigmaOU=cfg.stdF*sqrt(2*cfg.aF);

cfg.sigmaD=2;

cfg.P0=diag([5*At;cfg.stdF;cfg.stdF].^2);

assert(ismember(ny,[2 4]));

cfg.C=[diag(1./At) zeros(4,2)];
cfg.C=cfg.C(1:ny,:);

cfg.R=eye(ny);

if ny==2
    cfg.R=3*cfg.R;
end

cfg.maxFlow=400;
cfg.maxMove=10;
cfg.zmin=[65;84];

tmp=load(fullfile(root,'data','model_prob5_discrete.mat'), ...
    'physical','Ts_disc');

assert(tmp.Ts_disc==cfg.Ts);

m=tmp.physical;

% P5 comparison uses the four-sensor KF.
P=zeros(6);

for j=1:5000

    K=P*m.C'/(m.C*P*m.C'+eye(4));
    L=eye(6)-K*m.C;

    next=m.A*(L*P*L'+K*K')*m.A'+m.Q;

    if norm(next-P,'fro')<1e-12*max(1,norm(P,'fro'))
        break;
    end

    P=(next+next')/2;
end

assert(j<5000 && max(abs(eig(m.A*L)))<1, ...
    'P5 covariance did not converge.');

m.K=K;
m.post=L*P*L'+K*K';

cfg.model=m;
end


function p13Figures(src,dest)
% Generate the figures used in the report.

e=load(fullfile(src,'E_4_2_10_C_50_10_1.mat'));
l=load(fullfile(src,'L_4_2_10_C_50_10_1.mat'));
t=load(fullfile(src,'T_4_2_10_C_50_10_1.mat'));

palette=[0.02 .4 .4;.78 .36 .12;.25 .32 .49];

fig=figure('Color','w','Position',[100 100 680 650]);

tiledlayout(4,1,'Padding','compact','TileSpacing','compact');

for p=1:4

    nexttile;
    hold on;
    grid on;

    for k=1:3

        a={e,l,t};
        b=a{k};
        ts=b.trace(:,1);

        if p==1

            if k==1
                stairs([ts;1200], ...
                    [b.trace(:,16);b.trace(end,16)],'k');
                ylabel('CU/L');
            end

        elseif p<=3

            mins=[65 84];
            y=b.fine(:,p-1)-mins(p-1);

            plot((1:numel(y))*.1,y, ...
                'LineWidth',1.3,'Color',palette(k,:));

            ylabel(sprintf('h_%d reserve (cm)',p-1));

        else

            y=sum(b.trace(:,14:15),2);

            stairs([ts;1200],[y;y(end)], ...
                'LineWidth',1.3,'Color',palette(k,:));

            ylabel('Total flow (cm^3/s)');
            xlabel('Time (s)');
        end
    end

    if p==2
        legend('Economic NMPC','Linear + EKF', ...
            'Tracking NMPC','Location','best');
    end

    if p==2 || p==3
        yline(0,'k:');
    end

    xlim([0 1200]);
end

exportgraphics(fig,fullfile(dest,'P13_dispatch.pdf'), ...
    'ContentType','vector');

a=load(fullfile(src,'E_2_2_10_C_50_10_5.mat'));
b=load(fullfile(src,'E_4_2_10_C_50_10_5.mat'));

fig=figure('Color','w','Position',[100 100 640 590]);

tiledlayout(3,1,'Padding','compact','TileSpacing','compact');

for p=1:3

    nexttile;
    hold on;
    grid on;

    for k=1:2

        items={a,b};
        z=items{k};
        tt=z.trace(:,1);

        if p==1

            plot((1:size(z.fine,1))*.1,z.fine(:,2)-84, ...
                'Color',palette(k,:),'LineWidth',1.5);

            ylabel('h_2 reserve (cm)');

        elseif p==2

            stairs(tt,z.trace(:,15), ...
                'Color',palette(k,:),'LineWidth',1.5);

            ylabel('F_2 (cm^3/s)');

        else

            plot(tt,z.trace(:,13), ...
                'Color',palette(k,:),'LineWidth',1.5);

            ylabel('F_4 (cm^3/s)');
            xlabel('Time (s)');
        end
    end

    if p==1

        yline(0,'k:');

        legend('Two sensors','Four sensors','Location','best');
    end

    if p==3

        plot(tt,z.trace(:,11),'k--');

        legend('Two sensors','Four sensors', ...
            'True inflow','Location','best');
    end

    xlim([200 400]);
end

exportgraphics(fig,fullfile(dest,'P13_event.pdf'), ...
    'ContentType','vector');
end


function [xa,path]=p13PlantStep(xa,u,means,dW,cfg)
% Retain all integration steps for constraint evaluation.

path=zeros(6,cfg.substeps);

for j=1:cfg.substeps

    [f,G]=FourTankSDE(0,xa,u,means(:,j), ...
        cfg.aF,cfg.sigmaOU,cfg.p,'ou');

    xa=xa+cfg.dt*f+G*dW(:,j);

    path(:,j)=xa;
end

assert(isreal(path) && all(isfinite(path(:))) ...
    && all(path(1:4,:)>0,'all'), ...
    'The stochastic plant reached an invalid state.');
end


function p13SelfTest(root,cases)
% Regression checks of the physical model and controllers.

cfg=p13Config(root,2);

assert(norm(FourTankSystem(0,cfg.xs,cfg.us, ...
    cfg.Fbar,cfg.p),inf)<1e-8);

c=p13BuildNMPC(cfg.p,cfg,30,400,50,"T",10,10);

[u,~,~,~]=p13SolveNMPC(c,cfg.xs,cfg.Fbar,cfg.us, ...
    cfg.hs(1:2)+[10;-8],[],[],[],cfg);

assert(norm(u(:,1)-[350;250],inf)<1e-3, ...
    'P12 first move mismatch.');

% Compare the numerical transition against adaptive integration.
x=cfg.xs.*[.9;1.1;.8;1.15];

f=[375;250];
d=[140;190];

[~,traj]=ode45(@(t,v) FourTankSystem(t,v,f,d,cfg.p), ...
    [0 4],x,odeset('RelTol',1e-11,'AbsTol',1e-10));

predicted=c.scale.*full(c.F(x./c.scale,f,d));

assert(max(abs(predicted-traj(end,:)')./cfg.p(5:8))<1e-7);

% Check sensor configurations and controller/estimator pairs.
for i=1:7

    j=cases(i,:);

    [row,run]=p13ClosedLoop(root,j,5);

    assert(row.maxMove<=10+1e-5 && row.minH>0);
end

fprintf('MATLAB regression checks passed.\n');
end


function [U,Z,S,info]=p13SolveLinear(c,cfg,x,uPrevious,r,price,penalty)

N=c.N;
n=2*N;

free=c.Phi*(x-[cfg.xs;cfg.Fbar]) ...
    +repmat(cfg.hs(1:2),N,1);

offset=[uPrevious-cfg.us;zeros(n-2,1)];

b=[cfg.maxMove+offset; ...
    cfg.maxMove-offset; ...
    free-repmat(r,N,1)];

g=[cfg.Ts/1000*price(:);penalty*ones(n,1)];

timerStart=tic;

[v,f,flag,~,L]=linprog(g,c.H,b,[],[],c.lb,c.ub,c.lp);

elapsed=toc(timerStart);

assert(flag==1,'Economic LP failed.');

U=reshape(v(1:n),2,N)+cfg.us;
Z=reshape(free+c.G*v(1:n),2,N);
S=reshape(v(n+1:end),2,N);

p12CheckPumps(U,uPrevious,cfg.maxFlow,cfg.maxMove);

res=c.H*v-b;
iu=isfinite(c.ub);

primal=max([0;res;c.lb-v;v-c.ub]);

dual=max([0;-L.ineqlin;-L.lower;-L.upper; ...
    abs(L.upper(~iu)); ...
    abs(g+c.H'*L.ineqlin-L.lower+L.upper)]);

comp=norm([L.ineqlin.*res; ...
    L.lower.*(v-c.lb); ...
    L.upper(iu).*(c.ub(iu)-v(iu))],inf);

J=cfg.Ts/1000*sum(price.*U,'all')+penalty*sum(S(:));

info=[primal dual comp ...
    abs(f+cfg.Ts/1000*price(:)'*repmat(cfg.us,N,1)-J) ...
    elapsed 0];

assert(all(isfinite(info)) && primal<1e-5 ...
    && max(info(2:4))<2e-4,'LP residual check failed.');
end


function [U,X,S,info] = p13SolveNMPC(c,x,d,uPrevious,r,prices,Uold,Xold,cfg)
% Shift the previous primal solution.

o=c.opti;

o.set_value(c.x0,x./c.scale);
o.set_value(c.inflow,d);
o.set_value(c.previous,uPrevious);
o.set_value(c.reference,r);

if isempty(Uold)

    guessU=repmat(uPrevious,1,c.N);

    guessX=[x./c.scale ...
        full(c.rollout(x./c.scale,guessU,repmat(d,1,c.N)))];

else

    guessU=[Uold(:,2:end) Uold(:,end)];

    guessX=[Xold(:,2:end) Xold(:,end)]./c.scale;

    guessX(:,1)=x./c.scale;
end

o.set_initial(c.X,guessX);
o.set_initial(c.U,guessU);

if strcmp(c.mode,'E')

    o.set_value(c.price,prices);

    o.set_initial(c.S,max(0,r-cfg.hs(1:2).*guessX(1:2,2:end)));
end

timerStart=tic;

solution=o.solve();

solveTime=toc(timerStart);

stats=solution.stats();

assert(stats.success,'IPOPT failed.');

U=full(solution.value(c.U));
X=full(solution.value(c.X)).*c.scale;

assert(all(isfinite(X(:))) && min(X(:))>=1-1e-3);

p12CheckPumps(U,uPrevious,c.maxFlow,c.maxMove);

Z=cfg.C(1:2,1:4)*X(:,2:end);

if strcmp(c.mode,'E')

    S=full(solution.value(c.S));

    assert(min(S(:))>=-1e-6 ...
        && min(Z+S-r,[],'all')>=-1e-6);

    J=cfg.Ts/1000*sum(prices.*U,'all') ...
        +c.penalty*sum(S(:));

else

    S=zeros(2,c.N);

    moves=diff([uPrevious U],1,2);

    J=0.5*(100*sum((Z-r).^2,'all') ...
        +0.01*sum((U-cfg.us).^2,'all') ...
        +sum(moves(:).^2));
end

% Signed CasADi multipliers are positive at upper bounds.
g=full(solution.value(o.g));
l=full(solution.value(o.lbg));
h=full(solution.value(o.ubg));

lam=full(solution.value(o.lam_g));

primal=max([0;g-h;l-g]);

dual=max([0; ...
    abs(full(solution.value(c.gradL))); ...
    lam(~isfinite(h)); ...
    -lam(~isfinite(l))]);

hi=(l~=h & lam>0 & isfinite(h));
lo=(l~=h & lam<0 & isfinite(l));

comp=max([0; ...
    abs(lam(hi).*(h(hi)-g(hi))); ...
    abs(lam(lo).*(l(lo)-g(lo)))]);

info=[primal dual comp ...
    abs(J-full(solution.value(o.f))) ...
    solveTime stats.iter_count];

assert(all(isfinite(info)) && max(info(1:4))<2e-5, ...
    'NLP residual check failed.');
end


function wdot = predictionODE(t,w,u,p,Fbar,aF,sigmaOU)

xhat = w(1:6);
P = reshape(w(7:end),6,6);

[f,G] = FourTankSDE(t,xhat,u,Fbar,aF,sigmaOU,p,'ou');

% Problem 5 Jacobian at the current estimated heights.
h = FourTankHeights(xhat(1:4),p);

lambda = p(1:4)./p(5:8).*sqrt(p(11)./(2*h));

A4 = [
    -lambda(1), 0,          lambda(3),  0
     0,        -lambda(2),  0,          lambda(4)
     0,         0,         -lambda(3),  0
     0,         0,          0,         -lambda(4)
];

Bd = p(12)*[zeros(2,2);eye(2)];

A = [A4,Bd;zeros(2,4),-aF*eye(2)];

Pdot = A*P + P*A' + G*G';

wdot = [f;Pdot(:)];
end


function diagnostics=p13Replay(source)
% Replay the fifth realization without re-optimization.

if nargin==0
    source='matlab_results';
end

root=fileparts(mfilename('fullpath'));

r=load(fullfile(root,source,'E_2_2_10_C_50_10_5.mat'));

draws=load(fullfile(root,'data','noise.mat'),'dw5');

cfg=p13Config(root,2);

tr=r.trace;
A=cfg.p(5:8);

observed=@(k) [A.*tr(k,2:5)';tr(k,10:11)'];
estimated=@(k) [A.*tr(k,6:9)';tr(k,12:13)'];

from=264/4+1;
last=328/4;

U=tr(from:last,14:15)';

controller=p13BuildNMPC(cfg.p,cfg,size(U,2),400,10,"E",10,10);

x=estimated(from);
truth=observed(from);

states=[x [truth(1:4);x(5:6)] truth];

diagnostics.endPoints=zeros(3,2);

for j=1:3

    x=states(:,j);

    X=full(controller.rollout( ...
        x(1:4)./cfg.xs,U,repmat(x(5:6),1,size(U,2))));

    dev=x-[cfg.xs;cfg.Fbar];

    for k=1:size(U,2)

        dev=cfg.model.A*dev ...
            +cfg.model.B*(U(:,k)-cfg.us);
    end

    diagnostics.endPoints(j,:)=[ ...
        cfg.hs(2)*X(2,end), ...
        cfg.hs(2)+dev(2)/A(2)];
end

means=repmat(cfg.Fbar,1,cfg.substeps);

increments=@(k) draws.dw5(:, ...
    (k-1)*cfg.substeps+(1:cfg.substeps));

x=truth;

for k=from:last

    x=p13PlantStep(x,tr(k,14:15)',means,increments(k),cfg);
end

diagnostics.trueHeight=x(2)/A(2);

assert(abs(diagnostics.trueHeight-tr(last+1,3))<1e-6);

diagnostics.switchTimes=(256:4:268)';
diagnostics.minimum=zeros(4,1);

for j=1:4

    first=diagnostics.switchTimes(j)/4+1;

    x=observed(first);
    u=tr(first-1,14:15)';

    hmin=inf;

    for k=first:100

        u=min(cfg.maxFlow,u+cfg.maxMove);

        [x,path]=p13PlantStep(x,u,means,increments(k),cfg);

        hmin=min(hmin,min(path(2,:))/A(2));
    end

    diagnostics.minimum(j)=hmin;
end

disp('Terminal h2 for held inflows, columns nonlinear and P5')
disp(diagnostics.endPoints)

disp('Starting time of maximum pumping ramp and minimum h2 through 400 s')
disp([diagnostics.switchTimes diagnostics.minimum])
end