%% Setup
clear; clc; close all;

root = fileparts(mfilename('fullpath'));

rng(2026,'twister');
nRuns = 128;

%% Models
e = load(fullfile(root,'Problem 6','sysd_stochastic.mat'));
f = load(fullfile(root,'Problem 6','model_prob5_discrete.mat'));

Ts = e.Ts_markov;
dt = 0.1;
T = 300;
N = 50;
ns = round(Ts/dt);
t = (0:T)*Ts;

us = [300;300];
ds = [175;175];

a = 1.2272;
At = 380.1327;
g = 981;

Bc = [.6 0;
      0 .7;
      0 .3;
      .4 0];

Ec = [zeros(2);eye(2)];

qs = Bc*us+Ec*ds;
qs(1:2) = qs(1:2)+qs(3:4);

hs = (qs/a).^2/(2*g);

p = struct('Ts',Ts,'dt',dt,'us',us,'ds',ds, ...
           'hs',hs,'a',a,'At',At,'g',g, ...
           'Bc',Bc,'Ec',Ec);

Ac = f.Ac_OU(1:4,1:4);

Z = expm(dt*[Ac Bc Ec;zeros(4,8)]);

p.Af = Z(1:4,1:4);
p.Bf = Z(1:4,5:6);
p.Ef = Z(1:4,7:8);

A0.A = e.Ad_stochastic;
A0.B = e.Bd_stochastic;
A0.C = e.Cd_stochastic(1:2,:);

B0.A = f.plant.A;
B0.B = f.plant.B;
B0.C = f.plant.C(1:2,:);

Qbias = e.empirical.Q(9:10,9:10);

A = bias_filter(A0,Qbias);
Bb = bias_filter(B0,Qbias);

B.A = f.physical.A;
B.B = f.physical.B;
B.C = f.physical.C(1:2,:);
B.K = kalman_gain(B.A,B.C,f.physical.Q);

%% SVD
G4 = A0.C*((eye(size(A0.A))-A0.A)\A0.B);
G5 = B0.C*((eye(size(B0.A))-B0.A)\B0.B);

[U,S,V] = svd(G5);

for i = 1:2
    if U(1,i)<0
        U(:,i) = -U(:,i);
        V(:,i) = -V(:,i);
    end
end

r = [25*U(:,1),[20;-15]];

M = [.6 .3;
     .4 .7];

F = us+M\(a*sqrt(2*g*(hs(1:2)+r))-qs(1:2));

fprintf('\nSVD\n');

disp('G4:')
disp(G4)

disp('G5:')
disp(G5)

disp('U:')
disp(U)

disp('V:')
disp(V)

disp('Singular values:')
disp(diag(S))

disp('Projected G4:')
disp(U'*G4*V)

disp('References (cm):')
disp(r)

disp('Steady flows (cm^3/s):')
disp(F)

fprintf('Condition number: %.3f\n',cond(G5));
fprintf('Weak angle: %.3f deg\n', ...
    acosd(abs(U(:,2)'*r(:,2))/norm(r(:,2))));

fprintf('Input norm ratio: %.3f\n', ...
    norm(F(:,2)-us)/norm(F(:,1)-us));

%% Identification
Direction = ["Strong";"Weak"];

DC = zeros(2,1);
Shape = zeros(2,1);
EqualInputL = zeros(2,1);
EqualInputNL = zeros(2,1);
TargetL = zeros(2,1);
TargetNL = zeros(2,1);

figure('Color','w');

for i = 1:2

    DC(i) = 100*norm((G4-G5)*V(:,i))/S(i,i);

    % Equal inputs
    input = repmat(50*V(:,i),1,T);

    [za,zl,zn] = replay(A0,p,input);

    pa = U'*za;
    pl = U'*zl;

    sa = pa(i,:)/(50*U(:,i)'*G4*V(:,i));
    sl = pl(i,:)/(50*S(i,i));

    idx = 2:(1+N);

    Shape(i) = 100*rmse2(sa(idx)-sl(idx));

    EqualInputL(i) = rmse2(za(:,2:end)-zl(:,2:end));
    EqualInputNL(i) = rmse2(za(:,2:end)-zn(:,2:end));

    subplot(2,2,i)

    plot(t,sl,'LineWidth',1.4);
    hold on;
    plot(t,sa,'--','LineWidth',1.4);
    xline(200,':','HandleVisibility','off');

    grid on;
    title(Direction(i));
    ylabel('Normalized response');
    legend('Physical','Identified','Location','best');

    subplot(2,2,i+2)

    plot(t,pl(3-i,:),'LineWidth',1.4);
    hold on;
    plot(t,pa(3-i,:),'--','LineWidth',1.4);
    xline(200,':');

    grid on;
    ylabel('Orthogonal response (cm)');
    xlabel('Time (s)');

    % Equal outputs
    input = zeros(2,T);
    prev = zeros(2,1);
    goal = F(:,i)-us;

    for k = 1:T
        prev = prev+max(-40,min(40,goal-prev));
        input(:,k) = prev;
    end

    [za,zl,zn] = replay(A0,p,input);

    TargetL(i) = rmse2(za(:,2:end)-zl(:,2:end));
    TargetNL(i) = rmse2(za(:,2:end)-zn(:,2:end));

end

fprintf('\nIdentification errors\n');

disp(table(Direction,DC,Shape,EqualInputL, ...
    EqualInputNL,TargetL,TargetNL, ...
    'VariableNames',{'Direction','DC_pct','Shape_pct', ...
    'EqualInputL_cm','EqualInputNL_cm', ...
    'TargetL_cm','TargetNL_cm'}));

drawnow;

%% MPC setup
models = {A,B,Bb};
plants = {'linear','nonlinear'};

% Free, rate, flow, both, soft
designs = cell(3,5);

for j = 1:3
    for mode = 1:5

        if j==3 && mode~=4
            continue
        end

        designs{j,mode} = design_mpc(models{j},p,N,mode);

    end
end

R = nan(nRuns,2,3,2,5);
Effort = R;
Bound = R;

%% Simulations
for run = 1:nRuns

    flow = zeros(2,T*ns);
    w = randn(2,T*ns-1);
    noise = randn(2,T);

    % OU noise
    for k = 1:size(w,2)

        flow(:,k+1) = (1-dt/40)*flow(:,k) ...
            +17.5*sqrt(2*dt/40)*w(:,k);

    end

    for ip = 1:2
        for j = 1:3
            for mode = 1:5

                if isempty(designs{j,mode})
                    continue
                end

                for i = 1:2

                    [z,Fsim] = closed_loop( ...
                        models{j},p,designs{j,mode}, ...
                        plants{ip},flow,noise,r(:,i));

                    R(run,ip,j,i,mode) = ...
                        rmse2(z(:,2:end)-r(:,i));

                    Effort(run,ip,j,i,mode) = ...
                        sqrt(mean(sum((Fsim-us).^2,1)));

                    Bound(run,ip,j,i,mode) = ...
                        Ts*sum(any(abs(Fsim)<1e-5 | ...
                        abs(Fsim-500)<1e-5,1));

                end
            end
        end
    end

    if mod(run,16)==0
        fprintf('Runs: %d/%d\n',run,nRuns);
    end

end

%% Tracking
Plant = strings(4,1);
Model = strings(4,1);

Strong = zeros(4,1);
Weak = Strong;
Gap = Strong;
EffortStrong = Strong;
EffortWeak = Strong;
BoundStrong = Strong;
BoundWeak = Strong;

gaps = zeros(4,5);

row = 0;

for ip = 1:2
    for j = 1:2

        row = row+1;

        Plant(row) = plants{ip};
        Model(row) = sprintf('P%d',j+3);

        Strong(row) = mean(R(:,ip,j,1,4));
        Weak(row) = mean(R(:,ip,j,2,4));
        Gap(row) = Weak(row)-Strong(row);

        EffortStrong(row) = mean(Effort(:,ip,j,1,4));
        EffortWeak(row) = mean(Effort(:,ip,j,2,4));

        BoundStrong(row) = mean(Bound(:,ip,j,1,4));
        BoundWeak(row) = mean(Bound(:,ip,j,2,4));

        gaps(row,:) = reshape( ...
            mean(R(:,ip,j,2,:)-R(:,ip,j,1,:),1),1,5);

    end
end

fprintf('\nP9 tracking\n');

disp(table(Plant,Model,Strong,Weak,Gap, ...
    EffortStrong,EffortWeak,BoundStrong,BoundWeak));

%% Constraints
fprintf('\nWeak minus strong RMSE (cm)\n');

disp([table(Plant,Model), ...
    array2table(gaps,'VariableNames', ...
    {'Free','RateOnly','FlowOnly','Both','Soft'})]);

%% Directional penalty
for ip = 1:2

    contrast = R(:,ip,1,2,4)-R(:,ip,3,2,4) ...
             - R(:,ip,1,1,4)+R(:,ip,3,1,4);

    if nRuns>1

        b = betaincinv(.05,(nRuns-1)/2,.5);

        half = sqrt((nRuns-1)*(1/b-1)) ...
            *std(contrast)/sqrt(nRuns);

    else
        half = NaN;
    end

    fprintf('\n%s plant\n',plants{ip});
    fprintf('Directional penalty: %.6f cm\n',mean(contrast));

    fprintf('95%% CI: [%.6f, %.6f] cm\n', ...
        mean(contrast)-half,mean(contrast)+half);

end

%% Functions

function m = bias_filter(s,Qbias)
% Bias estimator

m.A = blkdiag(s.A,eye(2));
m.B = [s.B;zeros(2)];
m.C = [s.C eye(2)];

Q = blkdiag(25^2*(s.B*s.B'),Qbias);

m.K = kalman_gain(m.A,m.C,Q);

end


function K = kalman_gain(A,C,Q)
% Stationary Kalman gain

P = zeros(size(A));

for k = 1:10000

    K = P*C'/(C*P*C'+eye(2));

    Pn = A*(P-K*C*P)*A'+Q;
    Pn = (Pn+Pn')/2;

    if norm(Pn-P,'fro')<1e-12*max(1,norm(P,'fro'))

        K = Pn*C'/(C*Pn*C'+eye(2));
        return

    end

    P = Pn;

end

error('Kalman filter did not converge.');

end


function d = design_mpc(m,p,N,mode)
% MPC matrices

n = 2*N;

Phi = zeros(n,size(m.A,1));
Gamma = zeros(n);

C = m.C;

for i = 1:N

    rows = 2*i-1:2*i;

    Gamma(rows,1:2) = C*m.B;

    if i>1
        Gamma(rows,3:2*i) = ...
            Gamma(rows-2,1:2*i-2);
    end

    C = C*m.A;
    Phi(rows,:) = C;

end

L = kron(eye(N)-diag(ones(N-1,1),-1),eye(2));
E = eye(n,2);

H = 100*(Gamma'*Gamma)+0.01*eye(n)+L'*L;
H = (H+H')/2;

d.Phi = Phi;
d.Gamma = Gamma;

d.GQ = 100*Gamma';
d.H = H;
d.R = chol(H);

d.L = L;
d.E = E;
d.N = N;
d.mode = mode;

d.lb = -inf(n,1);
d.ub = inf(n,1);
d.rate = inf;

if ismember(mode,[3 4 5])
    d.lb = repmat(-p.us,N,1);
    d.ub = repmat(500-p.us,N,1);
end

if ismember(mode,[2 4 5])
    d.rate = 40;
end

d.zmin = repmat(-p.hs(1:2),N,1);
d.zmax = 21*ones(n,1);

d.options = optimoptions('quadprog', ...
    'Display','off', ...
    'MaxIterations',500);

end


function u = compute_mpc(d,x,previous,r)
% First control move

n = 2*d.N;

b = d.Phi*x;
offset = d.E*previous;

g = d.GQ*(b-repmat(r,d.N,1))-d.L'*offset;

U = -(d.R\(d.R'\g));

if d.mode==1
    u = U(1:2);
    return
end

Aineq = [d.L;-d.L];
bineq = [offset+d.rate;-offset+d.rate];

keep = isfinite(bineq);

Aineq = Aineq(keep,:);
bineq = bineq(keep);

tol = 1e-7;

feasible = all(U>=d.lb-tol) && ...
           all(U<=d.ub+tol) && ...
           all(Aineq*U<=bineq+tol);

if ~feasible

    [U,~,flag] = quadprog( ...
        d.H,g,Aineq,bineq,[],[], ...
        d.lb,d.ub,[],d.options);

    if flag<=0 || isempty(U)
        error('Input QP failed.');
    end

end

if d.mode==5

    Z = b+d.Gamma*U;

    if any(Z<d.zmin-tol) || any(Z>d.zmax+tol)

        scale = sqrt(1e5);

        I = speye(n);
        O = sparse(n,n);

        Hs = blkdiag(sparse(d.H),I,I);
        gs = [g;zeros(2*n,1)];

        As = [sparse(Aineq), ...
              sparse(size(Aineq,1),2*n);

              -sparse(d.Gamma),-I/scale,O;

               sparse(d.Gamma),O,-I/scale];

        bs = [bineq;
              b-d.zmin;
              d.zmax-b];

        lbs = [d.lb;zeros(2*n,1)];
        ubs = [d.ub;inf(2*n,1)];

        [v,~,flag] = quadprog( ...
            Hs,gs,As,bs,[],[],lbs,ubs,[],d.options);

        if flag<=0 || isempty(v)
            error('Soft QP failed.');
        end

        U = v(1:n);

    end
end

u = U(1:2);

end


function [z,F] = closed_loop(m,p,d,plant,flow,noise,r)
% Closed-loop simulation

T = size(noise,2);
ns = round(p.Ts/p.dt);

z = zeros(2,T+1);
F = zeros(2,T);

mass = zeros(4,1);
prior = zeros(size(m.A,1),1);
previous = zeros(2,1);

for k = 1:T

    y = mass(1:2)/p.At+noise(:,k);

    post = prior+m.K*(y-m.C*prior);

    u = compute_mpc(d,post,previous,r);

    F(:,k) = p.us+u;

    for j = (k-1)*ns+(1:ns)

        if strcmp(plant,'linear')

            mass = p.Af*mass+p.Bf*u+p.Ef*flow(:,j);

        else

            mass = nonlinear_step(mass,u,flow(:,j),p);

        end

    end

    z(:,k+1) = mass(1:2)/p.At;

    prior = m.A*post+m.B*u;
    previous = u;

end

end


function [za,zl,zn] = replay(s,p,input)
% Open-loop responses

T = size(input,2);

za = zeros(2,T+1);
zl = za;
zn = za;

x = zeros(size(s.A,1),1);
xl = zeros(4,1);
xn = zeros(4,1);

for k = 1:T

    u = input(:,k);

    x = s.A*x+s.B*u;

    for j = 1:round(p.Ts/p.dt)

        xl = p.Af*xl+p.Bf*u;

        xn = nonlinear_step(xn,u,zeros(2,1),p);

    end

    za(:,k+1) = s.C*x;
    zl(:,k+1) = xl(1:2)/p.At;
    zn(:,k+1) = xn(1:2)/p.At;

end

end


function mass = nonlinear_step(mass,u,flow,p)
% Tank dynamics

h = p.hs+mass/p.At;

assert(all(h>=0),'Negative tank height.');

q = p.a*sqrt(2*p.g*h);

dm = p.Bc*(p.us+u)+p.Ec*(p.ds+flow)-q;

dm(1:2) = dm(1:2)+q(3:4);

mass = mass+p.dt*dm;

assert(all(p.hs+mass/p.At>=0),'Negative tank height.');

end


function v = rmse2(e)
% RMSE

v = sqrt(mean(e(:).^2));

end