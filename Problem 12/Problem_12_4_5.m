% Problem 12.4-12.5 - Multiple-shooting NMPC
clear
close all
clc

% 0: Open-loop OCP, 1: Small steps, 2: Large steps, 3: Disturbance rejection
testCase = 3;
usePEM = false;    % true: use the Problem 12.3 outlet-area estimates

% CasADi must be added to the MATLAB path.
import casadi.*

a = 1.2272*ones(4,1);
A_tank = 380.1327*ones(4,1);
gamma = [0.6;0.7];
g = 981;
rho = 1;
pPlant = [a;A_tank;gamma;g;rho];
pCtrl = pPlant;

if usePEM
    % Seed-5 PEM estimates of a1..a4 (Problem 12.3).
    % Only the NMPC prediction model and its EKF use these values.
    pCtrl(1:4) = [1.2112;1.2230;1.0722;1.3398];
end

us = [300;300];
Fbar = [175;175];
Ts = 4;
dt = 0.1;
tf = 1500;
N = 30;                 % Nx4 s prediction horizon
M = 10;                 % RK4 substeps per interval
pumpMax = 500;
moveMax = 40;
R = 3*eye(2);
aF = 1/40;
stdF = 17.5;
sigmaOU = stdF*sqrt(2*aF);
sigmaD = 2;            % Integrating EKF disturbance diffusion

opts = optimoptions('fsolve','Display','off');
xs = fsolve(@(x) FourTankSystem(0,x,us,Fbar,pPlant), ...
    10000*ones(4,1),opts);
xsCtrl = fsolve(@(x) FourTankSystem(0,x,us,Fbar,pCtrl),xs,opts);
hs = FourTankOutputs(xs,pPlant);

fprintf('Building NMPC with CasADi multiple shooting ...\n')
dNMPC = nmpc_design(pCtrl,xsCtrl,Fbar,Ts,N,M,pumpMax,moveMax);

if testCase == 0
    r = hs+[10;-8];
    [u,dNMPC,plan,solveTime] = nmpc_compute( ...
        dNMPC,[xsCtrl;Fbar],us,r);
    fprintf('First optimal pump flows: [%.2f %.2f] cm^3/s\n',u)
    fprintf('OCP solution time: %.3f s\n',solveTime)

    tPlan = (0:N)*Ts;
    figure('Name','Problem 12.4 - Open-loop prediction')
    for i = 1:2
        subplot(2,1,i); hold on; grid on
        plot(tPlan,plan.X(i,:)/(pCtrl(12)*pCtrl(4+i)),'b-')
        yline(r(i),'k--','Reference')
        ylabel(sprintf('h_%d [cm]',i))
    end
    xlabel('Prediction time [s]')
    return
end

Ns = round(tf/Ts);
T = (0:Ns)*Ts;
refDev = zeros(2,Ns+1);

switch testCase
    case 1
        refDev(:,T>=200) = repmat([5;-5],1,sum(T>=200));
        refDev(:,T>=800) = repmat([-5;5],1,sum(T>=800));
        refDev(:,T>=1200) = 0;
    case 2
        refDev(:,T>=200) = repmat([10;-8],1,sum(T>=200));
        refDev(:,T>=800) = repmat([-8;10],1,sum(T>=800));
        refDev(:,T>=1200) = 0;
    case 3
        refDev(:,:) = repmat([5;-5],1,Ns+1);
    otherwise
        error('testCase must be 0, 1, 2 or 3.')
end
refAbs = hs+refDev;

% Actual OU mean changes permanently after 650 s only in Test 3.
Fcenter = repmat(Fbar,1,Ns);
if testCase == 3
    Fcenter(:,T(1:Ns)>=650) = repmat( ...
        Fbar+[25;-20],1,sum(T(1:Ns)>=650));
end

rng(5,'twister')
ns = round(Ts/dt);
dW = sqrt(dt)*randn(2,ns*Ns);
v = chol(R,'lower')*randn(2,Ns+1);

% Actual stochastic plant (OU disturbances) and integrating EKF.
xa = [xs;Fbar];
xhat = [xsCtrl;Fbar];
P = diag([5*rho*A_tank;stdF*ones(2,1)].^2);
uPrev = us;

out.z = zeros(2,Ns+1);
out.u = zeros(2,Ns);
out.du = zeros(2,Ns);
out.fTrue = zeros(2,Ns+1);
out.fHat = zeros(2,Ns);
out.solveTime = nan(1,Ns);

for k = 1:Ns
    out.z(:,k) = FourTankOutputs(xa(1:4),pPlant);
    out.fTrue(:,k) = xa(5:6);
    y = out.z(:,k)+v(:,k);

    % From Problem 12.2: aF_EKF = 0 and sigmaD = 2.
    % At k=1, correct the initial prior without prediction.
    elapsed = Ts;
    if k == 1, elapsed = 0; end
    [xhat,P] = FourTankCDEKF( ...
        y,uPrev,xhat,P,pCtrl,Fbar,0,sigmaD,elapsed,R);
    out.fHat(:,k) = xhat(5:6);

    % The current F3,F4 estimates are constant over the NMPC horizon.
    [uk,dNMPC,~,out.solveTime(k)] = nmpc_compute( ...
        dNMPC,xhat,uPrev,refAbs(:,k));

    assert(all(uk>=-1e-4) && all(uk<=pumpMax+1e-4), ...
        'Pump flow constraint violated.')
    assert(all(abs(uk-uPrev)<=moveMax+1e-3), ...
        'Pump change constraint violated.')

    out.u(:,k) = uk;
    out.du(:,k) = uk-uPrev;

    % Euler-Maruyama plant simulation at dt=0.1 s.
    for j = 1:ns
        n = (k-1)*ns+j;
        [f,G] = FourTankSDE(0,xa,uk,Fcenter(:,k), ...
            aF,sigmaOU,pPlant,'ou');
        xa = xa+dt*f+G*dW(:,n);
    end
    assert(all(isfinite(xa)) && all(xa(1:4)>0), ...
        'Nonphysical plant state.')
    uPrev = uk;

    if mod(k,25)==0 || k==Ns
        fprintf('NMPC: sample %d / %d\n',k,Ns)
    end
end

out.z(:,Ns+1) = FourTankOutputs(xa(1:4),pPlant);
out.fTrue(:,Ns+1) = xa(5:6);

figure('Name','Problem 12.5 - Tank levels')
for i = 1:2
    subplot(2,1,i); hold on; grid on
    plot(T/60,refAbs(i,:),'k--','DisplayName','Reference')
    plot(T/60,out.z(i,:),'b-','DisplayName','NMPC')
    ylabel(sprintf('h_%d [cm]',i))
    if i == 1, legend('Location','best'); end
end
xlabel('Time [min]')

figure('Name','Problem 12.5 - Absolute pump flows')
for i = 1:2
    subplot(2,1,i); hold on; grid on
    stairs(T(1:Ns)/60,out.u(i,:),'b-')
    yline(pumpMax,'k:')
    ylabel(sprintf('F_%d [cm^3/s]',i))
end
xlabel('Time [min]')

figure('Name','Problem 12.5 - Input change per sample')
for i = 1:2
    subplot(2,1,i); hold on; grid on
    stairs(T(1:Ns)/60,out.du(i,:),'b-')
    yline(moveMax,'k:')
    yline(-moveMax,'k:')
    ylabel(sprintf('Delta F_%d [cm^3/s]',i))
end
xlabel('Time [min]')

figure('Name','Problem 12.5 - True and estimated disturbances')
for i = 1:2
    subplot(2,1,i); hold on; grid on
    plot(T/60,out.fTrue(i,:),'k-','DisplayName','True OU inflow')
    plot(T(1:Ns)/60,out.fHat(i,:),'b--','DisplayName','Integrating EKF')
    ylabel(sprintf('F_%d [cm^3/s]',i+2))
    if i == 1, legend('Location','best'); end
end
xlabel('Time [min]')
