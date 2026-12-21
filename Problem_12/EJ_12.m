clear
close all
clc

%% External model functions

% Reuse the shared MATLAB functions supplied with this folder.
projectFolder = fileparts(mfilename('fullpath'));
if ~isempty(projectFolder)
    addpath(projectFolder,'-begin');
end
requiredFiles = {'FourTankSystem','FourTankSDE','FourTankSensors', ...
    'FourTankOutputs','FourTankHeights','SimulateFourTankSDE','FourTankCDEKF', ...
    'casadiMultipleShooting','casadiCreateIntegrator'};
for fileIndex = 1:numel(requiredFiles)
    assert(isfile(fullfile(projectFolder,[requiredFiles{fileIndex} '.m'])), ...
        'Missing required .m file next to EJ_12.m: %s.m',requiredFiles{fileIndex});
end

%% Parameters and nominal operating point

a = 1.2272*ones(4,1);
A_tank = 380.1327*ones(4,1);
gamma = [0.6;0.7];
g = 981;
rho = 1;
p = [a;A_tank;gamma;g;rho];

% Set this to the CasADi installation folder if MATLAB cannot find it.
casadiDir = '';      % Optional MATLAB CasADi installation folder, if not already on path
saveFigures = false;   % Optional: save initial EKF plots
runPEM = true;         % Re-estimate outlet areas from five training datasets
runClosedLoop = true;  % Run the closed-loop NMPC tests after 12.4

us = [300;300];          % Nominal pump flows [cm^3/s]
Fbar = [175;175];        % Mean disturbance flows [cm^3/s]

xs = p12SteadyMass(p,us,Fbar);
hs = FourTankHeights(xs,p);

%% Problem 12.1 - Simulate the continuous-discrete plant

fprintf('12.1 | Simulating the stochastic four-tank plant...\n');
Ts = 4;                 % Sensor sampling period [s]
dt = 0.1;               % Euler-Maruyama integration step [s]
N = 300;
T = 0:Ts:N*Ts;

tauF = 40;
aF = 1/tauF;
stdF = 17.5;             % Stationary OU standard deviation [cm^3/s]
sigmaOU = stdF*sqrt(2*aF);
R = 3*eye(2);           % Measurement covariance for h1 and h2 [cm^2]

% Apply two separate 25% pump steps and return to the nominal flows.
U = repmat(us,1,N);
tInput = T(1:N);
U(1,tInput >= 160 & tInput < 520) = 1.25*us(1);
U(2,tInput >= 600 & tInput < 1000) = 1.25*us(2);

rng(1,'twister')
[~,XA,T,Y,Ztrue] = SimulateFourTankSDE(xs,U,Fbar,R,p,Ts,dt,'ou',aF,sigmaOU);

% Save the simulation truth at the sensor sampling instants.
Xtrue = XA(:,1:round(Ts/dt):end);
Htrue = [Ztrue; Xtrue(3:4,:)./(rho*A_tank(3:4))];
Ftrue = Xtrue(5:6,:);

%% Problem 12.2 - Continuous-discrete extended Kalman filter

fprintf('12.2 | Running the continuous-discrete EKF...\n');
% Perturb the initial estimate to show how the filter recovers.
xhat = [rho*A_tank.*(hs + [4;-4;3;-3]); Fbar + [10;-10]];
P = diag([5*rho*A_tank; stdF*ones(2,1)].^2);

Xhat = zeros(6,N+1);
nMeasurements = size(Y,1);
E = zeros(nMeasurements,N+1);
stdState = zeros(6,N+1);
stdInnovation = zeros(nMeasurements,N+1);

for k = 1:N+1
    if k == 1
        uPrevious = us;
        elapsedTime = 0;
    else
        uPrevious = U(:,k-1);
        elapsedTime = Ts;
    end

    [xhat,P,e,Re] = FourTankCDEKF(Y(:,k),uPrevious,xhat,P,p,Fbar,aF,sigmaOU,elapsedTime,R);

    Xhat(:,k) = xhat;
    E(:,k) = e;
    stdState(:,k) = sqrt(diag(P));
    stdInnovation(:,k) = sqrt(diag(Re));
end

Hhat = Xhat(1:4,:)./(rho*A_tank);
Fhat = Xhat(5:6,:);
errorState = [Hhat-Htrue; Fhat-Ftrue];
stdError = [stdState(1:4,:)./(rho*A_tank); stdState(5:6,:)];

%% Simulation results

rmseSensor = sqrt(mean((Y-Htrue(1:nMeasurements,:)).^2,2));
rmseEstimate = sqrt(mean(errorState.^2,2));
rmseNominal = sqrt(mean((Fbar-Ftrue).^2,2));
meanInnovation = mean(E,2);
insideInnovationBand = 100*mean(abs(E) <= 2*stdInnovation,2);

fprintf('OU diffusion coefficient [cm^3/s^(3/2)]: %.4f\n',sigmaOU)

Tank = (1:nMeasurements)';
p12ShowTable('12.2 - Measured tank estimation and innovations',table(Tank,rmseSensor,rmseEstimate(Tank),meanInnovation,insideInnovationBand,'VariableNames',{'Tank','SensorRMSE_cm','EstimateRMSE_cm','MeanInnovation_cm','WithinTwoSigma_pct'}));

UnmeasuredTank = (3:4)';
p12ShowTable('12.2 - Unmeasured tank estimation',table(UnmeasuredTank,rmseEstimate(UnmeasuredTank),'VariableNames',{'Tank','EstimateRMSE_cm'}));

Disturbance = (3:4)';
p12ShowTable('12.2 - Disturbance estimation',table(Disturbance,rmseNominal,rmseEstimate(5:6),'VariableNames',{'Flow','NominalRMSE_cm3_per_s','EstimateRMSE_cm3_per_s'}));

%% Figures

stateName = {'h_1','h_2','h_3','h_4','F_3','F_4'};
stateUnit = {'cm','cm','cm','cm','cm^3/s','cm^3/s'};
truth = [Htrue;Ftrue];
estimate = [Hhat;Fhat];
minutes = T/60;
estimateColor = [0.00 0.30 0.65];
bandColor = [0.63 0.27 0.00];

fig1 = figure('Color','w','Name','True and estimated states','Position',[80 80 1060 660]);
tiledlayout(3,2,'TileSpacing','compact','Padding','compact')
for i = 1:6
    nexttile
    set(gca,'Color','w','XColor','k','YColor','k','FontSize',12)
    hold on
    if i <= nMeasurements
        plot(minutes,Y(i,:),'.','Color',[0.72 0.72 0.72],'MarkerSize',5,'DisplayName','Measurement')
    end
    plot(minutes,truth(i,:),'k-','LineWidth',1.25,'DisplayName','True')
    plot(minutes,estimate(i,:),'--','Color',estimateColor,'LineWidth',1.4,'DisplayName','CD-EKF')
    ylabel(sprintf('%s [%s]',stateName{i},stateUnit{i}))
    grid on
    if i >= 5
        xlabel('Time [min]')
    end
    if i == 1
        legend('Location','best','Color','w','TextColor','k')
    end
end
p12ShowPlot(fig1);
drawnow

fig2 = figure('Color','w','Name','Estimation errors','Position',[80 80 1060 660]);
tiledlayout(3,2,'TileSpacing','compact','Padding','compact')
for i = 1:6
    nexttile
    set(gca,'Color','w','XColor','k','YColor','k','FontSize',12)
    hold on
    yline(0,':','Color',[0.35 0.35 0.35],'HandleVisibility','off')
    plot(minutes,errorState(i,:),'-','Color',estimateColor,'LineWidth',1.2,'DisplayName','Estimation error')
    plot(minutes,2*stdError(i,:),'--','Color',bandColor,'LineWidth',1.15,'DisplayName','Two standard deviations')
    plot(minutes,-2*stdError(i,:),'--','Color',bandColor,'LineWidth',1.15,'HandleVisibility','off')
    ylabel(sprintf('%s error [%s]',stateName{i},stateUnit{i}))
    grid on
    if i >= 5
        xlabel('Time [min]')
    end
    if i == 1
        legend('Location','best','Color','w','TextColor','k')
    end
end
p12ShowPlot(fig2);
drawnow

fig3 = figure('Color','w','Name','Measurement innovations','Position',[80 80 1060 400]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact')
for i = 1:nMeasurements
    nexttile
    set(gca,'Color','w','XColor','k','YColor','k','FontSize',12)
    hold on
    yline(0,':','Color',[0.35 0.35 0.35],'HandleVisibility','off')
    plot(minutes,E(i,:),'-','Color',estimateColor,'LineWidth',1.0,'DisplayName','Innovation')
    plot(minutes,2*stdInnovation(i,:),'--','Color',bandColor,'LineWidth',1.15,'DisplayName','Two standard deviations')
    plot(minutes,-2*stdInnovation(i,:),'--','Color',bandColor,'LineWidth',1.15,'HandleVisibility','off')
    ylabel(sprintf('e_%d [cm]',i))
    xlabel('Time [min]')
    grid on
    if i == 1
        legend('Location','best','Color','w','TextColor','k')
    end
end
p12ShowPlot(fig3);
drawnow

if saveFigures
    figureDir = fullfile(fileparts(mfilename('fullpath')),'figures');
    if ~isfolder(figureDir)
        mkdir(figureDir)
    end
    exportgraphics(fig1,fullfile(figureDir,'problem12_estimates.png'),'Resolution',180)
    exportgraphics(fig2,fullfile(figureDir,'problem12_errors.png'),'Resolution',180)
    exportgraphics(fig3,fullfile(figureDir,'problem12_innovations.png'),'Resolution',180)
end

%% Problem 12.3 - Maximum-likelihood prediction-error identification

p12 = struct;
p12.p = p;                      % True plant parameters from Problem 12.1
p12.us = us;
p12.Fbar = Fbar;
p12.Ts = Ts;
p12.dt = dt;
p12.aF = aF;
p12.sigmaOU = sigmaOU;
p12.sigmaD = 2;                 % Random-walk diffusion for the control EKF
p12.R = 3*eye(2);               % Measurement covariance for h1 and h2
p12.massToHeight = 1./(rho*A_tank);
p12.C = [diag(p12.massToHeight(1:2)), zeros(2,4)];
p12.P0 = diag([5*rho*A_tank; stdF*ones(2,1)].^2);
p12.xs = xs;
p12.hs = p12.C*[xs;Fbar];
p12.substeps = round(Ts/dt);
assert(abs(p12.substeps*dt-Ts) < 1e-10, 'Ts must be a multiple of dt.');

p12Seeds = 1:5;                 % The seed-5 fit is validated using separate seed-8 data
p12UseIdentifiedModel = false;  % Set true to use the seed-5 fit in the NMPC
p12Cases = [1 2 3];
p12Horizon = 30;
p12Duration = 1500;
p12MaxFlow = 400;               % Absolute pump limit [cm^3/s]
p12MaxMove = 10;                % Closed-loop slew limit [cm^3/s per sample]
p12Weights = [100 0.01 1];      % Tracking, pump deviation, pump movement
p12RK4Steps = 10;             % RK4 substeps (Professor's casadiCreateIntegrator)

p12ThetaHat = [1.2112;1.2230;1.0722;1.3398]; % Seed-5 PEM values from previous validated run
p12Identified = p;
p12Identified(1:4) = p12ThetaHat;
if runPEM
    p12FitTime = 0:Ts:1200;
    [p12Utrain,p12Uval] = p12IdentificationInputs(p12FitTime,us);
    p12Theta0 = [1;1.4;1;1.4];
    p12True = p(1:4);
    p12Fits = zeros(4,numel(p12Seeds));
    p12FitOptions = optimoptions('fmincon','Algorithm','sqp','Display','off','MaxIterations',70,'MaxFunctionEvaluations',500,'OptimalityTolerance',1e-4);
    for p12Index = 1:numel(p12Seeds)
        p12Seed = p12Seeds(p12Index);
        fprintf('12.3 | Fitting model %d/%d (training seed %d)...\n',p12Index,numel(p12Seeds),p12Seed);
        drawnow
        p12Train = p12OpenData(p12Utrain,p12Seed,p12);
        p12InitialCost = p12Likelihood(p12Theta0,p12Utrain,p12Train.y,p12);
        p12Objective = @(theta) p12ObjectiveValue(theta,p12Utrain,p12Train.y,p12);
        [p12Fits(:,p12Index),p12Cost,p12Exit] = fmincon(p12Objective,p12Theta0,[],[],[],[],0.8*ones(4,1),3*ones(4,1),[],p12FitOptions);
        fprintf('12.3 | Seed %d: J(initial)=%.3f, J(true)=%.3f, J(fit)=%.3f, exit=%d\n',p12Seed,p12InitialCost,p12Objective(p12True),p12Cost,p12Exit);
        assert(p12Exit>0,'PEM optimization failed for seed %d.',p12Seed);
    end
    p12ThetaHat = p12Fits(:,p12Seeds==5);
    assert(isequal(size(p12ThetaHat),[4 1]),'Include seed 5 once for validation.');
    p12Identified = p;
    p12Identified(1:4) = p12ThetaHat;

    p12ShowTable('12.3 - Identified outlet areas',table((1:4)',p12True,mean(p12Fits,2),std(p12Fits,0,2),100*mean(abs(p12Fits./p12True-1),2),p12ThetaHat,'VariableNames',{'Outlet','True_cm2','MeanFit_cm2','SD_cm2','MAPE_pct','Seed5Fit_cm2'}));

    p12Val = p12OpenData(p12Uval,8,p12);
    [p12JTrue,p12OneTrue,p12FilterTrue] = p12Likelihood(p12True,p12Uval,p12Val.y,p12);
    [p12JFit,p12OneFit,p12FilterFit] = p12Likelihood(p12ThetaHat,p12Uval,p12Val.y,p12);
    p12ValHorizon = 30;
    p12MultiTrue = p12Forecast(p12FilterTrue,p12Uval,p,p12ValHorizon,p12);
    p12MultiFit = p12Forecast(p12FilterFit,p12Uval,p12Identified,p12ValHorizon,p12);
    p12Targets = p12ValHorizon+1:numel(p12FitTime);
    assert(numel(p12Targets)>=2,'The validation produced insufficient forecasts.');
    % Score both horizons on the same target timestamps and the same noisy data.
    p12ValidationY = p12Val.y(:,p12Targets);
    p12RefRMSE = [
        sqrt(mean((p12OneTrue(:,p12Targets)-p12ValidationY).^2,2));
        sqrt(mean((p12MultiTrue-p12ValidationY).^2,2))
    ];
    p12FitRMSE = [
        sqrt(mean((p12OneFit(:,p12Targets)-p12ValidationY).^2,2));
        sqrt(mean((p12MultiFit-p12ValidationY).^2,2))
    ];
    assert(all(isfinite([p12RefRMSE;p12FitRMSE]),'all'),'The validation produced invalid forecasts.');
    fprintf('12.3 | Independent validation: J(true)=%.3f, J(fit)=%.3f\n',p12JTrue,p12JFit);
    p12ShowTable('12.3 - Validation RMSE',table(["h1, 4 s";"h2, 4 s";"h1, 120 s";"h2, 120 s"],p12RefRMSE,p12FitRMSE,100*(p12FitRMSE./p12RefRMSE-1),'VariableNames',{'Prediction','TrueModelRMSE_cm','FittedModelRMSE_cm','Increase_pct'}));
    figValidation = figure('Name','Problem 12.3 - 120 s validation forecasts','Color','w');
    tiledlayout(2,1);
    for p12Output = 1:2
        nexttile;
        plot(p12FitTime/60,p12Val.y(p12Output,:),'.','Color',[0.65 0.65 0.65],'DisplayName','Measurement');
        hold on;
        plot(p12FitTime(p12Targets)/60,p12MultiTrue(p12Output,:),'k-','DisplayName','True parameters');
        plot(p12FitTime(p12Targets)/60,p12MultiFit(p12Output,:),'b--','DisplayName','Identified parameters');
        ylabel(sprintf('h_{%d} [cm]',p12Output)); xlabel('Time [min]');
        grid on; legend('Location','best');
    end
    p12ShowPlot(figValidation);
    drawnow

end

%% Problem 12.4 - One open-loop bound-constrained NMPC solution

if isempty(which('casadiMEX'))
    if ~isempty(casadiDir)
        addpath(casadiDir);
    else
        roots = {fileparts(mfilename('fullpath')),pwd};
        for rootIndex = 1:numel(roots)
            folders = dir(fullfile(roots{rootIndex},'casadi-*'));
            for folderIndex = find([folders.isdir])
                candidate = fullfile(folders(folderIndex).folder,folders(folderIndex).name);
                if isfile(fullfile(candidate,['casadiMEX.' mexext]))
                    addpath(candidate);
                    break
                end
            end
            if ~isempty(which('casadiMEX'))
                break
            end
        end
    end
end

assert(~isempty(which('casadiMEX')),'Set casadiDir at the top of the script to the CasADi installation folder.');
fprintf('12.4 | Solving the open-loop NMPC problem...\n');
drawnow
p12Nominal = p12BuildNMPC(p,p12,p12Horizon,p12Weights,p12MaxFlow,50,p12RK4Steps);
p12OpenRef = p12.hs+[10;-8];
[p12OpenU,p12OpenX,p12OpenTime] = p12SolveNMPC(p12Nominal,xs,Fbar,us,p12OpenRef,[],[]);
fprintf('12.4 | First optimal pump flows: %.2f and %.2f cm^3/s. Solve: %.3f s.\n',p12OpenU(1,1),p12OpenU(2,1),p12OpenTime);
p12OpenZ = p12.C(:,1:4)*p12OpenX;
p12OpenT = (0:p12Horizon)*Ts;
figOpenLoop = figure('Name','Problem 12.4 - Open-loop NMPC prediction','Color','w');
tiledlayout(2,2);
for p12Output = 1:2
    nexttile(p12Output);
    plot(p12OpenT,p12OpenZ(p12Output,:),'k-'); hold on;
    yline(p12OpenRef(p12Output),'--');
    ylabel(sprintf('h_{%d} [cm]',p12Output)); xlabel('Prediction time [s]'); grid on;
    nexttile(p12Output+2);
    stairs(p12OpenT,[p12OpenU(p12Output,:) p12OpenU(p12Output,end)],'b-');
    ylabel(sprintf('F_{%d} [cm^3/s]',p12Output)); xlabel('Prediction time [s]'); grid on;
end
p12ShowPlot(figOpenLoop);
drawnow

%% Problem 12.5 - Closed-loop NMPC with integrating-disturbance EKF

p12Ctrl = p;
if p12UseIdentifiedModel
    p12Ctrl = p12Identified;
end
if runClosedLoop
    p12NMPC = p12BuildNMPC(p12Ctrl,p12,p12Horizon,p12Weights,p12MaxFlow,p12MaxMove,p12RK4Steps);
    p12Runs = cell(3,1);
    for p12Scenario = p12Cases
        fprintf('12.5 | Running NMPC case %d ...\n',p12Scenario);
        p12Time = 0:Ts:p12Duration;
        [p12Reference,p12PlantMean] = p12ScenarioData(p12Time,p12Scenario,p12);
        [p12ProcessNoise,p12SensorNoise] = p12Noise(numel(p12Time)-1,5,p12);
        p12Runs{p12Scenario} = p12ClosedLoop(p12NMPC,p12Ctrl,p12Reference, ...
            p12PlantMean,p12ProcessNoise,p12SensorNoise,p12);
        p12ReportCase(p12Time,p12Scenario,p12Reference,p12Runs{p12Scenario},p12);
        drawnow
    end
end

% Problem 12.6: compare these NMPC plots/metrics with those already
% obtained in Problem 11. No separate LMPC is reconstructed here.
fprintf('Problem 12 | Finished. \n');

%% Local functions

% Physical plant, sensors, simulator and CD-EKF are external .m files.

function [Utrain,Uval] = p12IdentificationInputs(t,us)
t = t(1:end-1);
Utrain = repmat(us,1,numel(t));
Uval = Utrain;
Utrain(1,t>=160 & t<520) = 1.25*us(1);
Utrain(2,t>=600 & t<1000) = 1.25*us(2);
Uval(1,t>=200 & t<600) = 0.85*us(1);
Uval(2,t>=720 & t<1040) = 1.20*us(2);
end

function [dW,measurementNoise] = p12Noise(nSteps,seed,cfg)
rng(seed,'twister');
dW = zeros(2,cfg.substeps,nSteps);
measurementNoise = zeros(2,nSteps+1);
L = chol(cfg.R,'lower');
measurementNoise(:,1) = L*randn(2,1);
for k = 1:nSteps
    dW(:,:,k) = sqrt(cfg.dt)*randn(2,cfg.substeps);
    measurementNoise(:,k+1) = L*randn(2,1);
end
end

function data = p12OpenData(U,seed,cfg)
nSteps = size(U,2);
[dW,v] = p12Noise(nSteps,seed,cfg);
means = repmat(cfg.Fbar,1,cfg.substeps*nSteps);
x = [cfg.xs;cfg.Fbar];
data.y = zeros(2,nSteps+1);
data.y(:,1) = cfg.C*x+v(:,1);
for k = 1:nSteps
    sub = (k-1)*cfg.substeps+(1:cfg.substeps);
    x = p12PlantStep(x,U(:,k),means(:,sub),dW(:,:,k),cfg);
    data.y(:,k+1) = cfg.C*x+v(:,k+1);
end
end

function xa = p12PlantStep(xa,u,means,dW,cfg)
for j = 1:cfg.substeps
    [f,G] = FourTankSDE(0,xa,u,means(:,j),cfg.aF,cfg.sigmaOU,cfg.p,'ou');
    xa = xa+cfg.dt*f+G*dW(:,j);
end
assert(isreal(xa) && all(isfinite(xa)) && all(xa(1:4)>0),'The stochastic plant reached an invalid state.');
end

function x = p12SteadyMass(p,u,d)
% Solve the four steady-state balances from the top tanks down.
q3 = (1-p(10))*u(2)+d(1);
q4 = (1-p(9))*u(1)+d(2);
q = [p(9)*u(1)+q3; p(10)*u(2)+q4; q3; q4];
x = p(12)*p(5:8).*(q./p(1:4)).^2/(2*p(11));
end

function J = p12ObjectiveValue(theta,U,y,cfg)
% Reject SQP trial parameters when their EKF leaves the physical domain.
try
    J = p12Likelihood(theta,U,y,cfg);
catch exception
    if ~strcmp(exception.identifier,'P12:InvalidEKFState') && ~strcmp(exception.identifier,'MATLAB:posdef')
        rethrow(exception);
    end
    J = 1e10+sum(theta.^2);
end
end

function [J,yPred,xFiltered] = p12Likelihood(theta,U,y,cfg)
pCandidate = cfg.p;
pCandidate(1:4) = theta;
x = [p12SteadyMass(pCandidate,cfg.us,cfg.Fbar);cfg.Fbar];
P = cfg.P0;
nSamples = size(y,2);
J = 0;
xFiltered = zeros(6,nSamples);
yPred = zeros(2,nSamples);
[x,P,e,Re] = FourTankCDEKF(y(:,1),cfg.us,x,P,pCandidate,cfg.Fbar,cfg.aF,cfg.sigmaOU,0,cfg.R);
xFiltered(:,1) = x;
yPred(:,1) = y(:,1)-e;
for k = 1:nSamples
    if k>1
        [x,P,e,Re] = FourTankCDEKF(y(:,k),U(:,k-1),x,P,pCandidate,cfg.Fbar,cfg.aF,cfg.sigmaOU,cfg.Ts,cfg.R);
        xFiltered(:,k) = x;
        yPred(:,k) = y(:,k)-e;
    end
    L = chol(Re,'lower');
    whitened = L\e;
    J = J+sum(log(diag(L)))+0.5*(whitened'*whitened);
end
end

function forecasts = p12Forecast(xFiltered,U,p,horizon,cfg)
% Roll forward using known inputs and the conditional OU mean.
nForecasts = size(U,2)-horizon+1;
forecasts = zeros(2,nForecasts);
forecastSubsteps = 10;
step = cfg.Ts/forecastSubsteps;
for k = 1:nForecasts
    x = xFiltered(:,k);
    for j = k:k+horizon-1
        for s = 1:forecastSubsteps
            drift = FourTankSDE(0,x,U(:,j),cfg.Fbar,cfg.aF,cfg.sigmaOU,p,'ou');
            x = x+step*drift;
        end
    end
    forecasts(:,k) = cfg.C*x;
end
end

function c = p12BuildNMPC(p,cfg,N,w,pumpMax,moveMax,M)
% Use the original course multiple-shooting and RK4 implementation.
% Scale only the optimization states; physical masses are unchanged.
scale = p12SteadyMass(p,cfg.us,cfg.Fbar);
model = @(x,u,d,parameters) FourTankSystem(0,scale.*fmax(x,1e-8),u,d,parameters)./scale;
X0 = ones(4,N+1);
U0 = repmat(cfg.us,1,N);
D0 = repmat(cfg.Fbar,1,N);
[opti,X,U,dist,x0] = casadiMultipleShooting(model,X0,U0,cfg.Ts,M,ones(4,1),D0,p);

previous = opti.parameter(2,1);
reference = opti.parameter(2,1);
opti.subject_to(X(:)>=repmat(1./scale,N+1,1));
opti.subject_to(U(:)>=0);
opti.subject_to(U(:)<=pumpMax);
moves = [U(:,1)-previous, U(:,2:end)-U(:,1:end-1)];
opti.subject_to(moves(:)>=-moveMax);
opti.subject_to(moves(:)<=moveMax);
Z = diag(1./(p(12)*p(5:6)))*diag(scale(1:2))*X(1:2,2:end);
J = 0.5*(w(1)*sumsqr(Z-repmat(reference,1,N)) + ...
         w(2)*sumsqr(U-repmat(cfg.us,1,N)) + w(3)*sumsqr(moves));
opti.minimize(J);
% Override only the solver verbosity/limits, not the professor's constraints.
opti.solver('ipopt',struct('print_time',false), ...
    struct('max_iter',250,'tol',1e-5,'acceptable_tol',1e-4,'print_level',0));
% The same professor's RK4 function is used for numerical warm-starting.
F = casadiCreateIntegrator(model,cfg.Ts,M,4,2,2,p);
c = struct('opti',opti,'X',X,'U',U,'x0',x0,'dist',dist, ...
    'previous',previous,'reference',reference,'scale',scale,'F',F, ...
    'N',N,'maxFlow',pumpMax,'maxMove',moveMax);
end

function [U,X,solveTime] = p12SolveNMPC(c,x,d,uPrevious,r,Uold,Xold)
c.opti.set_value(c.x0,x./c.scale);
c.opti.set_value(c.dist,repmat(d,1,c.N));   % estimated F3,F4 held across horizon
c.opti.set_value(c.previous,uPrevious);
c.opti.set_value(c.reference,r);
if isempty(Uold)
    guessU = repmat(uPrevious,1,c.N);
    guessX = zeros(4,c.N+1);
    guessX(:,1) = x./c.scale;
    for j = 1:c.N
        guessX(:,j+1) = full(c.F(guessX(:,j),guessU(:,j),d));
    end
else
    guessU = [Uold(:,2:end) Uold(:,end)];
    guessX = [Xold(:,2:end) Xold(:,end)]./c.scale;
    guessX(:,1) = x./c.scale;
end
c.opti.set_initial(c.X,guessX);
c.opti.set_initial(c.U,guessU);
clock = tic;
solution = c.opti.solve();
solveTime = toc(clock);
stats = solution.stats();
assert(stats.success,'IPOPT failed to solve the NMPC problem.');
U = full(solution.value(c.U));
X = full(solution.value(c.X)).*c.scale;
assert(all(isfinite(X),'all') && all(X>=1-1e-3,'all'),'Invalid NMPC state trajectory.');
p12CheckPumps(U,uPrevious,c.maxFlow,c.maxMove);
end

function p12CheckPumps(U,uPrevious,maxFlow,maxMove)
tolerance = 1e-3;
assert(all(isfinite(U),'all') && all(U>=-tolerance,'all') && all(U<=maxFlow+tolerance,'all'),'Pump magnitude bounds violated.');
assert(all(abs(diff([uPrevious U],1,2))<=maxMove+tolerance,'all'),'Pump move bounds violated.');
end

function [reference,means] = p12ScenarioData(t,test,cfg)
reference = repmat(cfg.hs,1,numel(t));
means = repmat(cfg.Fbar,1,(numel(t)-1)*cfg.substeps);
switch test
    case 1
        reference = reference+[5;-5]*(t>=200 & t<800)+[-5;5]*(t>=800 & t<1200);
    case 2
        reference = reference+[10;-8]*(t>=200 & t<800)+[-8;10]*(t>=800 & t<1200);
    case 3
        reference = repmat(cfg.hs+[5;-5],1,numel(t));
        % Apply the mean change at 650 s on the integration grid.
        tFine = (0:size(means,2)-1)*cfg.dt;
        means = means+[25;-20]*(tFine>=650);
    otherwise
        error('Choose test case 1, 2 or 3.');
end
end

function data = p12ClosedLoop(controller,pCtrl,reference,means,dW,v,cfg)
nSteps = size(reference,2)-1;
xa = [cfg.xs;cfg.Fbar];                 % physical plant keeps true parameters
x = [p12SteadyMass(pCtrl,cfg.us,cfg.Fbar);cfg.Fbar];
P = cfg.P0;
uPrevious = cfg.us;
Uold = [];
Xold = [];
data.z = zeros(2,nSteps+1);
data.inflows = zeros(2,nSteps+1);
data.estimatedInflows = zeros(2,nSteps+1);
data.u = zeros(2,nSteps);
data.solveTime = zeros(1,nSteps);
fprintf('  NMPC | Starting %d control steps...\n',nSteps);
for k = 1:nSteps+1
    data.z(:,k) = cfg.C*xa;
    data.inflows(:,k) = xa(5:6);
    y = data.z(:,k)+v(:,k);
    elapsed = cfg.Ts*(k>1);
    % Integrating EKF: no disturbance mean reversion (aF_EKF=0).
    [x,P] = FourTankCDEKF(y,uPrevious,x,P,pCtrl,cfg.Fbar,0,cfg.sigmaD,elapsed,cfg.R);
    data.estimatedInflows(:,k) = x(5:6);
    if k==nSteps+1
        break
    end
    try
        [Uold,Xold,data.solveTime(k)] = p12SolveNMPC( ...
            controller,x(1:4),x(5:6),uPrevious,reference(:,k),Uold,Xold);
    catch exception
        error('P12:ControllerFailed','%s at t = %.1f s',exception.message,(k-1)*cfg.Ts);
    end
    u = Uold(:,1);
    data.u(:,k) = u;
    sub = (k-1)*cfg.substeps+(1:cfg.substeps);
    xa = p12PlantStep(xa,u,means(:,sub),dW(:,:,k),cfg);
    uPrevious = u;
    if mod(k,50)==0 || k==nSteps
        fprintf('  NMPC | %d/%d steps done\n',k,nSteps);
        drawnow
    end
end
data.du = diff([cfg.us data.u],1,2);
end

function p12ReportCase(t,test,r,data,cfg)
rmse = sqrt(mean((data.z-r).^2,2));
movement = sum(abs(data.du),2);
meanTime = mean(data.solveTime);
maxTime = max(data.solveTime);
fprintf('12.5 | Case %d: RMSE [%.3f %.3f] cm, total moves [%.1f %.1f] cm^3/s, ', ...
    test,rmse(1),rmse(2),movement(1),movement(2));
fprintf('mean/max solve times %.3f/%.3f s.\n',meanTime,maxTime);
if test==3
    before = t>=400 & t<600;
    after = t>=1200;
    fprintf('12.5 | Case 3 mean errors before [%.3f %.3f] cm; after [%.3f %.3f] cm\n', ...
        mean(data.z(1,before)-r(1,before)),mean(data.z(2,before)-r(2,before)), ...
        mean(data.z(1,after)-r(1,after)),mean(data.z(2,after)-r(2,after)));
end
figCase = figure('Name',sprintf('Problem 12.5 - Case %d',test),'Color','w');
tiledlayout(4,2,'TileSpacing','compact','Padding','compact');
for j = 1:2
    nexttile(j);
    plot(t/60,data.z(j,:),'b-',t/60,r(j,:),'k--');
    grid on; ylabel(sprintf('h_{%d} [cm]',j));
    if j==1, legend('NMPC','Reference','Location','best'); end
    nexttile(j+2);
    stairs(t/60,[data.u(j,:) data.u(j,end)],'b-');
    grid on; ylabel(sprintf('F_{%d} [cm^3/s]',j));
    nexttile(j+4);
    stairs(t(1:end-1)/60,data.du(j,:),'b-');
    grid on; ylabel(sprintf('Delta F_{%d} [cm^3/s]',j));
    nexttile(j+6);
    plot(t/60,data.inflows(j,:),'k-',t/60,data.estimatedInflows(j,:),'b--');
    grid on; ylabel(sprintf('F_{%d} [cm^3/s]',j+2)); xlabel('Time [min]');
    if j==1, legend('OU plant','Integrating EKF','Location','best'); end
end
end

function p12ShowPlot(~)
% Figures are displayed directly by standard MATLAB scripts.
drawnow
end

function p12ShowTable(titleText,results)
fprintf('\n%s\n',titleText);
disp(results)
end
