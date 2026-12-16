
% Problem 12.3 - Maximum-likelihood prediction-error identification
clear
close all
clc

testCase = 2;   % 1: Five-seed PEM, 2: Independent validation

a = 1.2272*ones(4,1);
A_tank = 380.1327*ones(4,1);
gamma = [0.6;0.7];
g = 981;
rho = 1;
p = [a;A_tank;gamma;g;rho];
us = [300;300];
Fbar = [175;175];

Ts = 4;
dt = 0.1;
N = 300;
T = 0:Ts:N*Ts;
tInput = T(1:N);
tauF = 40;
aF = 1/tauF;
stdF = 17.5;
sigmaOU = stdF*sqrt(2*aF);
R = 3*eye(2);

opts = optimoptions('fsolve','Display','off');
xs = fsolve(@(x) FourTankSystem(0,x,us,Fbar,p), ...
    10000*ones(4,1),opts);

% Training data
Utrain = repmat(us,1,N);
Utrain(1,tInput >= 160 & tInput < 520) = 1.25*us(1);
Utrain(2,tInput >= 600 & tInput < 1000) = 1.25*us(2);

rng(5,'twister')
[~,~,~,Ytrain,~] = SimulateFourTankSDE( ...
    xs,Utrain,Fbar,R,p,Ts,dt,'ou',aF,sigmaOU);

% Four outlet areas
thetaTrue = p(1:4);
theta0 = [1.0;1.4;1.0;1.4];

lb = 0.8*ones(4,1);
ub = 3.0*ones(4,1);

pem = @(theta,Y,U) FourTankPEM(theta,Y,U,us,p, ...
    Fbar,aF,sigmaOU,Ts,R,stdF);

options = optimoptions('fmincon','Display','off', ...
    'Algorithm','sqp','MaxIterations',50, ...
    'MaxFunctionEvaluations',350);

% Seed 5 identification
objective = @(theta) pem(theta,Ytrain,Utrain);

[thetaHat,Jhat] = fmincon(objective,theta0, ...
    [],[],[],[],lb,ub,[],options);

[Jinitial,~] = pem(theta0,Ytrain,Utrain);
[JtrueTrain,~] = pem(thetaTrue,Ytrain,Utrain);

errorPct = 100*(thetaHat-thetaTrue)./thetaTrue;

seed5Table = table((1:4)',thetaTrue,thetaHat,errorPct, ...
    'VariableNames',{'Tank','TrueArea_cm2', ...
    'EstimatedArea_cm2','Error_pct'});

fprintf('\nSeed 5 - Four-parameter estimation\n')
disp(seed5Table)

fprintf('Training objective: initial %.3f, true %.3f, estimated %.3f\n', ...
    Jinitial,JtrueTrain,Jhat)


if testCase == 1

    % Test 1 - Five-seed parameter identification
    thetaAll = zeros(4,5);
    thetaAll(:,5) = thetaHat;

    for seed = 1:4
        rng(seed,'twister')

        [~,~,~,Ysample,~] = SimulateFourTankSDE( ...
            xs,Utrain,Fbar,R,p,Ts,dt,'ou',aF,sigmaOU);

        cost = @(theta) pem(theta,Ysample,Utrain);

        thetaAll(:,seed) = fmincon(cost,theta0, ...
            [],[],[],[],lb,ub,[],options);
    end

    thetaMean = mean(thetaAll,2);
    thetaStd = std(thetaAll,0,2);
    meanAbsError = mean(abs( ...
        100*(thetaAll-thetaTrue)./thetaTrue),2);

    resultsTable = table((1:4)',thetaTrue, ...
        thetaMean,thetaStd,meanAbsError, ...
        'VariableNames',{'Tank','TrueArea_cm2', ...
        'MeanEstimate_cm2','StdEstimate_cm2', ...
        'MeanAbsError_pct'});

    fprintf('\nTest 1 - Five-seed results\n')
    disp(resultsTable)

    disp('Individual estimates (columns = seeds 1 to 5):')
    disp(thetaAll)

elseif testCase == 2

    % Test 2 - Independent validation
    Uval = repmat(us,1,N);
    Uval(1,tInput >= 200 & tInput < 600) = 0.85*us(1);
    Uval(2,tInput >= 720 & tInput < 1040) = 1.20*us(2);

    rng(8,'twister')
    [~,~,Tval,Yval,~] = SimulateFourTankSDE( ...
        xs,Uval,Fbar,R,p,Ts,dt,'ou',aF,sigmaOU);

    [JtrueVal,YpredTrue,~,XtrueFilt] = ...
        pem(thetaTrue,Yval,Uval);

    [JhatVal,YpredHat,~,XhatFilt] = ...
        pem(thetaHat,Yval,Uval);

    % One-step prediction errors
    rmseTrue = sqrt(mean((Yval-YpredTrue).^2,2));
    rmseHat = sqrt(mean((Yval-YpredHat).^2,2));

    % 30-step predictions (120 seconds)
    H = 30;

    pHat = p;
    pHat(1:4) = thetaHat;

    Y30true = zeros(2,N-H+1);
    Y30hat = zeros(2,N-H+1);

    for k = 1:N-H+1
        Ufuture = Uval(:,k:k+H-1);

        Y30true(:,k) = forecast30(XtrueFilt(:,k), ...
            Ufuture,p,Fbar,aF,Ts);

        Y30hat(:,k) = forecast30(XhatFilt(:,k), ...
            Ufuture,pHat,Fbar,aF,Ts);
    end

    idx = H+1:N+1;

    rmse30True = sqrt(mean((Yval(:,idx)-Y30true).^2,2));
    rmse30Hat = sqrt(mean((Yval(:,idx)-Y30hat).^2,2));

    validationTable = table((1:2)', ...
        rmseTrue,rmseHat,rmse30True,rmse30Hat, ...
        'VariableNames',{'Tank','True1Step', ...
        'Estimated1Step','True30Step','Estimated30Step'});

    fprintf('\nTest 2 - Validation RMSE [cm]\n')
    disp(validationTable)

    fprintf('Validation ML objective: true %.3f, estimated %.3f\n', ...
        JtrueVal,JhatVal)

    figure('Name','Problem 12.3 - 30-step validation','Color','w')

    for i = 1:2
        subplot(2,1,i)
        hold on

        plot(Tval(idx)/60,Yval(i,idx),'.', ...
            'Color',[.7 .7 .7],'DisplayName','Measurements')

        plot(Tval(idx)/60,Y30true(i,:),'k-', ...
            'LineWidth',1.2,'DisplayName','True model')

        plot(Tval(idx)/60,Y30hat(i,:),'b--', ...
            'LineWidth',1.2,'DisplayName','Estimated model')

        ylabel(sprintf('h_%d [cm]',i))
        grid on

        if i == 1
            legend('Location','best')
        else
            xlabel('Time [min]')
        end
    end

else
    error('testCase must be 1 or 2.')
end


function y = forecast30(x,U,p,Fbar,aF,Ts)

h = Ts/10;

for j = 1:size(U,2)
    for n = 1:10
        dm = FourTankSystem(0,x(1:4),U(:,j),x(5:6),p);
        dF = aF*(Fbar-x(5:6));

        x = x + h*[dm;dF];
    end
end

y = x(1:2)./(p(12)*p(5:6));

end
