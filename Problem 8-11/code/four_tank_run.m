function out = four_tank_run(root,problem,plant,setpoint,settings)
r = setpoint(:);
out.problem = problem;
out.r = r;
out.settings = settings;
models = {'P4','P5'};
problems = problem;
if problem == 11
    problems = 8:10;
    draws = load(fullfile(root,'data','noise_seed1.mat'));
end

for i = 1:2
    model = models{i};
    [m,p] = four_tank_models(model);
    out.hs = p.hs;
    if problem == 11 && i == 1
        [flow,noise] = experiment(draws,p,settings);
    end
    fprintf('\n%s model\n',model);
    for j = problems
        key = sprintf('P%d',j);
        d = mpc_design(m,p,j,settings);
        if problem == 11
            fprintf('Computing %s ...\n',key);
            a = simulate_loop(m,p,d,plant,flow,noise,r,settings.levelMax);
            rmse = sqrt(mean((a.z(:,2:end)-r).^2,2));
            excess = max([0; a.z(:)-settings.levelMax]);
            fprintf('RMSE: [%.3f %.3f] cm | peak above upper bound: %.3f cm\n', ...
                rmse(1),rmse(2),excess);
            if j == 10
                fprintf('Maximum planned slack: %.4f cm\n',max(a.slack));
            end
        else
            [~,plan] = mpc_compute(d,zeros(size(m.A,1),1),[0;0],r);
            a.t = (0:d.N)*p.Ts;
            a.z = [zeros(2,1) plan.Z];
            a.F = p.us + plan.U;
            a.du = plan.du;
            a.lower = plan.lower;
            a.upper = plan.upper;
            fprintf('First pump flows: [%.2f %.2f] cm^3/s\n',a.F(1,1),a.F(2,1));
        end
        out.(model).(key) = a;
    end
    if problem == 11
        a9 = out.(model).P9;
        a10 = out.(model).P10;
        fprintf('P9: predicted upper bound exceeded at %d of %d updates\n', ...
            sum(a9.predictedExcess > 1e-3),numel(a9.predictedExcess));
        difference = max(abs(a9.F-a10.F),[],2);
        fprintf('P9 vs P10: maximum pump flow difference [%.3f %.3f] cm^3/s\n', ...
            difference(1),difference(2));
    end
end
end

function [flow,noise] = experiment(draws,p,settings)
tau = 40;
stdF = 17.5;
sigmaOU = stdF*sqrt(2/tau);
n = size(draws.dW,2);
flow = zeros(2,n);
for i = 1:n-1
    flow(:,i+1) = (1-p.dt/tau)*flow(:,i)+sigmaOU*draws.dW(:,i);
end
if settings.inflowPulse
    t = (0:n-1)*p.dt;
    mask = t >= settings.pulseTime(1) & t < settings.pulseTime(2);
    flow(1,mask) = flow(1,mask)+settings.pulseFlow;
end
noise = draws.v(1:2,1:end-1);
end
