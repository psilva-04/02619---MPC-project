function four_tank_plots(out)
loop = out.problem == 11;
problems = out.problem;
if loop
    problems = 8:10;
end

figure('Name','Tank levels');
for j = 1:2
    subplot(2,1,j); hold on; grid on;
    compare(out,problems,'z',j,false);
    yline(out.r(j),'k--','Reference','HandleVisibility','off');
    if any(problems == 10)
        yline(out.settings.levelMax,'k:','Upper bound','HandleVisibility','off');
        yline(-out.hs(j),'k:','Lower bound','HandleVisibility','off');
    end
    ylabel(sprintf('Tank %d level deviation (cm)',j));
    xlabel('Time (s)');

    if j == 1
        ylim([0 25]);
    else
        ylim([-30 20]);
    end
end

figure('Name','Absolute pump flows');
for j = 1:2
    subplot(2,1,j); hold on; grid on;
    compare(out,problems,'F',j,true);
    if any(problems >= 9)
        yline(0,'k:','HandleVisibility','off');
        yline(out.settings.pumpMax,'k:','HandleVisibility','off');
    end
    ylabel(sprintf('F_%d (cm^3/s)',j));
    xlabel('Time (s)');
end

figure('Name','Input change per sample');
for j = 1:2
    subplot(2,1,j); hold on; grid on;
    compare(out,problems,'du',j,true);
    if any(problems >= 9)
        yline(out.settings.moveMax,'k:','HandleVisibility','off');
        yline(-out.settings.moveMax,'k:','HandleVisibility','off');
    end
    ylabel(sprintf('\\Delta F_%d (cm^3/s)',j));
    xlabel('Time (s)');
end

if out.problem == 10
    figure('Name','Predicted slack');
    for j = 1:2
        subplot(2,1,j); hold on; grid on;
        models = {'P4','P5'};
        for i = 1:2
            a = out.(models{i}).P10;
            s = max(a.lower,a.upper);
            draw(a.t(2:end),s(j,:),10,i,false,models{i});
        end
        legendKey(10);
        ylabel(sprintf('Tank %d slack (cm)',j));
        xlabel('Prediction time (s)');
    end
end

if loop && out.settings.inflowPulse
    a = out.P4.P9;
    figure('Name','Disturbance');
    plot(a.t(1:end-1),a.inflows'); grid on;
    legend('F_3','F_4'); xlabel('Time (s)'); ylabel('Inflow (cm^3/s)');
    xlim([0 a.t(end)]);

    figure('Name','P9 and P10 level constraint comparison');
    for j = 1:2
        subplot(2,1,j); hold on; grid on;
        models = {'P4','P5'};
        for i = 1:2
            for k = 9:10
                b = out.(models{i}).(sprintf('P%d',k));
                y = max(b.z(j,:)-out.settings.levelMax,0);
                draw(b.t,y,k,i,false,sprintf('P%d - %s',k,models{i}));
            end
        end
        pulseLines(out);
        xlim([0 a.t(end)]); legendKey(9:10);
        ylabel(sprintf('Tank %d excess (cm)',j)); xlabel('Time (s)');
    end

    figure('Name','Predicted upper bound violation and slack');
    subplot(2,1,1); hold on; grid on;
    compare(out,9:10,'predictedExcess',1,true);
    ylabel('Predicted upper excess (cm)'); xlabel('Time (s)');
    subplot(2,1,2); hold on; grid on;
    compare(out,10,'slack',1,true);
    ylabel('Maximum P10 slack (cm)'); xlabel('Time (s)');
end
end

function compare(out,problems,field,j,isStep)
models = {'P4','P5'};
for i = 1:2
    for k = problems
        a = out.(models{i}).(sprintf('P%d',k));
        data = a.(field);
        y = data(j,:);
        if out.problem == 11
            name = sprintf('P%d - %s model',k,models{i});
        else
            name = [models{i} ' model'];
        end
        draw(a.t,y,k,i,isStep,name);
    end
end
pulseLines(out);
xlim([0 a.t(end)]);
legendKey(problems);
end

function draw(t,y,problem,model,isStep,name)
% Color distinguishes the controller; line style distinguishes the model.
colors = [0 0.35 0.75; 0.75 0.20 0.05; 0 0.48 0.28];
color = colors(problem-7,:);
style = '-';
if model == 1
    color = 0.65*color+0.35;
    style = '--';
end
if isStep
    if numel(t) == numel(y)+1
        y = [y y(end)];
    end
    stairs(t,y,'Color',color,'LineStyle',style,'LineWidth',1.5,'DisplayName',name);
else
    plot(t,y,'Color',color,'LineStyle',style,'LineWidth',1.5,'DisplayName',name);
end
end

function pulseLines(out)
if out.problem == 11 && out.settings.inflowPulse
    for t = out.settings.pulseTime
        xline(t,'k:','HandleVisibility','off');
    end
end
end


function legendKey(problems)

colors = [0 0.35 0.75;
          0.75 0.20 0.05;
          0 0.48 0.28];

h = gobjects(0);
names = {};

if numel(problems) > 1
    for k = problems
        c = colors(k-7,:);
        h(end+1) = plot(NaN,NaN,'s','Color',c,...
            'MarkerFaceColor',c,'LineStyle','none');
        names{end+1} = sprintf('P%d',k);
    end
end

h(end+1) = plot(NaN,NaN,'k--','LineWidth',1.5);
names{end+1} = 'P4 model';

h(end+1) = plot(NaN,NaN,'k-','LineWidth',1.5);
names{end+1} = 'P5 model';

legend(h,names,'Location','best',...
    'NumColumns',2,'AutoUpdate','off');

end