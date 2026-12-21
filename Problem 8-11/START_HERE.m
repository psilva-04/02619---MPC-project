clear; clc; close all;

problem = 11;                 % 8-10: prediction, 11: closed-loop simulation
setpoint = [20; -15];        % level changes from steady state (cm)
plant = 'linear';         % P11: 'linear' or 'nonlinear'

settings.pumpMax = 500;      % maximum pump flow (cm^3/s)
settings.moveMax = 40;       % maximum input change per sample (cm^3/s)
settings.levelMax = 21;      % upper level deviation (cm)
settings.horizon = 50;       % prediction steps (Ts = 4 s)

settings.inflowPulse = true; % P11: disturbance test
settings.pulseTime = [400 600];
settings.pulseFlow = 160;     % extra inflow to each upper tank (cm^3/s)

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'code'));
results = four_tank_run(root,problem,plant,setpoint,settings);
four_tank_plots(results);

%% Export all open figures on a white background for LaTeX
imgDir = fullfile(pwd, 'images');
if ~exist(imgDir, 'dir')
    mkdir(imgDir);
end

if problem == 11
    prefix = sprintf('p11_%s_', plant);
else
    prefix = sprintf('p%d_', problem);
end

figs = flipud(findobj(groot, 'Type', 'figure'));
fprintf('Found %d open figure(s).\n', numel(figs));

for k = 1:numel(figs)
    fig = figs(k);
    try
        figure(fig); % bring tab/window into focus so it renders
        try
            theme(fig, 'light');
        catch
            set(fig, 'Color', 'w');
            axs = findall(fig, 'Type', 'axes');
            set(axs, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', ...
                'GridColor', [0.15 0.15 0.15]);
            legs = findall(fig, 'Type', 'legend');
            set(legs, 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [0.15 0.15 0.15]);
        end

        % Undock and set consistent size (wrapped so it never blocks saving)
        try
            if strcmp(fig.WindowStyle, 'docked')
                fig.WindowStyle = 'normal';
            end
            set(fig, 'Position', [100 100 720 460]);
        catch
        end

        set(fig, 'Color', 'w');
        drawnow;
        pause(0.1);

        cleanName = regexprep(lower(fig.Name), '[^a-z0-9]+', '_');
        cleanName = regexprep(cleanName, '^_|_$', '');
        if isempty(cleanName)
            cleanName = sprintf('fig_%d', k);
        end

        filePath = fullfile(imgDir, [prefix cleanName '.png']);
        exportgraphics(fig, filePath, 'BackgroundColor', 'white', 'Resolution', 300);
        fprintf('  [%d/%d] Saved: %s\n', k, numel(figs), [prefix cleanName '.png']);
    catch ME
        fprintf('  [%d/%d] FAILED on "%s": %s\n', k, numel(figs), fig.Name, ME.message);
    end
end