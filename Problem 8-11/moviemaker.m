
clear; close all; clc;

%% --- 1. Settings (change these to animate P8, P9, P10 or P4/P5) ---
modelName   = 'P5';          % 'P4' or 'P5'
ctrlProblem = 10;            % 8 (unconstrained), 9 (input), 10 (soft output)
plantType   = 'nonlinear';   % 'linear' or 'nonlinear'
setpoint    = [-15; -15];     % Tank 1 & 2 target deviations [cm]
outFile     = sprintf('mpc_movie_P%d_%s_%s.mp4', ctrlProblem, modelName, plantType);
fps         = 60;            % 300 samples / 15 fps = 20-second movie

settings.horizon     = 50;   % 200 s horizon (Ts = 4 s)
settings.pumpMax     = 500;
settings.moveMax     = 40;
settings.levelMax    = 21;
settings.inflowPulse = true;
settings.pulseTime   = [400 600];
settings.pulseFlow   = 160;

%% --- 2. Run Simulation & Record Full Horizons + All 4 Tank Heights ---
[m, p] = four_tank_models(modelName);
d      = mpc_design(m, p, ctrlProblem, settings);
r      = setpoint(:);

% Load the same noise/disturbance realization used in Problem 11
noiseFile = fullfile(pwd, 'data', 'noise_seed1.mat');
if exist(noiseFile, 'file')
    draws = load(noiseFile);
else
    rng(1);
    draws.dW = sqrt(p.dt) * randn(2, round(1200 / p.dt));
    draws.v  = randn(2, round(1200 / p.Ts) + 1);
end

% Generate OU disturbances + optional F3 flood pulse
tau = 40; stdF = 17.5; sigmaOU = stdF * sqrt(2 / tau);
nFine = size(draws.dW, 2);
flow  = zeros(2, nFine);
for i = 1:nFine-1
    flow(:,i+1) = (1 - p.dt/tau)*flow(:,i) + sigmaOU*draws.dW(:,i);
end
if settings.inflowPulse
    tFine = (0:nFine-1) * p.dt;
    mask  = tFine >= settings.pulseTime(1) & tFine < settings.pulseTime(2);
    flow(1,mask) = flow(1,mask) + settings.pulseFlow;
end
noise = draws.v(1:2, 1:end-1);

T  = size(noise, 2);
ns = round(p.Ts / p.dt);
N  = settings.horizon;
t  = (0:T) * p.Ts;

% Preallocate logs for animation
H_hist = zeros(4, T+1);        % Absolute water heights [cm] for all 4 tanks
z_hist = zeros(2, T+1);        % Controlled level deviations [cm]
F_hist = zeros(2, T);          % Applied absolute pump flows [cm^3/s]
Z_plan = zeros(2, N+1, T);     % Full horizon predicted outputs [cm]
F_plan = zeros(2, N, T);       % Full horizon planned pump flows [cm^3/s]

mass  = zeros(4, 1);
prior = zeros(size(m.A, 1), 1);
prev  = [0; 0];

fprintf('Simulating P%d (%s model on %s plant)...\n', ctrlProblem, modelName, plantType);
for k = 1:T
    H_hist(:,k) = p.hs + mass / p.area;
    z_hist(:,k) = mass(1:2) / p.area;

    % 1. Kalman measurement update (2 noisy sensors)
    y    = mass(1:2) / p.area + noise(:,k);
    post = prior + m.K * (y - m.C * prior);

    % 2. Solve MPC over horizon N
    [u, plan] = mpc_compute(d, post, prev, r);
    F_k = p.us + u;
    F_hist(:,k)   = F_k;
    Z_plan(:,:,k) = [m.Cz * post, plan.Z]; % Start forecast from current estimate
    F_plan(:,:,k) = p.us + plan.U;

    % 3. Advance physical plant over Ts = 4 s
    for j = (k-1)*ns + (1:ns)
        if strcmp(plantType, 'linear')
            mass = p.Af*mass + p.Bf*u + p.Ef*flow(:,j);
        else
            h  = p.hs + mass / p.area;
            q  = p.a * sqrt(2 * p.g * h);
            dm = p.Bc*F_k + p.Ec*(p.ds + flow(:,j)) - q;
            dm(1:2) = dm(1:2) + q(3:4);
            mass = mass + p.dt * dm;
        end
    end

    % 4. Kalman time update
    prior = m.A*post + m.B*u;
    prev  = u;
end
H_hist(:,T+1) = p.hs + mass / p.area;
z_hist(:,T+1) = mass(1:2) / p.area;

%% --- 3. Set Up White-Background Animation Figure ---
fig = figure('Name', 'MPC Animation', 'Color', 'w', ...
             'Position', [60 60 1280 720], 'Resize', 'off');
try
    if strcmp(fig.WindowStyle, 'docked'), fig.WindowStyle = 'normal'; end
    theme(fig, 'light');
catch
end

c1 = [0.00 0.45 0.74]; % Tank 1 / Pump 1 (blue)
c2 = [0.85 0.33 0.10]; % Tank 2 / Pump 2 (orange-red)

% === LEFT PANEL: 4-Tank Physical Schematic ===
axT = subplot(2, 3, [1 4]);
hold(axT, 'on'); axis(axT, 'off');
xlim(axT, [0 10]); ylim(axT, [0 11.5]);

% Tank geometry: [x, y, width, height] for Tanks 1..4
% Layout: Tank 3 above Tank 1 (left), Tank 4 above Tank 2 (right)
tPos = [1.0 1.2 3.2 4.0;   % Tank 1 (bottom-left)
        5.8 1.2 3.2 4.0;   % Tank 2 (bottom-right)
        1.0 6.6 3.2 3.2;   % Tank 3 (top-left)
        5.8 6.6 3.2 3.2];  % Tank 4 (top-right)

hCap = [110; 110; 70; 70]; % Visual tank ceiling [cm]
waterCol = [0.30 0.70 0.95; 0.30 0.70 0.95; 0.50 0.80 0.98; 0.50 0.80 0.98];

% Connecting drain pipes (Tank 3->1, Tank 4->2, and outlets)
plot(axT, [2.6 2.6], [6.6 5.2], 'Color', [0.4 0.4 0.4], 'LineWidth', 3);
plot(axT, [7.4 7.4], [6.6 5.2], 'Color', [0.4 0.4 0.4], 'LineWidth', 3);
plot(axT, [2.6 2.6], [1.2 0.4], 'Color', [0.4 0.4 0.4], 'LineWidth', 3);
plot(axT, [7.4 7.4], [1.2 0.4], 'Color', [0.4 0.4 0.4], 'LineWidth', 3);

hWater = gobjects(4,1);
hLabel = gobjects(4,1);
for i = 1:4
    x0 = tPos(i,1); y0 = tPos(i,2); w = tPos(i,3); h = tPos(i,4);
    hWater(i) = rectangle(axT, 'Position', [x0, y0, w, 0.01], ...
        'FaceColor', waterCol(i,:), 'EdgeColor', 'none');
    % Open-top tank walls
    plot(axT, [x0 x0 x0+w x0+w], [y0+h y0 y0 y0+h], 'k-', 'LineWidth', 2.2);
    text(axT, x0 + w/2, y0 + h + 0.35, sprintf('Tank %d', i), ...
        'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 10);
    hLabel(i) = text(axT, x0 + w/2, y0 + 0.45, '', ...
        'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 9, 'Color', [0.1 0.1 0.1]);
end

% Setpoint lines on Tanks 1 & 2, and upper bound line on Tank 1
for i = 1:2
    x0 = tPos(i,1); y0 = tPos(i,2); w = tPos(i,3); h = tPos(i,4);
    ySp = y0 + ((p.hs(i) + r(i)) / hCap(i)) * h;
    plot(axT, [x0-0.15 x0+w+0.15], [ySp ySp], 'k--', 'LineWidth', 1.4);
    text(axT, x0+w+0.2, ySp, 'r', 'FontSize', 9, 'FontWeight', 'bold');
end
if ctrlProblem == 10
    yMax1 = tPos(1,2) + ((p.hs(1) + settings.levelMax) / hCap(1)) * tPos(1,4);
    plot(axT, [tPos(1,1)-0.15 tPos(1,1)+tPos(1,3)+0.15], [yMax1 yMax1], 'r:', 'LineWidth', 1.8);
    text(axT, tPos(1,1)-0.25, yMax1, 'z_{max}', 'Color', 'r', ...
        'HorizontalAlignment', 'right', 'FontSize', 8, 'FontWeight', 'bold');
end

% Flood alert banner above Tank 3 (shown only during 400-600 s)
hFlood = text(axT, 2.6, 10.75, 'FLOOD +160 cm^3/s', 'Color', [0.85 0.1 0.1], ...
    'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 10, 'Visible', 'off');
hTimeTxt = title(axT, 'Quadruple-Tank Plant (t = 0 s)', 'FontSize', 12);

% === TOP-RIGHT PANEL: Tank Level Deviations + Prediction Horizon ===
axZ = subplot(2, 3, [2 3]);
hold(axZ, 'on'); grid(axZ, 'on');
xlim(axZ, [0 t(end)]); ylim(axZ, [-22 26]);
ylabel(axZ, 'Level deviation (cm)');
title(axZ, sprintf('Controlled Outputs & Receding Prediction Horizon (P%d, %s)', ctrlProblem, modelName));

% Shaded flood pulse window (static) & sliding horizon window (dynamic)
if settings.inflowPulse
    patch(axZ, [settings.pulseTime(1) settings.pulseTime(2) settings.pulseTime(2) settings.pulseTime(1)], ...
        [-22 -22 26 26], [1 0.85 0.85], 'EdgeColor', 'none', 'FaceAlpha', 0.45, 'HandleVisibility', 'off');
end
hWinZ = patch(axZ, [0 0 0 0], [-22 -22 26 26], [0.2 0.5 0.9], ...
    'EdgeColor', 'none', 'FaceAlpha', 0.10, 'HandleVisibility', 'off');

yline(axZ, r(1), '--', 'Color', c1, 'Alpha', 0.5, 'HandleVisibility', 'off');
yline(axZ, r(2), '--', 'Color', c2, 'Alpha', 0.5, 'HandleVisibility', 'off');
if ctrlProblem == 10
    yline(axZ, settings.levelMax, 'r:', 'LineWidth', 1.4, 'DisplayName', 'Upper bound (21 cm)');
end

hZ1_past = plot(axZ, NaN, NaN, '-',  'Color', c1, 'LineWidth', 2.0, 'DisplayName', 'Tank 1 actual');
hZ1_pred = plot(axZ, NaN, NaN, '--', 'Color', c1, 'LineWidth', 1.6, 'DisplayName', 'Tank 1 MPC forecast');
hZ2_past = plot(axZ, NaN, NaN, '-',  'Color', c2, 'LineWidth', 2.0, 'DisplayName', 'Tank 2 actual');
hZ2_pred = plot(axZ, NaN, NaN, '--', 'Color', c2, 'LineWidth', 1.6, 'DisplayName', 'Tank 2 MPC forecast');
hNowZ    = xline(axZ, 0, 'k-', 'LineWidth', 1.2, 'HandleVisibility', 'off');
legend(axZ, 'Location', 'southeast', 'NumColumns', 2);

% === BOTTOM-RIGHT PANEL: Pump Flows + Planned Input Horizon ===
axU = subplot(2, 3, [5 6]);
hold(axU, 'on'); grid(axU, 'on');
xlim(axU, [0 t(end)]);
if ctrlProblem == 8
    ylim(axU, [-100 760]);
else
    ylim(axU, [-20 540]);
end
xlabel(axU, 'Time (s)'); ylabel(axU, 'Pump flow (cm^3/s)');
title(axU, 'Applied Pump Flows & Planned Control Horizon');

if settings.inflowPulse
    yl = ylim(axU);
    patch(axU, [settings.pulseTime(1) settings.pulseTime(2) settings.pulseTime(2) settings.pulseTime(1)], ...
        [yl(1) yl(1) yl(2) yl(2)], [1 0.85 0.85], 'EdgeColor', 'none', 'FaceAlpha', 0.45, 'HandleVisibility', 'off');
end
yl = ylim(axU);
hWinU = patch(axU, [0 0 0 0], [yl(1) yl(1) yl(2) yl(2)], [0.2 0.5 0.9], ...
    'EdgeColor', 'none', 'FaceAlpha', 0.10, 'HandleVisibility', 'off');

if ctrlProblem >= 9
    yline(axU, 0, 'k:', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    yline(axU, settings.pumpMax, 'k:', 'LineWidth', 1.2, 'DisplayName', 'Pump limits [0, 500]');
end

hU1_past = stairs(axU, NaN, NaN, '-',  'Color', c1, 'LineWidth', 2.0, 'DisplayName', 'F_1 applied');
hU1_plan = stairs(axU, NaN, NaN, '--', 'Color', c1, 'LineWidth', 1.5, 'DisplayName', 'F_1 planned');
hU2_past = stairs(axU, NaN, NaN, '-',  'Color', c2, 'LineWidth', 2.0, 'DisplayName', 'F_2 applied');
hU2_plan = stairs(axU, NaN, NaN, '--', 'Color', c2, 'LineWidth', 1.5, 'DisplayName', 'F_2 planned');
hNowU    = xline(axU, 0, 'k-', 'LineWidth', 1.2, 'HandleVisibility', 'off');
legend(axU, 'Location', 'northeast', 'NumColumns', 2);

%% --- 4. Render & Record MP4 Video ---
v = VideoWriter(outFile, 'MPEG-4');
v.FrameRate = fps;
v.Quality   = 95;
open(v);

fprintf('Recording %d frames to %s ...\n', T, outFile);
for k = 1:T
    tNow = t(k);
    tHor = tNow + (0:N) * p.Ts;

    % Update 4 tank water rectangles
    for i = 1:4
        frac = max(0.01, min(1.0, H_hist(i,k) / hCap(i)));
        set(hWater(i), 'Position', [tPos(i,1), tPos(i,2), tPos(i,3), frac * tPos(i,4)]);
        set(hLabel(i), 'String', sprintf('%.1f cm', H_hist(i,k)));
    end
    set(hTimeTxt, 'String', sprintf('Quadruple-Tank Plant (t = %d s)', round(tNow)));

    % Toggle flood alert badge on Tank 3
    if settings.inflowPulse && tNow >= settings.pulseTime(1) && tNow < settings.pulseTime(2)
        set(hFlood, 'Visible', 'on');
    else
        set(hFlood, 'Visible', 'off');
    end

    % Update shaded prediction horizon windows [tNow, tNow + N*Ts]
    tEndWin = min(tNow + N * p.Ts, t(end));
    set(hWinZ, 'XData', [tNow tEndWin tEndWin tNow]);
    set(hWinU, 'XData', [tNow tEndWin tEndWin tNow]);
    hNowZ.Value = tNow;
    hNowU.Value = tNow;

    % Update level history + live MPC predicted output horizon
    set(hZ1_past, 'XData', t(1:k), 'YData', z_hist(1,1:k));
    set(hZ2_past, 'XData', t(1:k), 'YData', z_hist(2,1:k));
    set(hZ1_pred, 'XData', tHor,   'YData', Z_plan(1,:,k));
    set(hZ2_pred, 'XData', tHor,   'YData', Z_plan(2,:,k));

    % Update pump flow history + live MPC planned input horizon
    set(hU1_past, 'XData', t(1:k+1), 'YData', [F_hist(1,1:k), F_hist(1,k)]);
    set(hU2_past, 'XData', t(1:k+1), 'YData', [F_hist(2,1:k), F_hist(2,k)]);
    set(hU1_plan, 'XData', tHor,     'YData', [F_plan(1,:,k), F_plan(1,end,k)]);
    set(hU2_plan, 'XData', tHor,     'YData', [F_plan(2,:,k), F_plan(2,end,k)]);

    drawnow limitrate;
    writeVideo(v, getframe(fig));
end

close(v);
fprintf('Done! Saved movie to: %s\n', fullfile(pwd, outFile));