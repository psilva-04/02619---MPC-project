function problem13_linear(mode)
    if nargin == 0
        mode = "all";
    end

    mode = string(mode);
    assert(any(mode == ["report","margin_quick","margin","all"]),'Unknown mode.');

    root = fileparts(mfilename('fullpath'));
    p = parameters(root);
    models = loadModels(p,root);

    for i = 1:2
        designs{i} = design(models{i},p);
    end

    dest = fullfile(root,'report_results');

    if ~isfolder(dest)
        mkdir(dest);
    end

    if mode == "report" || mode == "all"

        % Constant prices, variable prices and a shortage isolate key effects.

        rows = {};
        traces = cell(2,4);

        for i = 1:2
            for scene = ["constant","tariff","shortage"]

                r = simulate(p,models{i},designs{i},"EMPC", ...
                    "nonlinear",scene,0,1,root);

                rows{end+1} = metrics(r,p);

                if i == 2 && scene == "tariff"
                    tariff = r;
                end

                if i == 2 && scene == "shortage"
                    shortage = r;
                end

                if i == 2 && scene == "constant"
                    constant = r;
                end
            end

            % Linear plant checks and matched nonlinear stochastic comparisons.

            for plant = ["linear","nonlinear"]

                seeds = 1;

                if plant == "nonlinear"
                    seeds = 1:6;
                end

                for seed = seeds
                    for j = 1:4

                        controls = ["EMPC","EMPC","P9","P10-lower"];
                        margins = [0 2 2 2];

                        r = simulate(p,models{i},designs{i}, ...
                            controls(j),plant,"stochastic", ...
                            margins(j),seed,root);

                        rows{end+1} = metrics(r,p);

                        if plant == "nonlinear" && seed == 1
                            traces{i,j} = r;
                        end
                    end
                end
            end
        end

        raw = vertcat(rows{:});
        report = aggregate(raw);

        writetable(report,fullfile(dest,'controller_comparison.csv'));
        disp(report);

        comparisonPlot(traces(2,:),p,dest,'P5_controller_comparison');

        comparisonPlot({traces{1,2},traces{2,2}}, ...
            p,dest,'P4_P5_comparison');

        scenarioPlot(constant,tariff,shortage,p,dest);
        estimatorPlot(traces{2,2},p,dest);
        flowPlot(traces(2,:),p,dest);

        sensitivityRows = {};

        for i = 1:2
            for rho = [1 10 100]

                pp = p;
                pp.rho = rho;
                pp.penaltyCheck = true;

                for seed = 1:6

                    r = simulate(pp,models{i},designs{i}, ...
                        "EMPC","nonlinear","stochastic",2,seed,root);

                    row = metrics(r,pp);
                    row.Penalty = rho;
                    row.HardFeasible = r.hardFeasible;
                    row.Avoidable = r.avoidable;

                    sensitivityRows{end+1} = row;
                end
            end
        end

        writetable(vertcat(sensitivityRows{:}), ...
            fullfile(dest,'penalty_study.csv'));

        rows = {};

        for variant = 1:2

            pp = p;
            mm = models{1};

            if variant == 1

                mm.Q(9:12,9:12) = 4*eye(4);

            else

                mm = models{2};
                mm.C = mm.C(1:2,:);
                mm.D = mm.D(1:2,:);

                pp.R = eye(2);
                pp.Fmax = 500;
                pp.move = 40;

            end

            P = dare(mm.A',mm.C',mm.Q,pp.R);

            mm.K = P*mm.C'/(mm.C*P*mm.C'+pp.R);

            dd = design(mm,pp);

            for seed = 1:6

                r = simulate(pp,mm,dd,"EMPC","nonlinear", ...
                    "stochastic",2,seed,root);

                row = metrics(r,pp);
                row.Variant = variant;

                rows{end+1} = row;
            end
        end

        writetable(vertcat(rows{:}), ...
            fullfile(dest,'configuration_checks.csv'));

    end

    if mode == "margin_quick" || mode == "margin" || mode == "all"

        % Paired margin check; full mode also includes independent holdout.

        quick = mode == "margin_quick";
        seeds = 101:200;

        if quick
            seeds = 1:6;
        end

        rows = {};

        for i = 1:2

            if i == 1
                margins = [0 2 3 3.5];
            else
                margins = [0 1.5 2 2.5];
            end

            if quick

                if i == 1
                    margins = [0 2 3.5];
                else
                    margins = [0 1.5 2];
                end

            end

            for delta = margins
                for seed = seeds

                    r = simulate(p,models{i},designs{i}, ...
                        "EMPC","nonlinear","stochastic", ...
                        delta,seed,root);

                    rows{end+1} = metrics(r,p);

                end
            end
        end

        if ~quick

            for seed = 201:300

                r = simulate(p,models{2},designs{2}, ...
                    "EMPC","nonlinear","stochastic",2,seed,root);

                r.scene = "holdout";

                rows{end+1} = metrics(r,p);

            end
        end

        report = aggregate(vertcat(rows{:}));

        filename = 'margin_validation.csv';

        if quick
            filename = 'margin_quick.csv';
        end

        writetable(report,fullfile(dest,filename));
        disp(report);

    end
end


function p = parameters(root)

    % Shared physical and controller settings.

    p.Ts = 4;
    p.dt = 0.1;
    p.T = 300;
    p.N = 50;

    p.us = [300;300];
    p.ds = [175;175];

    p.a = 1.2272;
    p.g = 981;
    p.area = 380.1327;

    p.Bc = [.6  0;
             0 .7;
             0 .3;
            .4  0];

    p.Ec = [zeros(2);eye(2)];

    q = p.Bc*p.us + p.Ec*p.ds;

    q(1:2) = q(1:2) + q(3:4);

    p.hs = (q/p.a).^2/(2*p.g);

    p.floor = [65;84];

    p.Fmax = 400;
    p.move = 10;

    p.rho = 10;
    p.rhoTrack = 1e5;

    p.tau = 40;
    p.stdF = 17.5;
    p.R = eye(4);

    p.unit = p.Ts/1000;
    p.nsub = round(p.Ts/p.dt);

    p.lp = optimoptions('linprog', ...
        'Display','none', ...
        'ConstraintTolerance',1e-8, ...
        'OptimalityTolerance',1e-9);

    p.qp = optimoptions('quadprog', ...
        'Display','none', ...
        'Algorithm','interior-point-convex', ...
        'ConstraintTolerance',1e-8, ...
        'OptimalityTolerance',1e-9);

    data = load(fullfile(root,'data','model_prob5_discrete.mat'), ...
        'Ac_OU','Gc_OU','plant');

    assert(norm(data.Ac_OU(5:6,5:6)+eye(2)/p.tau,inf)<1e-10);

    assert(norm(data.Gc_OU(5:6,:) ...
        -p.stdF*sqrt(2/p.tau)*eye(2),inf)<1e-10);

    M = [data.Ac_OU(1:4,1:4),p.Bc,p.Ec;
         zeros(4,8)];

    E = expm(p.dt*M);

    p.Af = E(1:4,1:4);
    p.Bf = E(1:4,5:6);
    p.Ef = E(1:4,7:8);

    E = expm(p.Ts*M);

    assert(norm(E(1:4,:) ...
        -[data.plant.A,data.plant.B,data.plant.E],inf)<1e-8);

end


function models = loadModels(p,root)

    % Recompute stationary Kalman gains from the Problem 6 models.

    e = load(fullfile(root,'data','sysd_stochastic.mat'), ...
        'empirical','Ts_markov');

    f = load(fullfile(root,'data','model_prob5_discrete.mat'), ...
        'physical','Ts_disc');

    assert(e.Ts_markov == p.Ts && f.Ts_disc == p.Ts);

    models = {e.empirical,f.physical};
    names = ["P4","P5"];

    B = models{1}.B(1:8,:);

    models{1}.Q = blkdiag(625*(B*B'),.1225*eye(4));

    for i = 1:2

        m = models{i};
        m.name = names(i);

        assert(size(m.C,1) == 4 && all(m.D(:) == 0));

        P = dare(m.A',m.C',m.Q,p.R);

        m.K = P*m.C'/(m.C*P*m.C'+p.R);

        L = eye(size(P)) - m.K*m.C;

        Ppost = L*P*L' + m.K*p.R*m.K';

        assert(norm(P-m.A*Ppost*m.A'-m.Q,inf) ...
            < 1e-8*max(1,norm(P,inf)));

        assert(max(abs(eig(m.A*L))) < 1,'Unstable estimator.');

        m.Cz = m.C(1:2,:);

        models{i} = m;

    end
end


function d = design(m,p)

    % Condense dynamics, pump moves and lower-level constraints.

    N = p.N;
    n = 2*N;
    nx = size(m.A,1);

    d.Phi = zeros(n,nx);
    d.G = zeros(n);

    for i = 1:N

        ix = 2*i-1:2*i;

        d.Phi(ix,:) = m.Cz*m.A^i;

        for j = 1:i

            d.G(ix,2*j-1:2*j) = m.Cz*m.A^(i-j)*m.B;

        end
    end

    D = eye(N) - diag(ones(N-1,1),-1);

    d.L = kron(sparse(D),speye(2));

    d.E = speye(n,2);

    I = speye(n);
    O = sparse(n,n);

    d.A = [d.L;
          -d.L];

    d.As = [d.L          O;
           -d.L          O;
           -sparse(d.G) -I];

    d.lb = repmat(-p.us,N,1);
    d.ub = repmat(p.Fmax-p.us,N,1);

    d.lbs = [d.lb;zeros(n,1)];
    d.ubs = [d.ub;inf(n,1)];

    d.us = repmat(p.us,N,1);
    d.hs = repmat(p.hs(1:2),N,1);

    d.H = 100*(d.G'*d.G) + .01*I + d.L'*d.L;

    d.H = (d.H+d.H')/2;

    d.scale = sqrt(p.rhoTrack);

    d.At = [d.L          O;
           -d.L          O;
           -sparse(d.G) -I/d.scale];

    d.Hs = blkdiag(sparse(d.H),I);

    % Verify the condensed prediction against direct recursion.

    x = sin((1:nx)');
    U = cos((1:n)');
    z = zeros(n,1);

    for i = 1:N

        ix = 2*i-1:2*i;

        x = m.A*x + m.B*U(ix);

        z(ix) = m.Cz*x;

    end

    assert(norm(z-d.Phi*sin((1:nx)')-d.G*U,inf)<1e-8);

end


function [u,z,s,hardFeasible,avoidable] = ...
    compute(d,p,x,previous,c,target,control)

    % Solve the LP or the matched tracking QP.

    hardFeasible = 0;
    avoidable = 0;

    n = 2*p.N;

    free = d.hs + d.Phi*x;

    offset = d.E*previous;

    b = [p.move+offset;
         p.move-offset];

    floorZ = repmat(target,p.N,1);

    if control == "EMPC"

        g = [p.unit*c(:);
             p.rho*ones(n,1)];

        A = d.As;
        b = [b;free-floorZ];

        lb = d.lbs;
        ub = d.ubs;

        [v,f,flag,~,lambda] = linprog(g,A,b,[],[],lb,ub,p.lp);

        assert(flag == 1,'Economic LP failed.');

        gradient = g;

        if max(v(n+1:end)) < 1e-7

            hardFeasible = 1;

        elseif isfield(p,'penaltyCheck') && p.penaltyCheck

            [~,~,hf] = linprog(g(1:n),A(:,1:n),b,[],[], ...
                lb(1:n),ub(1:n),p.lp);

            hardFeasible = double(hf == 1);

            avoidable = hardFeasible*double(max(v(n+1:end))>1e-6);

        end

        offsetCost = p.unit*c(:)'*d.us;

        physicalCost = p.unit*c(:)'*(d.us+v(1:n));

        assert(abs(f+offsetCost-physicalCost ...
            -p.rho*sum(v(n+1:end))) < 1e-6*(1+abs(f)));

    elseif control == "P9"

        g = 100*d.G'*(free-floorZ) - d.L'*offset;

        A = d.A;

        lb = d.lb;
        ub = d.ub;

        [v,~,flag,~,lambda] = quadprog(d.H,g,A,b,[],[], ...
            lb,ub,[],p.qp);

        assert(flag == 1,'Tracking QP failed.');

        gradient = d.H*v + g;

    else

        % Problem 10 tracking with the lower service bound instead of the upper stress bound.

        g = [100*d.G'*(free-floorZ)-d.L'*offset;
             zeros(n,1)];

        A = d.At;
        b = [b;free-floorZ];

        lb = d.lbs;
        ub = d.ubs;

        [v,~,flag,~,lambda] = quadprog(d.Hs,g,A,b,[],[], ...
            lb,ub,[],p.qp);

        assert(flag == 1,'Soft tracking QP failed.');

        gradient = d.Hs*v + g;

    end

    checkKKT(gradient,A,b,lb,ub,v,lambda,control);

    U = v(1:n);

    Z = free + d.G*U;

    u = U(1:2);
    z = Z(1:2);

    s = nan(2,1);

    if numel(v) > n

        S = v(n+1:end);

        if control == "P10-lower"
            S = S/d.scale;
        end

        assert(min(Z+S-floorZ) >= -1e-5 && min(S) >= -1e-5);

        s = S(1:2);

    end
end


function checkKKT(g,A,b,lb,ub,v,L,control)

    % Check feasibility, dual signs, stationarity and complementarity.

    assert(all(isfinite(v)));

    r = A*v-b;

    il = isfinite(lb);
    iu = isfinite(ub);

    primal = max([0;
                  r;
                  lb-v;
                  v-ub]);

    dual = max([0;
                -L.ineqlin;
                -L.lower;
                -L.upper;
                abs(L.lower(~il));
                abs(L.upper(~iu))]);

    stat = norm(g+A'*L.ineqlin-L.lower+L.upper,inf);

    comp = norm([L.ineqlin.*r;
                 L.lower(il).*(v(il)-lb(il));
                 L.upper(iu).*(ub(iu)-v(iu))],inf);

    tol = 2e-4;

    if control ~= "EMPC"
        tol = 1e-2;
    end

    assert(primal < 1e-5 && dual < tol && ...
        stat < tol && comp < tol,'KKT check failed.');

end


function [price,flow,v] = scenario(p,scene,seed,root)

    % Identical disturbances and price preview for every paired run.

    t = (0:p.T+p.N-1)*p.Ts;

    price = ones(2,numel(t));

    if scene == "tariff" || scene == "stochastic"

        phase = mod(t,400);

        price(:,phase >= 80 & phase < 200) = .6;

        price(:,phase >= 200 & phase < 320) = 1.8;

    end

    n = p.T*p.nsub;

    flow = zeros(2,n);

    v = zeros(4,p.T+1);

    if scene == "stochastic"

        data = load(fullfile(root,'data','noise.mat'), ...
            sprintf('dw%d',seed),sprintf('v%d',seed));

        dw = data.(sprintf('dw%d',seed));

        v = data.(sprintf('v%d',seed));

        assert(isequal(size(dw),[2 n]) && ...
            isequal(size(v),[4 p.T+1]));

        diffusion = p.stdF*sqrt(2/p.tau);

        for k = 1:n-1

            flow(:,k+1) = (1-p.dt/p.tau)*flow(:,k) ...
                + diffusion*dw(:,k);

        end

    elseif scene == "shortage"

        tFine = (0:n-1)*p.dt;

        flow(:,tFine >= 400 & tFine < 640) = -145;

    end
end


function r = simulate(p,m,d,control,plant,scene,margin,seed,root)

    % Closed loop: measurement, KF update, optimization, plant and prediction.

    [price,flow,v] = scenario(p,scene,seed,root);

    target = p.floor + margin;

    prior = zeros(size(m.A,1),1);

    prev = zeros(2,1);

    mass = zeros(4,1);

    h = p.hs;

    r.model = m.name;
    r.control = control;
    r.plant = plant;
    r.scene = scene;
    r.margin = margin;
    r.seed = seed;

    r.h = zeros(4,p.T+1);
    r.h(:,1) = h;

    r.F = zeros(2,p.T);

    r.estimate = zeros(size(m.C,1),p.T);

    r.pred = zeros(2,p.T);

    r.slack = nan(2,p.T);

    r.fine = zeros(2,p.T*p.nsub);

    r.price = price(:,1:p.T);

    r.hardFeasible = 0;
    r.avoidable = 0;

    for k = 1:p.T

        ny = size(m.C,1);

        y = h(1:ny) - p.hs(1:ny) + v(1:ny,k);

        post = prior + m.K*(y-m.C*prior);

        r.estimate(:,k) = p.hs(1:ny) + m.C*post;

        [u,r.pred(:,k),r.slack(:,k),hf,av] = ...
            compute(d,p,post,prev,price(:,k:k+p.N-1), ...
            target,control);

        r.hardFeasible = r.hardFeasible + hf;

        r.avoidable = r.avoidable + av;

        F = p.us + u;

        r.F(:,k) = F;

        assert(all(F >= -1e-5 & F <= p.Fmax+1e-5) ...
            && all(abs(u-prev) <= p.move+1e-5));

        for j = (k-1)*p.nsub+(1:p.nsub)

            if plant == "linear"

                mass = p.Af*mass + p.Bf*u + p.Ef*flow(:,j);

                h = p.hs + mass/p.area;

            else

                q = p.a*sqrt(2*p.g*h);

                dh = p.Bc*F + p.Ec*(p.ds+flow(:,j)) - q;

                dh(1:2) = dh(1:2) + q(3:4);

                h = h + p.dt/p.area*dh;

            end

            assert(isreal(h) && all(isfinite(h)) ...
                && all(h >= 0),'Invalid tank height.');

            r.fine(:,j) = h(1:2);

        end

        r.h(:,k+1) = h;

        prior = m.A*post + m.B*u;

        prev = u;

    end

    r.t = (0:p.T)*p.Ts;

    r.cost = [0 cumsum(p.unit*sum(r.price.*r.F,1))];

end


function row = metrics(r,p)

    % Economic cost and physical service, evaluated on the fine grid.

    deficit = max(0,p.floor-[p.hs(1:2) r.fine]);

    e = r.pred - r.h(1:2,2:end);

    row = table( ...
        r.model, ...
        r.control, ...
        r.plant, ...
        r.scene, ...
        r.margin, ...
        r.seed, ...
        r.cost(end), ...
        p.unit*sum(r.F,'all'), ...
        max(deficit,[],'all'), ...
        p.dt*sum(any(deficit(:,2:end)>1e-6,1)), ...
        p.dt*sum(deficit(:,2:end),'all'), ...
        sqrt(mean(e.^2,'all')), ...
        sqrt(mean((r.estimate(1:2,:)-r.h(1:2,1:end-1)).^2,'all')), ...
        p.area/1000*sum(r.h(:,end)-p.hs), ...
        max(r.slack,[],'all'), ...
        'VariableNames', ...
        {'Model', ...
         'Controller', ...
         'Plant', ...
         'Scenario', ...
         'Margin_cm', ...
         'Seed', ...
         'Cost_CU', ...
         'Volume_L', ...
         'MaxDeficit_cm', ...
         'TimeBelow_s', ...
         'DeficitIntegral_cm_s', ...
         'PredictionRMSE_cm', ...
         'FilterRMSE_cm', ...
         'EndInventoryChange_L', ...
         'MaxFirstSlack_cm'});

    row.CheapFlow = mean(sum(r.F(:,r.price(1,:)==.6),1));

    row.PeakFlow = mean(sum(r.F(:,r.price(1,:)==1.8),1));

end


function out = aggregate(raw)

    % One report row per configuration.

    keys = {'Model','Controller','Plant','Scenario','Margin_cm'};

    [G,out] = findgroups(raw(:,keys));

    out.Runs = splitapply(@numel,raw.Seed,G);

    out.RunsWithViolation = splitapply(@(x)sum(x>1e-6), ...
        raw.MaxDeficit_cm,G);

    out.MeanCost_CU = splitapply(@mean,raw.Cost_CU,G);

    out.MeanVolume_L = splitapply(@mean,raw.Volume_L,G);

    out.WorstDeficit_cm = splitapply(@max,raw.MaxDeficit_cm,G);

    out.P99Deficit_cm = splitapply(@percentile99,raw.MaxDeficit_cm,G);

    out.MeanTimeBelow_s = splitapply(@mean,raw.TimeBelow_s,G);

    out.MeanDeficitIntegral_cm_s = splitapply(@mean, ...
        raw.DeficitIntegral_cm_s,G);

    out.MeanPredictionRMSE_cm = splitapply(@mean, ...
        raw.PredictionRMSE_cm,G);

    out.MeanFilterRMSE_cm = splitapply(@mean,raw.FilterRMSE_cm,G);

    out.MeanEndInventoryChange_L = splitapply(@mean, ...
        raw.EndInventoryChange_L,G);

    out.MeanCheapFlow = splitapply(@mean,raw.CheapFlow,G);

    out.MeanPeakFlow = splitapply(@mean,raw.PeakFlow,G);

    out.WorstFirstSlack_cm = splitapply(@max,raw.MaxFirstSlack_cm,G);

end


function q = percentile99(x)

    % Linear interpolation of the ordered empirical sample.

    x = sort(x(:));

    k = 1 + .99*(numel(x)-1);

    q = x(floor(k)) + (k-floor(k))*(x(ceil(k))-x(floor(k)));

end


function comparisonPlot(r,p,dest,name)

    % Matched heights, flows, price and realized economic cost.

    f = figure('Visible','off', ...
        'Color','w', ...
        'Position',[100 100 900 800]);

    tiledlayout(5,1,'TileSpacing','compact','Padding','compact');

    labels = cellfun(@(x)sprintf('%s %s, %g cm', ...
        x.model,x.control,x.margin),r,'UniformOutput',false);

    for i = 1:2

        nexttile;

        hold on;

        for j = 1:numel(r)

            plot(r{j}.t,r{j}.h(i,:),'LineWidth',1.2);

        end

        yline(p.floor(i),'k:','HandleVisibility','off');

        grid on;

        ylabel(sprintf('h_%d (cm)',i));

        if i == 1

            legend(labels,'Location','best','NumColumns',2);

        end
    end

    for i = 1:2

        nexttile;

        hold on;

        for j = 1:numel(r)

            stairs(r{j}.t,[r{j}.F(i,:) r{j}.F(i,end)], ...
                'LineWidth',1.1);

        end

        yline(p.Fmax,'k:');

        grid on;

        ylabel(sprintf('F_%d (cm^3/s)',i));

    end

    nexttile;

    hold on;

    yyaxis left

    for j = 1:numel(r)

        plot(r{j}.t,r{j}.cost,'LineWidth',1.2);

    end

    ylabel('Cost (CU)');

    yyaxis right

    stairs(r{1}.t,[r{1}.price(1,:) r{1}.price(1,end)],'k:');

    ylabel('Price (CU/L)');

    xlabel('Time (s)');

    grid on;

    exportgraphics(f,fullfile(dest,[name '.pdf']), ...
        'ContentType','vector');

    close(f);

end


function scenarioPlot(a,b,c,p,dest)

    % Isolate price preview and lower-level softening in deterministic tests.

    f = figure('Visible','off', ...
        'Color','w', ...
        'Position',[100 100 900 700]);

    tiledlayout(4,1,'TileSpacing','compact','Padding','compact');

    nexttile;

    stairs(a.t,[a.price(1,:) a.price(1,end)]);

    hold on;

    stairs(b.t,[b.price(1,:) b.price(1,end)]);

    ylabel('Price (CU/L)');

    legend('Constant','Variable');

    grid on;

    nexttile;

    stairs(a.t,[sum(a.F,1) sum(a.F(:,end))]);

    hold on;

    stairs(b.t,[sum(b.F,1) sum(b.F(:,end))]);

    ylabel('Total flow (cm^3/s)');

    legend('Constant','Variable');

    grid on;

    nexttile;

    plot(c.t,c.h(1:2,:)');

    hold on;

    yline(p.floor(1),'k:');

    yline(p.floor(2),'k:');

    ylabel('Height (cm)');

    legend('Tank 1','Tank 2');

    grid on;

    nexttile;

    stairs(c.t(2:end),c.slack');

    ylabel('First slack (cm)');

    xlabel('Time (s)');

    legend('Tank 1','Tank 2');

    grid on;

    exportgraphics(f,fullfile(dest,'price_and_shortage.pdf'), ...
        'ContentType','vector');

    close(f);

end


function estimatorPlot(r,p,dest)

    % Kalman estimates and one-step predictions on the nonlinear plant.

    f = figure('Visible','off', ...
        'Color','w', ...
        'Position',[100 100 900 440]);

    tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

    for i = 1:2

        nexttile;

        hold on;

        plot(r.t,r.h(i,:),'k','LineWidth',1.2);

        plot(r.t(1:end-1),r.estimate(i,:),'--','LineWidth',1);

        plot(r.t(2:end),r.pred(i,:),':','LineWidth',1.1);

        yline(p.floor(i),'k:','HandleVisibility','off');

        ylabel(sprintf('h_%d (cm)',i));

        grid on;

        if i == 1

            legend('True level','KF estimate', ...
                'One-step prediction','Location','best');

        end
    end

    xlabel('Time (s)');

    exportgraphics(f,fullfile(dest,'P5_Kalman_filter.pdf'), ...
        'ContentType','vector');

    close(f);

end


function flowPlot(r,p,dest)

    % Plot physical reserves and pumping under the common tariff.

    f = figure('Color','w');

    tiledlayout(4,1,'TileSpacing','compact');

    labels = {'Economic, no margin','Economic','P9','P10-L'};

    for i = 1:4

        nexttile;

        hold on;

        grid on;

        if i == 1

            stairs(r{2}.t,[r{2}.price(1,:) r{2}.price(1,end)],'k');

            ylabel('CU/L');

        else

            for j = 2:4

                if i < 4

                    plot((1:size(r{j}.fine,2))*p.dt, ...
                        r{j}.fine(i-1,:)-p.floor(i-1));

                else

                    stairs(r{j}.t,[sum(r{j}.F,1) sum(r{j}.F(:,end))]);

                end
            end

            if i < 4

                yline(0,'k:','HandleVisibility','off');

                ylabel(sprintf('h_%d reserve (cm)',i-1));

            else

                ylabel('Total flow (cm^3/s)');

            end

            if i == 2

                legend(labels(2:4));

            end
        end

        xlim([0 1200]);

    end

    xlabel('Time (s)');

    exportgraphics(f,fullfile(dest,'P13_flow.pdf'), ...
        'ContentType','vector');

end