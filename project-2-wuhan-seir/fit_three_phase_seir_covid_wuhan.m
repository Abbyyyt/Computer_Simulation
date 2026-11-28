function fit_three_phase_seir_covid_wuhan()
% Wuhan first-wave COVID-19
% Three-phase piecewise SEIR + three-phase SIR baseline
% With 7-day reporting-jump redistribution around 2020-02-12 ~ 2020-02-14

clc; close all;

%% ========================= CONFIG =========================
cfg = struct();

% CSV format:
%   date,cumulative_cases
%   2020-01-16,45
%   2020-01-17,62
cfg.data_file = 'wuhan_first_wave_template.csv';

% If CSV is missing, use synthetic demo so the script still runs
cfg.use_demo_if_missing = true;

cfg.region_name = 'Wuhan first wave';
cfg.population  = 11e6;

cfg.fit_start = datetime(2020,1,16);
cfg.fit_end   = datetime(2020,3,1);

% Three phases
cfg.change_date_1 = datetime(2020,1,23);   % lockdown / major intervention
cfg.change_date_2 = datetime(2020,2,12);   % reporting / diagnosis phase change

cfg.fit_seir = true;
cfg.fit_sir  = true;

% Fixed epidemiological parameters
cfg.sigma = 1/5.2;   % exposed -> infectious
cfg.gamma = 1/7.0;   % infectious -> removed

% Bounds
cfg.beta_bounds = [0.05, 2.50];
cfg.E0_bounds   = [1, 2e4];
cfg.I0_bounds   = [1, 2e4];

% Weighted loss
cfg.loss_weight_power = 0.35;

% Downweight the jump window slightly
cfg.downweight_jump = true;
cfg.jump_start  = datetime(2020,2,12);
cfg.jump_end    = datetime(2020,2,14);
cfg.jump_weight = 0.40;

% Reporting jump redistribution
cfg.adjust_reporting_jump = true;
cfg.adjust_method = '7day';
cfg.redistribute_start = datetime(2020,2,12);
cfg.redistribute_end   = datetime(2020,2,14);
cfg.redistribute_days  = 7;

% Counterfactual shifts for first change point
cfg.counterfactual_shift_days = [-5, 0, 5];

rng(7);

%% ========================= LOAD DATA =========================
[data, used_demo] = load_case_data(cfg);

%% ========================= FIT =========================
results = struct();

if cfg.fit_seir
    results.seir = fit_piecewise_seir(data, cfg);
end

if cfg.fit_sir
    results.sir = fit_piecewise_sir(data, cfg);
end

%% ========================= PLOTS =========================
make_summary_figure(data, results, cfg, used_demo);
make_compartment_figure(results, cfg);
make_counterfactual_figure(data, results, cfg);

%% ========================= PRINT SUMMARY =========================
fprintf('\n=========================================================\n');
fprintf('Region: %s\n', cfg.region_name);
fprintf('Fit window: %s to %s\n', datestr(data.date(1)), datestr(data.date(end)));

if used_demo
    fprintf('NOTE: CSV not found, synthetic demo data were used.\n');
end

if cfg.adjust_reporting_jump
    fprintf('Reporting-jump adjustment: %s redistribution over %d days\n', ...
        cfg.adjust_method, cfg.redistribute_days);
end

fprintf('Three phases:\n');
fprintf('  phase 1 before %s\n', datestr(cfg.change_date_1,'yyyy-mm-dd'));
fprintf('  phase 2 from %s to %s\n', ...
    datestr(cfg.change_date_1,'yyyy-mm-dd'), datestr(cfg.change_date_2-1,'yyyy-mm-dd'));
fprintf('  phase 3 from %s onward\n', datestr(cfg.change_date_2,'yyyy-mm-dd'));

if isfield(results,'seir')
    b = results.seir.best.beta;
    fprintf('\nSEIR fit:\n');
    fprintf('  beta_1 = %.4f\n', b(1));
    fprintf('  beta_2 = %.4f\n', b(2));
    fprintf('  beta_3 = %.4f\n', b(3));
    fprintf('  sigma  = %.4f (fixed)\n', cfg.sigma);
    fprintf('  gamma  = %.4f (fixed)\n', cfg.gamma);
    fprintf('  R_1 ~= %.3f\n', b(1)/cfg.gamma);
    fprintf('  R_2 ~= %.3f\n', b(2)/cfg.gamma);
    fprintf('  R_3 ~= %.3f\n', b(3)/cfg.gamma);
    fprintf('  E0 = %.1f, I0 = %.1f\n', results.seir.best.E0, results.seir.best.I0);
    fprintf('  weighted SSE = %.3e\n', results.seir.best.loss);
end

if isfield(results,'sir')
    b = results.sir.best.beta;
    fprintf('\nSIR baseline:\n');
    fprintf('  beta_1 = %.4f\n', b(1));
    fprintf('  beta_2 = %.4f\n', b(2));
    fprintf('  beta_3 = %.4f\n', b(3));
    fprintf('  gamma  = %.4f (fixed)\n', cfg.gamma);
    fprintf('  R_1 ~= %.3f\n', b(1)/cfg.gamma);
    fprintf('  R_2 ~= %.3f\n', b(2)/cfg.gamma);
    fprintf('  R_3 ~= %.3f\n', b(3)/cfg.gamma);
    fprintf('  I0 = %.1f\n', results.sir.best.I0);
    fprintf('  weighted SSE = %.3e\n', results.sir.best.loss);
end

fprintf('=========================================================\n');

end

%% =========================================================
function [data, used_demo] = load_case_data(cfg)
used_demo = false;

if isfile(cfg.data_file)
    T = readtable(cfg.data_file, 'TextType','string');
    names = lower(string(T.Properties.VariableNames));

    assert(all(ismember(["date","cumulative_cases"], names)), ...
        'CSV must contain columns: date,cumulative_cases');

    date = datetime(string(T{:, names=="date"}), 'InputFormat','yyyy-MM-dd');
    cumulative = double(T{:, names=="cumulative_cases"});

    keep = date >= cfg.fit_start & date <= cfg.fit_end;
    date = date(keep);
    cumulative = cumulative(keep);

    [date, idx] = sort(date);
    cumulative = cumulative(idx);

    data = finalize_data(date, cumulative, cfg);
else
    if ~cfg.use_demo_if_missing
        error('Data file not found: %s', cfg.data_file);
    end

    used_demo = true;
    date = (cfg.fit_start:cfg.fit_end)';

    % synthetic demo with 3 phases
    beta_demo = [0.95, 0.35, 0.10];
    y0 = [cfg.population - 260; 180; 80; 0];
    m = simulate_piecewise_seir(date, y0, beta_demo, cfg);
    true_cum = m.I + m.R - m.I(1) - m.R(1);

    noisy_daily = max([true_cum(1); diff(true_cum)] + 40*randn(numel(true_cum),1), 0);
    cumulative = round(cumsum(noisy_daily));

    data = finalize_data(date, cumulative, cfg);
end
end

function data = finalize_data(date, cumulative, cfg)
full_date = (date(1):date(end))';

% interpolate to daily if needed
full_cases = interp1(datenum(date), cumulative, datenum(full_date), 'pchip');
full_cases = max(full_cases, 0);
full_cases = cummax(round(full_cases));

% cumulative -> daily
daily_raw = [full_cases(1); diff(full_cases(:))];
daily_raw = max(round(daily_raw), 0);

% optional redistribution of reporting jump
if isfield(cfg,'adjust_reporting_jump') && cfg.adjust_reporting_jump
    daily_adj = redistribute_reporting_jump(full_date, daily_raw, cfg);
else
    daily_adj = daily_raw;
end

% rebuild cumulative from adjusted daily
full_cases_adj = cumsum(daily_adj);

% fitting weights
weight = linspace(0.7, 1.0, numel(full_date))'.^cfg.loss_weight_power;

if cfg.downweight_jump
    mask = full_date >= cfg.jump_start & full_date <= cfg.jump_end;
    weight(mask) = cfg.jump_weight;
end

data = struct();
data.date = full_date;
data.t = days(full_date - full_date(1));
data.cumulative = full_cases_adj(:);
data.daily = daily_adj(:);
data.daily_raw = daily_raw(:);
data.weight = weight(:);
end

function daily_adj = redistribute_reporting_jump(full_date, daily, cfg)
daily_adj = daily(:);

if ~cfg.adjust_reporting_jump
    return;
end

jump_mask = full_date >= cfg.redistribute_start & full_date <= cfg.redistribute_end;
jump_idx = find(jump_mask);

if isempty(jump_idx)
    return;
end

for ii = 1:numel(jump_idx)
    j = jump_idx(ii);

    % previous k days, excluding current day
    k = cfg.redistribute_days;
    s = max(1, j-k);
    hist_idx = s:(j-1);

    if isempty(hist_idx)
        continue;
    end

    baseline = round(mean(daily_adj(hist_idx)));
    excess = daily_adj(j) - baseline;

    if excess <= 0
        continue;
    end

    hist_vals = max(daily_adj(hist_idx), 0);
    if sum(hist_vals) <= 0
        w = ones(numel(hist_idx),1) / numel(hist_idx);
    else
        w = hist_vals / sum(hist_vals);
    end

    daily_adj(j) = baseline;
    daily_adj(hist_idx) = daily_adj(hist_idx) + excess * w;
end

daily_adj = max(round(daily_adj), 0);
end

%% ========================= SEIR =========================
function result = fit_piecewise_seir(data, cfg)
obj = @(p) seir_objective(p, data, cfg);

lb = [cfg.beta_bounds(1), cfg.beta_bounds(1), cfg.beta_bounds(1), ...
      cfg.E0_bounds(1), cfg.I0_bounds(1)];
ub = [cfg.beta_bounds(2), cfg.beta_bounds(2), cfg.beta_bounds(2), ...
      cfg.E0_bounds(2), cfg.I0_bounds(2)];

p0 = [0.90, 0.35, 0.10, 150, 80];

opts = optimset('Display','off','MaxIter',3e4,'MaxFunEvals',3e4);
[p_best, loss_best] = fminsearchbnd(obj, p0, lb, ub, opts);

pred = seir_prediction_from_params(p_best, data.date, cfg);

result = struct();
result.best.params = p_best;
result.best.beta   = p_best(1:3);
result.best.E0     = p_best(4);
result.best.I0     = p_best(5);
result.best.loss   = loss_best;
result.pred        = pred;
end

function loss = seir_objective(p, data, cfg)
beta = p(1:3);
E0 = p(4);
I0 = p(5);

if any(p <= 0)
    loss = inf; return;
end

S0 = cfg.population - E0 - I0;
if S0 <= 0
    loss = inf; return;
end

y0 = [S0; E0; I0; 0];
m = simulate_piecewise_seir(data.date, y0, beta, cfg);
pred_cum = m.I + m.R - m.I(1) - m.R(1);

resid = pred_cum - data.cumulative;
loss = sum(data.weight .* resid.^2);
end

function pred = seir_prediction_from_params(p, date, cfg)
beta = p(1:3);
E0 = p(4);
I0 = p(5);

S0 = cfg.population - E0 - I0;
y0 = [S0; E0; I0; 0];
m = simulate_piecewise_seir(date, y0, beta, cfg);

pred = struct();
pred.date = date;
pred.S = m.S;
pred.E = m.E;
pred.I = m.I;
pred.R = m.R;
pred.cumulative = m.I + m.R - m.I(1) - m.R(1);
pred.daily = [pred.cumulative(1); diff(pred.cumulative)];
end

function m = simulate_piecewise_seir(date_vec, y0, beta_vec, cfg)
[t_num, Y] = ode45(@(t,y) rhs_seir_piecewise(t, y, beta_vec, cfg, date_vec(1)), ...
    [0, days(date_vec(end) - date_vec(1))], y0);

tt = days(date_vec - date_vec(1));

S_interp = interp1(t_num, Y(:,1), tt, 'pchip');
E_interp = interp1(t_num, Y(:,2), tt, 'pchip');
I_interp = interp1(t_num, Y(:,3), tt, 'pchip');
R_interp = interp1(t_num, Y(:,4), tt, 'pchip');

m = struct( ...
    'S', S_interp(:), ...
    'E', E_interp(:), ...
    'I', I_interp(:), ...
    'R', R_interp(:) ...
);
end

function dydt = rhs_seir_piecewise(t, y, beta_vec, cfg, t0)
S = max(y(1),0);
E = max(y(2),0);
I = max(y(3),0);
R = max(y(4),0);
N = max(S+E+I+R, 1);

current_date = t0 + days(t);

if current_date < cfg.change_date_1
    beta = beta_vec(1);
elseif current_date < cfg.change_date_2
    beta = beta_vec(2);
else
    beta = beta_vec(3);
end

dS = -beta * S * I / N;
dE =  beta * S * I / N - cfg.sigma * E;
dI =  cfg.sigma * E - cfg.gamma * I;
dR =  cfg.gamma * I;

dydt = [dS; dE; dI; dR];
end

%% ========================= SIR =========================
function result = fit_piecewise_sir(data, cfg)
obj = @(p) sir_objective(p, data, cfg);

lb = [cfg.beta_bounds(1), cfg.beta_bounds(1), cfg.beta_bounds(1), cfg.I0_bounds(1)];
ub = [cfg.beta_bounds(2), cfg.beta_bounds(2), cfg.beta_bounds(2), cfg.I0_bounds(2)];

p0 = [0.90, 0.35, 0.10, 60];

opts = optimset('Display','off','MaxIter',3e4,'MaxFunEvals',3e4);
[p_best, loss_best] = fminsearchbnd(obj, p0, lb, ub, opts);

pred = sir_prediction_from_params(p_best, data.date, cfg);

result = struct();
result.best.params = p_best;
result.best.beta   = p_best(1:3);
result.best.I0     = p_best(4);
result.best.loss   = loss_best;
result.pred        = pred;
end

function loss = sir_objective(p, data, cfg)
beta = p(1:3);
I0 = p(4);

if any(p <= 0)
    loss = inf; return;
end

S0 = cfg.population - I0;
if S0 <= 0
    loss = inf; return;
end

y0 = [S0; I0; 0];
m = simulate_piecewise_sir(data.date, y0, beta, cfg);
pred_cum = m.I + m.R - m.I(1) - m.R(1);

resid = pred_cum - data.cumulative;
loss = sum(data.weight .* resid.^2);
end

function pred = sir_prediction_from_params(p, date, cfg)
beta = p(1:3);
I0 = p(4);

S0 = cfg.population - I0;
y0 = [S0; I0; 0];
m = simulate_piecewise_sir(date, y0, beta, cfg);

pred = struct();
pred.date = date;
pred.S = m.S;
pred.I = m.I;
pred.R = m.R;
pred.cumulative = m.I + m.R - m.I(1) - m.R(1);
pred.daily = [pred.cumulative(1); diff(pred.cumulative)];
end

function m = simulate_piecewise_sir(date_vec, y0, beta_vec, cfg)
[t_num, Y] = ode45(@(t,y) rhs_sir_piecewise(t, y, beta_vec, cfg, date_vec(1)), ...
    [0, days(date_vec(end) - date_vec(1))], y0);

tt = days(date_vec - date_vec(1));

S_interp = interp1(t_num, Y(:,1), tt, 'pchip');
I_interp = interp1(t_num, Y(:,2), tt, 'pchip');
R_interp = interp1(t_num, Y(:,3), tt, 'pchip');

m = struct( ...
    'S', S_interp(:), ...
    'I', I_interp(:), ...
    'R', R_interp(:) ...
);
end

function dydt = rhs_sir_piecewise(t, y, beta_vec, cfg, t0)
S = max(y(1),0);
I = max(y(2),0);
R = max(y(3),0);
N = max(S+I+R, 1);

current_date = t0 + days(t);

if current_date < cfg.change_date_1
    beta = beta_vec(1);
elseif current_date < cfg.change_date_2
    beta = beta_vec(2);
else
    beta = beta_vec(3);
end

dS = -beta * S * I / N;
dI =  beta * S * I / N - cfg.gamma * I;
dR =  cfg.gamma * I;

dydt = [dS; dI; dR];
end

%% ========================= FIGURES =========================
function make_summary_figure(data, results, cfg, used_demo)
figure('Color','w','Position',[80 80 1460 860]);
tl = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
title(tl, sprintf('%s: three-phase epidemic-model fit', cfg.region_name), ...
    'FontWeight','bold','FontSize',18);

c_data = [0.10 0.10 0.10];
c_raw  = [0.88 0.88 0.88];
c_seir = [0.84 0.20 0.19];
c_sir  = [0.20 0.42 0.85];
c_bar  = [0.78 0.85 0.96];

% 1) cumulative
nexttile;
hold on; box on; grid on;

plot(data.date, data.cumulative, 'o', 'Color', c_data, ...
    'MarkerFaceColor', c_data, 'MarkerSize', 4, ...
    'DisplayName', 'Adjusted cumulative');

if isfield(results,'seir')
    plot(data.date, results.seir.pred.cumulative, '-', ...
        'LineWidth', 2.5, 'Color', c_seir, 'DisplayName', 'Three-phase SEIR');
end
if isfield(results,'sir')
    plot(data.date, results.sir.pred.cumulative, '--', ...
        'LineWidth', 2.5, 'Color', c_sir, 'DisplayName', 'Three-phase SIR');
end

xline(cfg.change_date_1, ':', '2020-01-23', ...
    'LineWidth', 1.6, 'HandleVisibility','off');
xline(cfg.change_date_2, ':', '2020-02-12', ...
    'LineWidth', 1.6, 'HandleVisibility','off');

title('Cumulative cases fit');
ylabel('Cumulative confirmed cases');
legend('Location','northwest');
xtickformat('yyyy-MM-dd')

% 2) daily
nexttile;
hold on; box on; grid on;

if isfield(data,'daily_raw')
    bar(data.date, data.daily_raw, 1.0, ...
        'FaceColor', c_raw, 'EdgeColor','none', ...
        'DisplayName', 'Raw reported daily');
end

bar(data.date, data.daily, 0.72, ...
    'FaceColor', c_bar, 'EdgeColor','none', ...
    'DisplayName', 'Adjusted daily');

if isfield(results,'seir')
    plot(data.date, smoothdata(results.seir.pred.daily, 'gaussian', 5), '-', ...
        'LineWidth', 2.5, 'Color', c_seir, 'DisplayName', 'SEIR daily');
end
if isfield(results,'sir')
    plot(data.date, smoothdata(results.sir.pred.daily, 'gaussian', 5), '--', ...
        'LineWidth', 2.5, 'Color', c_sir, 'DisplayName', 'SIR daily');
end

xline(cfg.change_date_1, ':', 'Phase 1->2', ...
    'LineWidth', 1.6, 'HandleVisibility','off');
xline(cfg.change_date_2, ':', 'Phase 2->3', ...
    'LineWidth', 1.6, 'HandleVisibility','off');

title('Daily reported vs adjusted/model-implied daily cases');
ylabel('Daily cases');
legend('Location','northwest');
xtickformat('yyyy-MM-dd')

% 3) residuals
nexttile;
hold on; box on; grid on;

if isfield(results,'seir')
    r = (results.seir.pred.cumulative - data.cumulative).*sqrt(data.weight);
    plot(data.date, r, '-', 'LineWidth', 1.8, 'Color', c_seir, ...
        'DisplayName', 'SEIR weighted residual');
end
if isfield(results,'sir')
    r = (results.sir.pred.cumulative - data.cumulative).*sqrt(data.weight);
    plot(data.date, r, '--', 'LineWidth', 1.8, 'Color', c_sir, ...
        'DisplayName', 'SIR weighted residual');
end

yline(0,'k-','HandleVisibility','off');
xline(cfg.change_date_1, ':', 'HandleVisibility','off');
xline(cfg.change_date_2, ':', 'HandleVisibility','off');

title('Residuals');
ylabel('Weighted residual');
legend('Location','best');
xtickformat('yyyy-MM-dd')

% 4) text panel
nexttile;
axis off;

text(0.02,0.95,sprintf('Region: %s', cfg.region_name), ...
    'FontSize',15,'FontWeight','bold');
text(0.02,0.87,sprintf('Window: %s to %s', ...
    datestr(data.date(1),'yyyy-mm-dd'), datestr(data.date(end),'yyyy-mm-dd')), ...
    'FontSize',12);
text(0.02,0.80,sprintf('Change date 1: %s', datestr(cfg.change_date_1,'yyyy-mm-dd')), ...
    'FontSize',12);
text(0.02,0.73,sprintf('Change date 2: %s', datestr(cfg.change_date_2,'yyyy-mm-dd')), ...
    'FontSize',12);
text(0.02,0.66,sprintf('Population N = %.2e', cfg.population), ...
    'FontSize',12);
text(0.02,0.59,sprintf('sigma = %.3f  (latent ~ %.1f d)', cfg.sigma, 1/cfg.sigma), ...
    'FontSize',12);
text(0.02,0.52,sprintf('gamma = %.3f  (infectious ~ %.1f d)', cfg.gamma, 1/cfg.gamma), ...
    'FontSize',12);

if cfg.adjust_reporting_jump
    text(0.02,0.45,sprintf('Reporting adjustment: %s (%d d window)', ...
        cfg.adjust_method, cfg.redistribute_days), 'FontSize',12);
end

if isfield(results,'seir')
    b = results.seir.best.beta;
    txt = {
        'SEIR fit:'
        sprintf('  beta_1 = %.3f', b(1))
        sprintf('  beta_2 = %.3f', b(2))
        sprintf('  beta_3 = %.3f', b(3))
        sprintf('  R_1 ~= %.2f', b(1)/cfg.gamma)
        sprintf('  R_2 ~= %.2f', b(2)/cfg.gamma)
        sprintf('  R_3 ~= %.2f', b(3)/cfg.gamma)
        sprintf('  E0 = %.0f, I0 = %.0f', results.seir.best.E0, results.seir.best.I0)
        sprintf('  weighted SSE = %.3e', results.seir.best.loss)
        };
    text(0.02,0.37,txt,'FontSize',12,'Color',c_seir,'VerticalAlignment','top');
end

if isfield(results,'sir')
    b = results.sir.best.beta;
    txt = {
        'SIR baseline:'
        sprintf('  beta_1 = %.3f', b(1))
        sprintf('  beta_2 = %.3f', b(2))
        sprintf('  beta_3 = %.3f', b(3))
        sprintf('  R_1 ~= %.2f', b(1)/cfg.gamma)
        sprintf('  R_2 ~= %.2f', b(2)/cfg.gamma)
        sprintf('  R_3 ~= %.2f', b(3)/cfg.gamma)
        sprintf('  I0 = %.0f', results.sir.best.I0)
        sprintf('  weighted SSE = %.3e', results.sir.best.loss)
        };
    text(0.55,0.37,txt,'FontSize',12,'Color',c_sir,'VerticalAlignment','top');
end

if used_demo
    text(0.02,0.03,'Running on synthetic demo data because CSV was not found.', ...
        'FontSize',11,'Color',[0.8 0.2 0.2],'FontWeight','bold');
end
end

function make_compartment_figure(results, cfg)
if ~isfield(results,'seir')
    return;
end

pred = results.seir.pred;

figure('Color','w','Position',[120 120 1380 760]);
tl = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
title(tl, sprintf('%s: fitted three-phase SEIR compartments', cfg.region_name), ...
    'FontWeight','bold','FontSize',18);

cS = [0.18 0.55 0.34];
cE = [0.93 0.69 0.13];
cI = [0.82 0.24 0.18];
cR = [0.29 0.52 0.86];

nexttile([2 1]);
hold on; box on; grid on;
plot(pred.date, pred.S, '-', 'LineWidth', 2.4, 'Color', cS, 'DisplayName', 'S');
plot(pred.date, pred.E, '-', 'LineWidth', 2.4, 'Color', cE, 'DisplayName', 'E');
plot(pred.date, pred.I, '-', 'LineWidth', 2.6, 'Color', cI, 'DisplayName', 'I');
plot(pred.date, pred.R, '-', 'LineWidth', 2.4, 'Color', cR, 'DisplayName', 'R');
xline(cfg.change_date_1, ':', '2020-01-23', ...
    'LineWidth', 1.6, 'HandleVisibility','off');
xline(cfg.change_date_2, ':', '2020-02-12', ...
    'LineWidth', 1.6, 'HandleVisibility','off');
title('Fitted SEIR compartments');
ylabel('People');
legend('Location','eastoutside');
xtickformat('yyyy-MM-dd')

nexttile;
hold on; box on; grid on;
plot(pred.date, pred.I ./ cfg.population * 100, '-', 'LineWidth', 2.6, 'Color', cI);
xline(cfg.change_date_1, ':', 'HandleVisibility','off');
xline(cfg.change_date_2, ':', 'HandleVisibility','off');
title('Infectious fraction');
ylabel('Percent of population (%)');
xtickformat('yyyy-MM-dd')

nexttile;
hold on; box on; grid on;
plot(pred.date, pred.E ./ max(pred.I,1), '-', ...
    'LineWidth', 2.2, 'Color', [0.45 0.38 0.70]);
xline(cfg.change_date_1, ':', 'HandleVisibility','off');
xline(cfg.change_date_2, ':', 'HandleVisibility','off');
title('Exposure-to-infectious ratio');
ylabel('E / I');
xtickformat('yyyy-MM-dd')
end

function make_counterfactual_figure(data, results, cfg)
if ~isfield(results,'seir')
    return;
end

base = results.seir.best.params;
beta = base(1:3);
E0 = base(4);
I0 = base(5);

S0 = cfg.population - E0 - I0;
y0 = [S0; E0; I0; 0];

figure('Color','w','Position',[150 150 1200 700]);
hold on; box on; grid on;

palette = [
    0.20 0.60 0.40
    0.85 0.20 0.18
    0.25 0.40 0.85
    ];

gap_days = days(cfg.change_date_2 - cfg.change_date_1);

for k = 1:numel(cfg.counterfactual_shift_days)
    shift = cfg.counterfactual_shift_days(k);
    cfg2 = cfg;
    cfg2.change_date_1 = cfg.change_date_1 + days(shift);
    cfg2.change_date_2 = cfg2.change_date_1 + days(gap_days);

    sim = simulate_piecewise_seir(data.date, y0, beta, cfg2);
    cum = sim.I + sim.R - sim.I(1) - sim.R(1);
    daily = [cum(1); diff(cum)];

    plot(data.date, smoothdata(daily, 'gaussian', 5), '-', ...
        'LineWidth', 2.6, ...
        'Color', palette(k,:), ...
        'DisplayName', sprintf('Phase-1 shift %+d d', shift));
end

bar(data.date, data.daily, 1.0, 'FaceColor', [0.88 0.90 0.95], ...
    'EdgeColor','none', 'DisplayName', 'Adjusted daily');
uistack(findobj(gca,'Type','Bar'),'bottom');

xline(cfg.change_date_1, ':', 'Actual phase-1 change', ...
    'LineWidth', 1.6, 'HandleVisibility','off');
xline(cfg.change_date_2, ':', 'Actual phase-2 change', ...
    'LineWidth', 1.6, 'HandleVisibility','off');

title('Counterfactual timing comparison (three-phase SEIR)');
ylabel('Daily cases');
legend('Location','northwest');
xtickformat('yyyy-MM-dd')
end

%% ========================= BOUNDED OPTIMIZER =========================
function [x,fval] = fminsearchbnd(fun,x0,LB,UB,options)
x0u = xtransform(x0,LB,UB);
obj = @(xu) fun(invtransform(xu,LB,UB));
[xu,fval] = fminsearch(obj,x0u,options);
x = invtransform(xu,LB,UB);
end

function xu = xtransform(x,LB,UB)
xu = zeros(size(x));
for i = 1:numel(x)
    if isfinite(LB(i)) && isfinite(UB(i))
        z = (x(i)-LB(i)) / (UB(i)-LB(i));
        z = min(max(z,1e-8),1-1e-8);
        xu(i) = log(z/(1-z));
    elseif isfinite(LB(i)) && ~isfinite(UB(i))
        xu(i) = log(x(i)-LB(i));
    elseif ~isfinite(LB(i)) && isfinite(UB(i))
        xu(i) = log(UB(i)-x(i));
    else
        xu(i) = x(i);
    end
end
end

function x = invtransform(xu,LB,UB)
x = zeros(size(xu));
for i = 1:numel(xu)
    if isfinite(LB(i)) && isfinite(UB(i))
        z = 1/(1+exp(-xu(i)));
        x(i) = LB(i) + (UB(i)-LB(i))*z;
    elseif isfinite(LB(i)) && ~isfinite(UB(i))
        x(i) = LB(i) + exp(xu(i));
    elseif ~isfinite(LB(i)) && isfinite(UB(i))
        x(i) = UB(i) - exp(xu(i));
    else
        x(i) = xu(i);
    end
end
end
