function fit_three_phase_seir_teacher_extensions1()
% Only keep the two requested improvements:
% 1) sensitivity analysis for sigma and gamma
% 2) SEIR extension with partially infectious exposed individuals

clc; close all;

%% CONFIG
cfg = struct();

cfg.data_file = 'wuhan_first_wave_template.csv';
cfg.use_demo_if_missing = false;

cfg.region_name = 'Wuhan first wave';
cfg.population  = 11e6;

cfg.fit_start = datetime(2020,1,16);
cfg.fit_end   = datetime(2020,3,1);

cfg.change_date_1 = datetime(2020,1,23);
cfg.change_date_2 = datetime(2020,2,12);

cfg.sigma = 1/5.2;
cfg.gamma = 1/7.0;

cfg.beta_bounds = [0.05, 2.50];
cfg.E0_bounds   = [1, 2e4];
cfg.I0_bounds   = [1, 2e4];

cfg.loss_weight_power = 0.35;
cfg.downweight_jump = true;
cfg.jump_start  = datetime(2020,2,12);
cfg.jump_end    = datetime(2020,2,14);
cfg.jump_weight = 0.40;

cfg.adjust_reporting_jump = true;
cfg.adjust_method = '7day';
cfg.redistribute_start = datetime(2020,2,12);
cfg.redistribute_end   = datetime(2020,2,14);
cfg.redistribute_days  = 7;

% teacher requested part 1
cfg.sensitivity_sigma = 1 ./ [4.5, 5.2, 6.0];
cfg.sensitivity_gamma = 1 ./ [6.0, 7.0, 8.0];

% teacher requested part 2
cfg.kappa_grid = [0.0, 0.25, 0.5];

cfg.output_dir = 'teacher_extension_outputs';

rng(7);

if ~isfolder(cfg.output_dir)
    mkdir(cfg.output_dir);
end

%% LOAD DATA
[data, used_demo] = load_case_data(cfg);
if used_demo
    error('This script expects the Wuhan CSV data to be present.');
end

%% BASELINE FIT
baseline = fit_piecewise_seir(data, cfg);

%% PART 1: sensitivity to sigma/gamma
sense = run_sigma_gamma_sensitivity(data, cfg);

%% PART 2: infectious exposed extension
ext = run_infectious_exposed_analysis(data, cfg);

%% EXPORT SMALL TABLES
write_sensitivity_table(sense, cfg);
write_kappa_table(ext, cfg);

%% FIGURES
fig1 = make_sensitivity_figure(sense, cfg);
fig2 = make_extension_figure(data, baseline, ext, cfg);

exportgraphics(fig1, fullfile(cfg.output_dir, 'sigma_gamma_sensitivity.png'), 'Resolution', 200);
exportgraphics(fig2, fullfile(cfg.output_dir, 'infectious_exposed_extension.png'), 'Resolution', 200);

%% CONSOLE SUMMARY
fprintf('\n================ Teacher requested extensions ================\n');
fprintf('Baseline beta = [%.4f, %.4f, %.4f]\n', baseline.best.beta(1), baseline.best.beta(2), baseline.best.beta(3));
fprintf('Baseline loss = %.3e\n', baseline.best.loss);

fprintf('\nSensitivity analysis:\n');
fprintf('beta_1 range = [%.4f, %.4f]\n', sense.beta1_range(1), sense.beta1_range(2));
fprintf('beta_2 range = [%.4f, %.4f]\n', sense.beta2_range(1), sense.beta2_range(2));
fprintf('beta_3 range = [%.4f, %.4f]\n', sense.beta3_range(1), sense.beta3_range(2));

fprintf('\nInfectious-exposed extension:\n');
for i = 1:numel(ext.kappa_grid)
    fprintf('kappa = %.2f, beta = [%.4f, %.4f, %.4f], loss = %.3e\n', ...
        ext.kappa_grid(i), ...
        ext.beta_mat(i,1), ext.beta_mat(i,2), ext.beta_mat(i,3), ...
        ext.loss_vec(i));
end
fprintf('Outputs saved in folder: %s\n', cfg.output_dir);
fprintf('=============================================================\n');
end

%% ========================= TOP-LEVEL ANALYSES =========================
function sense = run_sigma_gamma_sensitivity(data, cfg)
sigmas = cfg.sensitivity_sigma(:);
gammas = cfg.sensitivity_gamma(:);

ns = numel(sigmas);
ng = numel(gammas);

beta1 = zeros(ns, ng);
beta2 = zeros(ns, ng);
beta3 = zeros(ns, ng);
loss  = zeros(ns, ng);
E0    = zeros(ns, ng);
I0    = zeros(ns, ng);

for i = 1:ns
    p_seed = [0.90, 0.35, 0.10, 150, 80];
    for j = 1:ng
        cfg2 = cfg;
        cfg2.sigma = sigmas(i);
        cfg2.gamma = gammas(j);
        fit = fit_piecewise_seir(data, cfg2, p_seed, 4000);
        p_seed = fit.best.params;

        beta1(i,j) = fit.best.beta(1);
        beta2(i,j) = fit.best.beta(2);
        beta3(i,j) = fit.best.beta(3);
        loss(i,j)  = fit.best.loss;
        E0(i,j)    = fit.best.E0;
        I0(i,j)    = fit.best.I0;
    end
end

[~, idx_base_sigma] = min(abs(sigmas - cfg.sigma));
[~, idx_base_gamma] = min(abs(gammas - cfg.gamma));

sense = struct();
sense.sigmas = sigmas;
sense.gammas = gammas;
sense.beta1 = beta1;
sense.beta2 = beta2;
sense.beta3 = beta3;
sense.loss  = loss;
sense.E0    = E0;
sense.I0    = I0;
sense.base_idx_sigma = idx_base_sigma;
sense.base_idx_gamma = idx_base_gamma;
sense.base_beta = [beta1(idx_base_sigma, idx_base_gamma), ...
                   beta2(idx_base_sigma, idx_base_gamma), ...
                   beta3(idx_base_sigma, idx_base_gamma)];
sense.beta1_range = [min(beta1(:)), max(beta1(:))];
sense.beta2_range = [min(beta2(:)), max(beta2(:))];
sense.beta3_range = [min(beta3(:)), max(beta3(:))];
sense.loss_range  = [min(loss(:)), max(loss(:))];
end

function ext = run_infectious_exposed_analysis(data, cfg)
kappa_grid = cfg.kappa_grid(:);
n = numel(kappa_grid);

beta_mat = zeros(n, 3);
loss_vec = zeros(n, 1);
E0_vec = zeros(n, 1);
I0_vec = zeros(n, 1);

fits_cell = cell(n, 1);

for i = 1:n
    fit_i = fit_piecewise_seir_infectious_exposed( ...
        data, cfg, kappa_grid(i), [0.90, 0.35, 0.10, 150, 80], 4000);

    fits_cell{i} = fit_i;
    beta_mat(i,:) = fit_i.best.beta(:)';
    loss_vec(i) = fit_i.best.loss;
    E0_vec(i) = fit_i.best.E0;
    I0_vec(i) = fit_i.best.I0;
end

ext = struct();
ext.kappa_grid = kappa_grid;
ext.fits = fits_cell;
ext.beta_mat = beta_mat;
ext.loss_vec = loss_vec;
ext.E0_vec = E0_vec;
ext.I0_vec = I0_vec;
end

%% ========================= LOAD DATA =========================
function [data, used_demo] = load_case_data(cfg)
used_demo = false;

if isfile(cfg.data_file)
    T = readtable(cfg.data_file, 'TextType', 'string');
    names = lower(string(T.Properties.VariableNames));

    assert(all(ismember(["date","cumulative_cases"], names)), ...
        'CSV must contain columns: date,cumulative_cases');

    date = datetime(string(T{:, names=="date"}), 'InputFormat', 'yyyy-MM-dd');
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
    beta_demo = [0.95, 0.35, 0.10];
    y0 = [cfg.population - 260; 180; 80; 0];
    m = simulate_piecewise_seir(date, y0, beta_demo, cfg);
    true_cum = m.I + m.R - m.I(1) - m.R(1);

    noisy_daily = max([true_cum(1); diff(true_cum)] + 40 * randn(numel(true_cum),1), 0);
    cumulative = round(cumsum(noisy_daily));
    data = finalize_data(date, cumulative, cfg);
end
end

function data = finalize_data(date, cumulative, cfg)
full_date = (date(1):date(end))';

full_cases = interp1(datenum(date), cumulative, datenum(full_date), 'pchip');
full_cases = max(full_cases, 0);
full_cases = cummax(round(full_cases));

daily_raw = [full_cases(1); diff(full_cases(:))];
daily_raw = max(round(daily_raw), 0);

if isfield(cfg, 'adjust_reporting_jump') && cfg.adjust_reporting_jump
    daily_adj = redistribute_reporting_jump(full_date, daily_raw, cfg);
else
    daily_adj = daily_raw;
end

full_cases_adj = cumsum(daily_adj);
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

jump_mask = full_date >= cfg.redistribute_start & full_date <= cfg.redistribute_end;
jump_idx = find(jump_mask);

for ii = 1:numel(jump_idx)
    j = jump_idx(ii);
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
        w = ones(numel(hist_idx), 1) / numel(hist_idx);
    else
        w = hist_vals / sum(hist_vals);
    end

    daily_adj(j) = baseline;
    daily_adj(hist_idx) = daily_adj(hist_idx) + excess * w;
end

daily_adj = max(round(daily_adj), 0);
end

%% ========================= BASELINE SEIR =========================
function result = fit_piecewise_seir(data, cfg, p0, max_evals)
if nargin < 3
    p0 = [0.90, 0.35, 0.10, 150, 80];
end
if nargin < 4
    max_evals = 6000;
end

obj = @(p) seir_objective(p, data, cfg);

lb = [cfg.beta_bounds(1), cfg.beta_bounds(1), cfg.beta_bounds(1), ...
      cfg.E0_bounds(1), cfg.I0_bounds(1)];
ub = [cfg.beta_bounds(2), cfg.beta_bounds(2), cfg.beta_bounds(2), ...
      cfg.E0_bounds(2), cfg.I0_bounds(2)];

opts = optimset('Display', 'off', 'MaxIter', max_evals, 'MaxFunEvals', max_evals);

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
    loss = inf;
    return;
end

S0 = cfg.population - E0 - I0;
if S0 <= 0
    loss = inf;
    return;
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

m = struct();
m.S = interp1(t_num, Y(:,1), tt, 'pchip');
m.E = interp1(t_num, Y(:,2), tt, 'pchip');
m.I = interp1(t_num, Y(:,3), tt, 'pchip');
m.R = interp1(t_num, Y(:,4), tt, 'pchip');

m.S = m.S(:);
m.E = m.E(:);
m.I = m.I(:);
m.R = m.R(:);
end

function dydt = rhs_seir_piecewise(t, y, beta_vec, cfg, t0)
S = max(y(1), 0);
E = max(y(2), 0);
I = max(y(3), 0);
R = max(y(4), 0);
N = max(S + E + I + R, 1);

current_date = t0 + days(t);
beta = select_phase_beta(current_date, beta_vec, cfg);

dS = -beta * S * I / N;
dE =  beta * S * I / N - cfg.sigma * E;
dI =  cfg.sigma * E - cfg.gamma * I;
dR =  cfg.gamma * I;

dydt = [dS; dE; dI; dR];
end

%% ========================= INFECTIOUS EXPOSED SEIR =========================
function result = fit_piecewise_seir_infectious_exposed(data, cfg, kappa, p0, max_evals)
if nargin < 4
    p0 = [0.85, 0.30, 0.08, 220, 90];
end
if nargin < 5
    max_evals = 6000;
end

obj = @(p) seir_ie_objective(p, data, cfg, kappa);

lb = [cfg.beta_bounds(1), cfg.beta_bounds(1), cfg.beta_bounds(1), ...
      cfg.E0_bounds(1), cfg.I0_bounds(1)];
ub = [cfg.beta_bounds(2), cfg.beta_bounds(2), cfg.beta_bounds(2), ...
      cfg.E0_bounds(2), cfg.I0_bounds(2)];

opts = optimset('Display', 'off', 'MaxIter', max_evals, 'MaxFunEvals', max_evals);

[p_best, loss_best] = fminsearchbnd(obj, p0, lb, ub, opts);
pred = seir_ie_prediction_from_params(p_best, data.date, cfg, kappa);

result = struct();
result.best.params = p_best;
result.best.beta   = p_best(1:3);
result.best.E0     = p_best(4);
result.best.I0     = p_best(5);
result.best.loss   = loss_best;
result.best.kappa  = kappa;
result.pred        = pred;
end

function loss = seir_ie_objective(p, data, cfg, kappa)
beta = p(1:3);
E0 = p(4);
I0 = p(5);

if any(p <= 0)
    loss = inf;
    return;
end

S0 = cfg.population - E0 - I0;
if S0 <= 0
    loss = inf;
    return;
end

y0 = [S0; E0; I0; 0];
m = simulate_piecewise_seir_infectious_exposed(data.date, y0, beta, cfg, kappa);
pred_cum = m.I + m.R - m.I(1) - m.R(1);

resid = pred_cum - data.cumulative;
loss = sum(data.weight .* resid.^2);
end

function pred = seir_ie_prediction_from_params(p, date, cfg, kappa)
beta = p(1:3);
E0 = p(4);
I0 = p(5);

S0 = cfg.population - E0 - I0;
y0 = [S0; E0; I0; 0];
m = simulate_piecewise_seir_infectious_exposed(date, y0, beta, cfg, kappa);

pred = struct();
pred.date = date;
pred.S = m.S;
pred.E = m.E;
pred.I = m.I;
pred.R = m.R;
pred.cumulative = m.I + m.R - m.I(1) - m.R(1);
pred.daily = [pred.cumulative(1); diff(pred.cumulative)];
pred.lambda_I = m.lambda_I;
pred.lambda_E = m.lambda_E;
end

function m = simulate_piecewise_seir_infectious_exposed(date_vec, y0, beta_vec, cfg, kappa)
[t_num, Y] = ode45(@(t,y) rhs_seir_ie_piecewise(t, y, beta_vec, cfg, date_vec(1), kappa), ...
    [0, days(date_vec(end) - date_vec(1))], y0);

tt = days(date_vec - date_vec(1));

S = interp1(t_num, Y(:,1), tt, 'pchip');
E = interp1(t_num, Y(:,2), tt, 'pchip');
I = interp1(t_num, Y(:,3), tt, 'pchip');
R = interp1(t_num, Y(:,4), tt, 'pchip');

S = S(:);
E = E(:);
I = I(:);
R = R(:);

lambda_I = zeros(numel(tt), 1);
lambda_E = zeros(numel(tt), 1);

for ii = 1:numel(tt)
    current_date = date_vec(1) + days(tt(ii));
    beta = select_phase_beta(current_date, beta_vec, cfg);
    N = max(S(ii) + E(ii) + I(ii) + R(ii), 1);
    lambda_I(ii) = beta * S(ii) * I(ii) / N;
    lambda_E(ii) = beta * S(ii) * kappa * E(ii) / N;
end

m = struct();
m.S = S;
m.E = E;
m.I = I;
m.R = R;
m.lambda_I = lambda_I;
m.lambda_E = lambda_E;
end

function dydt = rhs_seir_ie_piecewise(t, y, beta_vec, cfg, t0, kappa)
S = max(y(1), 0);
E = max(y(2), 0);
I = max(y(3), 0);
R = max(y(4), 0);
N = max(S + E + I + R, 1);

current_date = t0 + days(t);
beta = select_phase_beta(current_date, beta_vec, cfg);
infectious_pressure = I + kappa * E;

dS = -beta * S * infectious_pressure / N;
dE =  beta * S * infectious_pressure / N - cfg.sigma * E;
dI =  cfg.sigma * E - cfg.gamma * I;
dR =  cfg.gamma * I;

dydt = [dS; dE; dI; dR];
end

function beta = select_phase_beta(current_date, beta_vec, cfg)
if current_date < cfg.change_date_1
    beta = beta_vec(1);
elseif current_date < cfg.change_date_2
    beta = beta_vec(2);
else
    beta = beta_vec(3);
end
end

%% ========================= EXPORTS =========================
function write_sensitivity_table(sense, cfg)
sigmas = sense.sigmas;
gammas = sense.gammas;

[S, G] = ndgrid(sigmas, gammas);
latent_days = 1 ./ S;
infectious_days = 1 ./ G;

T = table();
T.latent_days = latent_days(:);
T.infectious_days = infectious_days(:);
T.sigma = S(:);
T.gamma = G(:);
T.beta_1 = sense.beta1(:);
T.beta_2 = sense.beta2(:);
T.beta_3 = sense.beta3(:);
T.loss = sense.loss(:);
T.E0 = sense.E0(:);
T.I0 = sense.I0(:);

writetable(T, fullfile(cfg.output_dir, 'sigma_gamma_sensitivity.csv'));
end

function write_kappa_table(ext, cfg)
T = table();
T.kappa_E = ext.kappa_grid(:);
T.beta_1 = ext.beta_mat(:,1);
T.beta_2 = ext.beta_mat(:,2);
T.beta_3 = ext.beta_mat(:,3);
T.loss = ext.loss_vec(:);
T.E0 = ext.E0_vec(:);
T.I0 = ext.I0_vec(:);

writetable(T, fullfile(cfg.output_dir, 'infectious_exposed_kappa_scan.csv'));
end

function fig = make_sensitivity_figure(sense, cfg)
fig = figure('Color', 'w', 'Position', [80 80 1300 860]);
tl = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%s: sensitivity to fixed \\sigma and \\gamma', cfg.region_name), ...
    'FontWeight', 'bold', 'FontSize', 18);

latent_labels = compose('%.1f', 1 ./ sense.sigmas);
infectious_labels = compose('%.1f', 1 ./ sense.gammas);

nexttile;
draw_heatmap(sense.beta1, 'Fitted \beta_1', latent_labels, infectious_labels);

nexttile;
draw_heatmap(sense.beta2, 'Fitted \beta_2', latent_labels, infectious_labels);

nexttile;
draw_heatmap(sense.beta3, 'Fitted \beta_3', latent_labels, infectious_labels);

nexttile;
draw_heatmap(log10(sense.loss), 'log_{10}(weighted SSE)', latent_labels, infectious_labels);
end

function draw_heatmap(M, ttl, ylabels, xlabels)
imagesc(M);
axis tight;
set(gca, 'YDir', 'normal', ...
    'XTick', 1:numel(xlabels), 'XTickLabel', xlabels, ...
    'YTick', 1:numel(ylabels), 'YTickLabel', ylabels, ...
    'FontSize', 11);
colorbar;
grid on;
title(ttl);
xlabel('Infectious period 1/\gamma (days)');
ylabel('Latent period 1/\sigma (days)');

for i = 1:size(M,1)
    for j = 1:size(M,2)
        text(j, i, sprintf('%.3f', M(i,j)), ...
            'HorizontalAlignment', 'center', ...
            'FontWeight', 'bold', ...
            'Color', choose_text_color(M(i,j), M(:)));
    end
end
end

function c = choose_text_color(v, allv)
mid = mean([min(allv), max(allv)]);
if v > mid
    c = [1 1 1];
else
    c = [0 0 0];
end
end

function fig = make_extension_figure(data, baseline, ext, cfg)
fig = figure('Color', 'w', 'Position', [100 80 1400 900]);
tl = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%s: infectious-exposed model extension', cfg.region_name), ...
    'FontWeight', 'bold', 'FontSize', 18);

c_data = [0.10 0.10 0.10];
c_base = [0.84 0.20 0.19];
c_ext = [0.12 0.48 0.68];

main_idx = min(2, numel(ext.kappa_grid));
main_fit = ext.fits{main_idx};
main_kappa = ext.kappa_grid(main_idx);

nexttile;
hold on; box on; grid on;
plot(data.date, data.cumulative, 'o', 'Color', c_data, ...
    'MarkerFaceColor', c_data, 'MarkerSize', 4, 'DisplayName', 'Adjusted data');
plot(data.date, baseline.pred.cumulative, '-', 'LineWidth', 2.6, ...
    'Color', c_base, 'DisplayName', 'Baseline SEIR');
plot(data.date, main_fit.pred.cumulative, '--', 'LineWidth', 2.6, ...
    'Color', c_ext, 'DisplayName', sprintf('SEIR with infectious E (\\kappa_E=%.2f)', main_kappa));
add_phase_lines(cfg);
title('Cumulative fit');
ylabel('Cumulative confirmed cases');
legend('Location', 'northwest');
xtickformat('yyyy-MM-dd');

nexttile;
hold on; box on; grid on;
bar(data.date, data.daily, 0.75, 'FaceColor', [0.85 0.89 0.95], ...
    'EdgeColor', 'none', 'DisplayName', 'Adjusted daily');
plot(data.date, smoothdata(baseline.pred.daily, 'gaussian', 5), '-', ...
    'LineWidth', 2.6, 'Color', c_base, 'DisplayName', 'Baseline SEIR');
plot(data.date, smoothdata(main_fit.pred.daily, 'gaussian', 5), '--', ...
    'LineWidth', 2.6, 'Color', c_ext, ...
    'DisplayName', sprintf('Infectious E (\\kappa_E=%.2f)', main_kappa));
add_phase_lines(cfg);
title('Daily fit');
ylabel('Daily cases');
legend('Location', 'northwest');
xtickformat('yyyy-MM-dd');

nexttile;
hold on; box on; grid on;
plot(ext.kappa_grid, ext.beta_mat(:,1), '-o', 'LineWidth', 2.0, 'MarkerSize', 7, ...
    'DisplayName', '\beta_1');
plot(ext.kappa_grid, ext.beta_mat(:,2), '-s', 'LineWidth', 2.0, 'MarkerSize', 7, ...
    'DisplayName', '\beta_2');
plot(ext.kappa_grid, ext.beta_mat(:,3), '-d', 'LineWidth', 2.0, 'MarkerSize', 7, ...
    'DisplayName', '\beta_3');
title('How fitted transmission rates change with \kappa_E');
xlabel('Relative infectiousness of exposed compartment \kappa_E');
ylabel('Fitted \beta');
legend('Location', 'best');

nexttile;
hold on; box on; grid on;
area(data.date, [main_fit.pred.lambda_E, main_fit.pred.lambda_I], 'LineStyle', 'none');
colormap(gca, [0.93 0.69 0.13; 0.82 0.24 0.18]);
add_phase_lines(cfg);
title(sprintf('Transmission pressure in extension model (\\kappa_E=%.2f)', main_kappa));
ylabel('New-exposure flow');
legend({'From E', 'From I'}, 'Location', 'northwest');
xtickformat('yyyy-MM-dd');
end

function add_phase_lines(cfg)
xline(cfg.change_date_1, ':', '2020-01-23', 'LineWidth', 1.4, 'HandleVisibility', 'off');
xline(cfg.change_date_2, ':', '2020-02-12', 'LineWidth', 1.4, 'HandleVisibility', 'off');
end

%% ========================= BOUNDED OPTIMIZER =========================
function [x, fval] = fminsearchbnd(fun, x0, LB, UB, options)
x0u = xtransform(x0, LB, UB);
obj = @(xu) fun(invtransform(xu, LB, UB));
[xu, fval] = fminsearch(obj, x0u, options);
x = invtransform(xu, LB, UB);
end

function xu = xtransform(x, LB, UB)
xu = zeros(size(x));
for i = 1:numel(x)
    if isfinite(LB(i)) && isfinite(UB(i))
        z = (x(i) - LB(i)) / (UB(i) - LB(i));
        z = min(max(z, 1e-8), 1 - 1e-8);
        xu(i) = log(z / (1 - z));
    elseif isfinite(LB(i)) && ~isfinite(UB(i))
        xu(i) = log(x(i) - LB(i));
    elseif ~isfinite(LB(i)) && isfinite(UB(i))
        xu(i) = log(UB(i) - x(i));
    else
        xu(i) = x(i);
    end
end
end

function x = invtransform(xu, LB, UB)
x = zeros(size(xu));
for i = 1:numel(xu)
    if isfinite(LB(i)) && isfinite(UB(i))
        z = 1 / (1 + exp(-xu(i)));
        x(i) = LB(i) + (UB(i) - LB(i)) * z;
    elseif isfinite(LB(i)) && ~isfinite(UB(i))
        x(i) = LB(i) + exp(xu(i));
    elseif ~isfinite(LB(i)) && isfinite(UB(i))
        x(i) = UB(i) - exp(xu(i));
    else
        x(i) = xu(i);
    end
end
end
