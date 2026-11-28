%% ================================================================
%  N-body Solar System (Symplectic Euler) + Kepler Law Checks (1/2/3)
%
%  - Uses JPL Horizons initial states (heliocentric, Ecliptic J2000)
%  - Simulates Sun + 5 planets with N-body gravity
%  - Stores history and verifies:
%       Kepler-1: orbit is (approximately) an ellipse
%                (ordinary least squares via normal equations: A'Ac=A'y)
%       Kepler-2: areal velocity dA/dt ~ constant
%       Kepler-3: P^2/a^3 ~ constant (compare obs vs two-body prediction)
%       Extra plot: mean orbital radius R_mean vs period T (one point/planet)
%
%  Notes:
%  - Kepler checks are done on each planet relative to the Sun:
%       r_rel(t) = r_planet(t) - r_sun(t)
%       v_rel(t) = v_planet(t) - v_sun(t)
%  - To fit the ellipse in Kepler-1:
%       (1) find best-fit orbital plane via SVD
%       (2) project onto 2D plane coordinates (x,y)
%       (3) fit conic with normal equations:
%            A x^2 + B x y + C y^2 + D x + E y = 1
%          where y (rhs) is an all-ones vector
%       This method does NOT enforce ellipse constraints; we warn if 4AC-B^2<=0.
%% ================================================================

clear; close all; clc

%% ===================== Physical constants =======================
G  = 6.6743e-11;        % m^3/(kg*s^2)
AU = 1.495978707e11;    % m
year_sec = 365.256 * 24 * 3600;  % s

%% ===================== Bodies ===================================
names = {'Sun','Mercury','Venus','Earth','Mars','Jupiter'};
N = numel(names);

% masses (kg)
m = [ ...
    1.989e30;       % Sun
    3.302e25;       % Mercury
    4.8685e26;      % Venus
    5.9724e26;      % Earth
    6.4171e25;      % Mars
    1.89819e29      % Jupiter
];

%% ===================== Initial states (JPL Horizons) =============
% epoch: 2026-02-03 00:00:00 TDB
% units: km, km/s  -> converted to SI below

r0_km = zeros(N,3);
v0_kms = zeros(N,3);

% Sun (defined as origin here)
r0_km(1,:)  = [0, 0, 0];
v0_kms(1,:) = [0, 0, 0];

% Mercury
r0_km(2,:)  = [ 5.385730929349359E+07, -1.249993125464716E+07, -5.961207526085580E+06 ];
v0_kms(2,:) = [ 1.567392633161905E+00,  4.963399983065163E+01,  3.912470308181000E+00 ];

% Venus
r0_km(3,:)  = [ 9.341236985997897E+07, -5.565211505385668E+07, -6.154429471812300E+06 ];
v0_kms(3,:) = [ 1.771412254893109E+01,  2.994239664392398E+01, -6.107334940916260E-01 ];

% Earth
r0_km(4,:)  = [ -1.020350137029955E+08,  1.064310387579356E+08, -5.889393393471837E+03 ];
v0_kms(4,:) = [ -2.197973178115945E+01, -2.071653921020343E+01,  2.487989711647209E-03 ];

% Mars
r0_km(5,:)  = [ 1.164828342774119E+08, -1.738899157752662E+08, -6.500316925294518E+06 ];
v0_kms(5,:) = [ 2.104885562810767E+01,  1.556403344690308E+01, -1.899831008923067E-01 ];

% Jupiter
r0_km(6,:)  = [ -2.888133508700134E+08,  7.261416191930443E+08,  3.445370486901015E+06 ];
v0_kms(6,:) = [ -1.230369451158810E+01, -4.220416110192155E+00,  2.928545896461268E-01 ];

% Convert to SI
r = 1000 * r0_km;   % m
v = 1000 * v0_kms;  % m/s

%% ===================== Simulation settings =======================
dt   = 1800;          % s, 30 minutes
days = 365*12;        % simulate ~12 years
tmax = days*24*3600;
steps = floor(tmax/dt);

% animation / plotting
substeps_per_frame = 200;  % physics steps per drawn frame
trail_len = 2500;          % number of points for trail

% history storage for Kepler checks
store_stride = 10;         % store every 10 steps => every 5 hours
nsave = floor(steps/store_stride) + 1;

t_hist = zeros(nsave,1);
r_hist = zeros(nsave, N, 3);
v_hist = zeros(nsave, N, 3);

save_k = 1;
t_hist(save_k) = 0;
r_hist(save_k,:,:) = r;
v_hist(save_k,:,:) = v;

%% ===================== Plot initialization =======================
figure('Name','3D N-body Solar System'); hold on; grid on; axis equal
xlabel('x (m)'); ylabel('y (m)'); zlabel('z (m)');
title('3D N-body Solar System (Symplectic Euler)');

colors = lines(N);

hp = gobjects(1,N);
for i=1:N
    ms = 6; if i==1, ms = 10; end
    hp(i) = plot3(r(i,1), r(i,2), r(i,3), 'o', ...
        'MarkerSize', ms, ...
        'MarkerFaceColor', colors(i,:), ...
        'MarkerEdgeColor', colors(i,:), ...
        'DisplayName', names{i});
end

ht = gobjects(1,N);
trail = cell(1,N);
for i=1:N
    trail{i} = nan(trail_len,3);
    ht(i) = plot3(nan, nan, nan, '-', 'Color', colors(i,:), 'LineWidth', 1, ...
        'HandleVisibility','off');
end

legend('Location','eastoutside');
view(35,20);

%% ===================== Main loop (Symplectic Euler) ===============
soft = 0;   % gravitational softening length (m). Keep 0 unless blow-ups.
trail_idx = 0;

for step = 1:steps

    % Compute accelerations a(r_n)
    a = zeros(N,3);
    for i = 1:N
        for j = 1:N
            if j==i, continue; end
            rij = r(j,:) - r(i,:);
            dist2 = sum(rij.^2) + soft^2;
            dist  = sqrt(dist2);
            a(i,:) = a(i,:) + G*m(j) * rij / dist^3;
        end
    end

    % Symplectic Euler update
    v = v + dt * a;
    r = r + dt * v;

    % Store history for Kepler analysis
    if mod(step, store_stride)==0
        save_k = save_k + 1;
        t_hist(save_k) = step * dt;
        r_hist(save_k,:,:) = r;
        v_hist(save_k,:,:) = v;
    end

    % Update trails + animation
    if mod(step, substeps_per_frame)==0
        trail_idx = trail_idx + 1;

        if trail_idx > trail_len
            trail_idx = trail_len;
            for i=1:N
                trail{i}(1:end-1,:) = trail{i}(2:end,:);
                trail{i}(end,:) = r(i,:);
            end
        else
            for i=1:N
                trail{i}(trail_idx,:) = r(i,:);
            end
        end

        for i=1:N
            hp(i).XData = r(i,1);
            hp(i).YData = r(i,2);
            hp(i).ZData = r(i,3);

            valid = ~isnan(trail{i}(:,1));
            ht(i).XData = trail{i}(valid,1);
            ht(i).YData = trail{i}(valid,2);
            ht(i).ZData = trail{i}(valid,3);
        end

        drawnow
    end
end

%% ===================== Kepler Law Analysis (1/2/3) ================
fprintf('\n===== Kepler Law Checks (approximate, N-body) =====\n');

T = t_hist(1:save_k);                 % seconds
T_days = T / (24*3600);

sun_r = squeeze(r_hist(1:save_k,1,:));
sun_v = squeeze(v_hist(1:save_k,1,:));

% Summary arrays
K3_obs   = nan(N,1);
K3_pred  = nan(N,1);
a_AU_all = nan(N,1);
P_yr_all = nan(N,1);
idx_end_all = nan(N,1);
cv_area_all = nan(N,1);
cv_sum_all  = nan(N,1);
sun_focus_dist_all = nan(N,1);

% Extra: mean radius vs period plot needs mean radius
Rmean_m_all  = nan(N,1);
Rmean_AU_all = nan(N,1);

for i = 2:N
    % Relative to the Sun (important for Kepler laws)
    pi_r = squeeze(r_hist(1:save_k,i,:));
    pi_v = squeeze(v_hist(1:save_k,i,:));

    rrel3 = pi_r - sun_r;     % n×3
    vrel3 = pi_v - sun_v;     % n×3

    % Use full track to detect ~one orbital period in projection
    [x_all, y_all] = project_orbit_to_2d(rrel3);
    idx_end = find_one_orbit_end(x_all, y_all);

    % Build a one-orbit window for analysis
    rwin = rrel3(1:idx_end,:);
    vwin = vrel3(1:idx_end,:);
    Twin_days = T_days(1:idx_end);

    % Mean orbital radius over ~1 orbit
    R_inst = vecnorm(rwin, 2, 2);   % meters
    Rmean_m = mean(R_inst);
    Rmean_AU = Rmean_m / AU;
    Rmean_m_all(i)  = Rmean_m;
    Rmean_AU_all(i) = Rmean_AU;

    % Re-project the one-orbit window to its best-fit plane
    [x, y] = project_orbit_to_2d(rwin);

    % ---------------- Kepler-1: ellipse fit (ATA normal equations) ---
    E = fit_ellipse_ls_ATA(x, y);

    sdist = hypot(x - E.F1(1), y - E.F1(2)) + hypot(x - E.F2(1), y - E.F2(2));
    cv_sum = std(sdist) / mean(sdist);

    sun_to_focus = min(norm(E.F1), norm(E.F2));  % Sun is at (0,0) in relative coords

    % ---------------- Kepler-2: areal rate ~ constant --------------
    h = cross(rwin, vwin, 2);
    areal_rate = 0.5 * vecnorm(h,2,2);
    cv_area = std(areal_rate) / mean(areal_rate);

    % ---------------- Kepler-3: P^2/a^3 ~ constant -----------------
    P_sec = T(idx_end) - T(1);
    P_yr  = P_sec / year_sec;

    a_m   = E.a;
    a_AU  = a_m / AU;

    K_obs  = (P_sec^2) / (a_m^3);          % s^2 / m^3
    mu     = G*(m(1) + m(i));
    K_pred = 4*pi^2 / mu;                  % s^2 / m^3 (two-body)

    % Store summary
    idx_end_all(i) = idx_end;
    P_yr_all(i)    = P_yr;
    a_AU_all(i)    = a_AU;
    K3_obs(i)      = K_obs;
    K3_pred(i)     = K_pred;
    cv_sum_all(i)  = cv_sum;
    cv_area_all(i) = cv_area;
    sun_focus_dist_all(i) = sun_to_focus;

    % Print per-planet report
    e_est = sqrt(max(1 - (E.b/E.a)^2, 0));

    fprintf('\n%-8s\n', names{i});
    fprintf('  [Kepler-1] LS ellipse fit (ATA): a≈%.3e m, b≈%.3e m, e≈%.5f\n', E.a, E.b, e_est);
    fprintf('            mean(|PF1|+|PF2|)≈%.6e, 2a≈%.6e, CV≈%.3g\n', mean(sdist), 2*E.a, cv_sum);
    fprintf('            Sun->nearest focus distance≈%.3e (compare to a)\n', sun_to_focus);
    fprintf('  [Kepler-2] areal rate dA/dt CV≈%.3g (smaller = closer to constant)\n', cv_area);
    fprintf('  [Kepler-3] P≈%.6g days (%.6g yr), a≈%.6g AU\n', P_sec/(24*3600), P_yr, a_AU);
    fprintf('            K=P^2/a^3: obs=%.6e, pred=%.6e, ratio=%.6g\n', K_obs, K_pred, K_obs/K_pred);
    fprintf('            (AU,yr) P^2/a^3≈%.6g (should be ~1)\n', (P_yr^2)/(a_AU^3));
    fprintf('  [Kepler-3 extra] mean radius R_mean≈%.6g AU\n', Rmean_AU);

    % --- Quick plots: (1) relative projected ellipse + foci, (2) absolute XY with Sun path ---
    figure('Name', ['Kepler checks: ', names{i}]);
    set(gcf, 'Position', [100 100 1500 450]);
    
    tiledlayout(1,3, 'TileSpacing','compact', 'Padding','compact');
    
    % ===== (1) Relative orbit in best-fit plane (Sun at origin) =====
    nexttile;
    plot(x_all, y_all, '.', 'MarkerSize', 4); hold on; axis equal; grid on;
    plot(0,0,'k*','MarkerSize',8); % Sun at origin in relative coords
    plot(E.F1(1),E.F1(2),'rx', 'MarkerSize',10, 'LineWidth',1.5);
    plot(E.F2(1),E.F2(2),'rx', 'MarkerSize',10, 'LineWidth',1.5);
    title([names{i}, ' orbit (relative, projected) + foci']);
    xlabel('x (m)'); ylabel('y (m)');
    
    % ===== (2) Absolute motion in inertial XY plane: planet & Sun trajectories =====
    nexttile;
    
    % absolute positions in inertial frame (from history)
    p_abs = pi_r;        % n×3 (planet absolute position)
    s_abs = sun_r;       % n×3 (sun absolute position)
    
    plot(p_abs(:,1), p_abs(:,2), '-', 'LineWidth', 1.2); hold on; grid on; axis equal;
    plot(s_abs(:,1), s_abs(:,2), '-', 'LineWidth', 1.2); % Sun path
    plot(p_abs(1,1), p_abs(1,2), 'o', 'MarkerSize',6, 'LineWidth',1.2); % planet start
    plot(s_abs(1,1), s_abs(1,2), '*', 'MarkerSize',8);                 % sun start
    
    xlabel('X (m)'); ylabel('Y (m)');
    title('Absolute XY: planet path + Sun wobble');
    legend({[names{i},' abs'], 'Sun abs'}, 'Location','best');
    
    % ===== (3) Kepler-2 areal rate deviation metrics (optional curve OR metrics) =====
    nexttile;
    ar = areal_rate(:);
    ar_mean = mean(ar);
    CV = std(ar)/ar_mean;
    max_rel = max(abs(ar - ar_mean))/ar_mean;
    
    bar([CV, max_rel]); grid on;
    xticks(1:2);
    xticklabels({'CV','max(|\Delta|)/mean'});
    ylabel('relative variation');
    title([names{i}, ' Kepler-2 metrics']);
    text(1, CV, sprintf(' %.2g', CV), 'VerticalAlignment','bottom');
    text(2, max_rel, sprintf(' %.2g', max_rel), 'VerticalAlignment','bottom');
    ylim([0, 1.1*max([CV,max_rel,eps])]);
end

%% ===================== Kepler-3 Summary Table =====================
fprintf('\n===== Kepler-3 Summary (planets) =====\n');
fprintf('Planet     idx_end   P(yr)      a(AU)      (P^2/a^3)_AUyr   K_obs/K_pred   CV_sum   CV_area   Rmean(AU)\n');
for i = 2:N
    if isnan(P_yr_all(i)), continue; end
    K_AUyr = (P_yr_all(i)^2) / (a_AU_all(i)^3);
    ratio  = K3_obs(i) / K3_pred(i);
    fprintf('%-8s  %6d   %8.4f   %8.4f      %10.4f        %10.4f   %7.3g  %7.3g   %9.4f\n', ...
        names{i}, idx_end_all(i), P_yr_all(i), a_AU_all(i), K_AUyr, ratio, cv_sum_all(i), cv_area_all(i), Rmean_AU_all(i));
end

%% ===================== Kepler-3 Overview Plots =====================
valid = ~isnan(P_yr_all) & ~isnan(a_AU_all);
idx = find(valid);
planet_names = names(idx);

K_AUyr = (P_yr_all(idx).^2) ./ (a_AU_all(idx).^3);  % should be ~1
ratio_K = K3_obs(idx) ./ K3_pred(idx);              % should be ~1

% Plot 1: (P^2/a^3) in AU-yr units around 1
figure('Name','Kepler-3: (P^2/a^3) in (AU,yr)');
plot(1:numel(idx), K_AUyr, 'o', 'MarkerSize', 8, 'LineWidth', 1.5); hold on; grid on;
yline(1, '--', 'LineWidth', 1.2);
xticks(1:numel(idx));
xticklabels(planet_names);
ylabel('(P^2 / a^3) in (yr^2 / AU^3)');
title('Kepler 3rd Law: (P^2/a^3) should be ~ 1');
pad = max(0.002, 3*std(K_AUyr));
ylim([1-pad, 1+pad]);
for k = 1:numel(idx)
    text(k, K_AUyr(k), sprintf(' %.4f', K_AUyr(k)), 'VerticalAlignment','bottom');
end

% Plot 2: K_obs/K_pred ratio around 1
figure('Name','Kepler-3: K_{obs}/K_{pred}');
plot(1:numel(idx), ratio_K, 'o', 'MarkerSize', 8, 'LineWidth', 1.5); hold on; grid on;
yline(1, '--', 'LineWidth', 1.2);
xticks(1:numel(idx));
xticklabels(planet_names);
ylabel('K_{obs} / K_{pred}');
title('Kepler 3rd Law: observed constant vs two-body prediction');
pad2 = max(0.002, 3*std(ratio_K));
ylim([1-pad2, 1+pad2]);
for k = 1:numel(idx)
    text(k, ratio_K(k), sprintf(' %.4f', ratio_K(k)), 'VerticalAlignment','bottom');
end

% Plot 3: log-log P^2 vs a^3 should follow y=x
a3 = a_AU_all(idx).^3;
P2 = P_yr_all(idx).^2;
figure('Name','Kepler-3: P^2 vs a^3 (log-log)');
loglog(a3, P2, 'o', 'MarkerSize', 8, 'LineWidth', 1.5); hold on; grid on;
xx = logspace(log10(min(a3)*0.8), log10(max(a3)*1.2), 200);
loglog(xx, xx, '--', 'LineWidth', 1.2);
xlabel('a^3 (AU^3)');
ylabel('P^2 (yr^2)');
title('Kepler 3rd Law: P^2 vs a^3 (should follow y=x)');
for k = 1:numel(idx)
    text(a3(k), P2(k), [' ', planet_names{k}]);
end

% Plot 4: mean radius vs period + power-law fit (one point per planet)
Rmean_AU = Rmean_AU_all(idx);
T_days   = (P_yr_all(idx) * year_sec) / (24*3600);   % yr -> days

figure('Name','Kepler-3: Rmean vs T (power-law fit)');
plot(Rmean_AU, T_days, 'o', 'MarkerSize', 8, 'LineWidth', 1.5); hold on; grid on;

% --- power-law fit: T = k * R^p (fit in log-log space) ---
x = Rmean_AU(:);
y = T_days(:);

pp = polyfit(log(x), log(y), 1);   % log(y) = pp(1)*log(x) + pp(2)
p  = pp(1);
k  = exp(pp(2));

% smooth curve
xg = linspace(min(x)*0.95, max(x)*1.05, 300);
yg = k * xg.^p;

plot(xg, yg, '-', 'LineWidth', 1.6);  % fitted power curve
% plot(x, y, '--', 'LineWidth', 1.0);   % connect points (optional “join the dots”)

xlabel('Mean orbital radius R_{mean} (AU)');
ylabel('Orbital period T (days)');
title(sprintf('R_{mean} vs T: fitted T = %.3g * R^{%.3f}', k, p));

% Label points
for kidx = 1:numel(idx)
    text(x(kidx), y(kidx), [' ', planet_names{kidx}], 'VerticalAlignment','bottom');
end

% Plot 5: semi-major axis a vs period + power-law fit
a_AU = a_AU_all(idx);
T_days = (P_yr_all(idx) * year_sec) / (24*3600);

figure('Name','Kepler-3: a vs T (power-law fit)');
plot(a_AU, T_days, 'o', 'MarkerSize', 8, 'LineWidth', 1.5); hold on; grid on;

% --- power-law fit: T = k * a^p ---
x = a_AU(:);
y = T_days(:);

pp = polyfit(log(x), log(y), 1);
p  = pp(1);
k  = exp(pp(2));

xg = linspace(min(x)*0.95, max(x)*1.05, 300);
yg = k * xg.^p;

plot(xg, yg, '-', 'LineWidth', 1.6);
% plot(x, y, '--', 'LineWidth', 1.0);

xlabel('Semi-major axis a (AU)');
ylabel('Orbital period T (days)');
title(sprintf('a vs T: fitted T = %.3g * a^{%.3f} (expected p=1.5)', k, p));

for kidx = 1:numel(idx)
    text(x(kidx), y(kidx), [' ', planet_names{kidx}], 'VerticalAlignment','bottom');
end

%% ================================================================
%                         Helper Functions
%% ================================================================

function [x, y] = project_orbit_to_2d(rrel3)
% Project an n×3 relative trajectory onto its best-fit orbital plane (2D).
% - Uses SVD on centered data to find plane basis.
% - Projects the un-centered relative positions so the Sun stays near (0,0).

P0 = mean(rrel3,1);
X = rrel3 - P0;
[~,~,V] = svd(X,0);
e1 = V(:,1);
e2 = V(:,2);

x = rrel3 * e1;
y = rrel3 * e2;
end

function idx_end = find_one_orbit_end(x, y)
% Find an index where the projected polar angle advances by ~2*pi.

theta = unwrap(atan2(y, x));
dtheta = theta - theta(1);

if dtheta(end) >= 0
    idx_end = find(dtheta >= 2*pi, 1, 'first');
else
    idx_end = find(dtheta <= -2*pi, 1, 'first');
end

if isempty(idx_end)
    idx_end = numel(x); % if not enough for one full orbit, use all
end
end

function E = fit_ellipse_ls_ATA(x, y)
% Fit a conic by ordinary least squares using normal equations:
%     [x^2, x*y, y^2, x, y] * c  ≈  1
% where c = [A,B,C,D,E]^T in:
%     A x^2 + B x y + C y^2 + D x + E y = 1
%
% This is the requested A' A c = A' y method (y is all-ones).
% It does not enforce ellipse constraint; we warn if 4AC - B^2 <= 0.

x = x(:);
y = y(:);

if numel(x) < 5
    error('fit_ellipse_ls_ATA: need at least 5 points.');
end

% Scale for numerical stability (positions are in meters)
s = max(hypot(x,y));
if s == 0
    error('fit_ellipse_ls_ATA: all points at origin.');
end
xs = x / s;
ys = y / s;

% Normal equations solve
X = [xs.^2, xs.*ys, ys.^2, xs, ys];   % n×5
b = ones(size(xs));                   % n×1
c = (X.' * X) \ (X.' * b);            % 5×1

As = c(1); Bs = c(2); Cs = c(3); Ds = c(4); Es = c(5);

% Convert coefficients back to original units:
A0 = As / s^2;
B0 = Bs / s^2;
C0 = Cs / s^2;
D0 = Ds / s;
E0 = Es / s;

disc = 4*A0*C0 - B0^2;
if ~(isreal(disc) && disc > 0)
    warning('fit_ellipse_ls_ATA: fitted conic may NOT be an ellipse (4AC-B^2 = %.3g).', disc);
end

% Compute center from gradient = 0
M = [2*A0, B0; B0, 2*C0];
if rcond(M) < 1e-14
    error('fit_ellipse_ls_ATA: ill-conditioned conic matrix; try more points / a cleaner orbit window.');
end
ctr = - M \ [D0; E0];
x0 = ctr(1);
y0 = ctr(2);

% Evaluate conic at center: A x0^2 + B x0 y0 + C y0^2 + D x0 + E y0 - 1
F0 = A0*x0^2 + B0*x0*y0 + C0*y0^2 + D0*x0 + E0*y0 - 1;

% Rotation to principal axes
phi = 0.5 * atan2(B0, (A0 - C0));
cp = cos(phi);
sp = sin(phi);

Apr = A0*cp^2 + B0*cp*sp + C0*sp^2;
Cpr = A0*sp^2 - B0*cp*sp + C0*cp^2;

% Semi-axes squared
a2 = -F0 / Apr;
b2 = -F0 / Cpr;

if ~(isreal(a2) && isreal(b2) && a2 > 0 && b2 > 0)
    error('fit_ellipse_ls_ATA: non-positive axis lengths (a2=%.3g, b2=%.3g).', a2, b2);
end

a = sqrt(max(a2, b2));
b_ = sqrt(min(a2, b2));

% Focal distance and foci
c_f = sqrt(max(a^2 - b_^2, 0));
F1 = [x0; y0] + c_f * [cp; sp];
F2 = [x0; y0] - c_f * [cp; sp];

% Pack results
E.center = [x0; y0];
E.a = a;
E.b = b_;
E.phi = phi;
E.F1 = F1;
E.F2 = F2;

% Raw conic parameters (original units)
E.conic = [A0; B0; C0; D0; E0];  % A x^2 + B x y + C y^2 + D x + E y = 1
end
