clear; close all; clc

%% ===================== Constants =====================
G  = 6.6743e-11;   % m^3/(kg*s^2)

%% ===================== Bodies =====================
names = {'Sun','Mercury','Venus','Earth','Mars','Jupiter'};
N = numel(names);

% masses (kg)
m = [ ...
    1.989e30;       % Sun
    3.302e23;       % Mercury
    4.8685e24;      % Venus
    5.9724e24;      % Earth
    6.4171e23;      % Mars
    1.89819e27      % Jupiter
];

%% ===================== Initial states from JPL Horizons (heliocentric, Ecliptic J2000) =====================
% epoch: 2026-02-03 00:00:00 TDB
% units: km, km/s  -> convert to SI below

r0_km = zeros(N,3);
v0_kms = zeros(N,3);

% Sun (Sun wrt Sun body center = 0 by definition in your setting)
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
r = 1000 * r0_km;   % meters
v = 1000 * v0_kms;  % m/s

%% ===================== Simulation settings =====================
dt = 1800;            % 30 minutes (symplectic Euler is much more stable than explicit Euler)
days = 365*12;         % try 12 years
tmax = days*24*3600;
steps = floor(tmax/dt);

% animation speed controls
substeps_per_frame = 200;  % physics steps per drawn frame
trail_len = 2500;         % points to keep in each trail

%% ===================== Analysis storage  =====================
% 为了验证开普勒定律：存 r(t), v(t)
store_stride = 10;                    % 每10步存一次（dt=1800s -> 每5小时一个点）
nsave = floor(steps/store_stride) + 1;

t_hist = zeros(nsave,1);
r_hist = zeros(nsave, N, 3);
v_hist = zeros(nsave, N, 3);

save_k = 1;
t_hist(save_k) = 0;
r_hist(save_k,:,:) = r;
v_hist(save_k,:,:) = v;

%% ===================== Storage for trails (plot only) =====================
trail = cell(1,N);
for i=1:N
    trail{i} = nan(trail_len,3);
end
trail_idx = 0;

%% ===================== Plot initialization =====================
figure; hold on; grid on
axis equal
xlabel('x (m)'); ylabel('y (m)'); zlabel('z (m)');
title('3D N-body Solar System (Symplectic Euler)')

colors = lines(N);

hp = gobjects(1,N);
for i=1:N
    ms = 6;
    if i==1, ms = 10; end
    hp(i) = plot3(r(i,1), r(i,2), r(i,3), 'o', ...
        'MarkerSize', ms, ...
        'MarkerFaceColor', colors(i,:), ...
        'MarkerEdgeColor', colors(i,:), ...
        'DisplayName', names{i});
end

ht = gobjects(1,N);
for i=1:N
    ht(i) = plot3(nan, nan, nan, '-', 'Color', colors(i,:), 'LineWidth', 1, ...
        'HandleVisibility','off');
end
legend('Location','eastoutside');
view(35,20);

%% ===================== Main loop (Symplectic Euler) =====================
soft = 0;  % softening length (m). keep 0 unless you see numerical blow-ups.

for step = 1:steps

    % --- Compute accelerations (N-body) at current positions r_n ---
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

    % --- Symplectic (semi-implicit) Euler update ---
    % v_{n+1} = v_n + dt * a(r_n)
    v = v + dt * a;

    % r_{n+1} = r_n + dt * v_{n+1}   <-- key difference vs explicit Euler
    r = r + dt * v;

    % ===== record history for Kepler checks (ADD THIS) =====
    if mod(step, store_stride)==0
        save_k = save_k + 1;
        t_hist(save_k) = step*dt;
        r_hist(save_k,:,:) = r;
        v_hist(save_k,:,:) = v;
    end

    % --- Update trails every substeps_per_frame steps ---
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

        % update plot objects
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

%% ===================== Kepler 1 & 2 verification (ADD THIS) =====================
% 使用相对太阳：rrel = r_planet - r_sun, vrel = v_planet - v_sun
% 1st law: 拟合椭圆 + 检查 |PF1|+|PF2| 近似常数，且太阳(原点)接近某个焦点
% 2nd law: dA/dt = 0.5*|r x v| 近似常数

fprintf('\n===== Kepler Law Checks (approx, N-body) =====\n');

T = t_hist(1:save_k);                 % seconds
T_days = T / (24*3600);

sun_r = squeeze(r_hist(1:save_k,1,:));
sun_v = squeeze(v_hist(1:save_k,1,:));

% ===== Kepler-3 constants + result arrays =====
AU = 1.495978707e11;                 % meters
year_sec = 365.256 * 24 * 3600;      % seconds (consistent year)
K3_obs = nan(N,1);
K3_pred = nan(N,1);
a_AU_all = nan(N,1);
P_yr_all = nan(N,1);
idx_end_all = nan(N,1);

for i = 2:N
    pi_r = squeeze(r_hist(1:save_k,i,:));
    pi_v = squeeze(v_hist(1:save_k,i,:));

    rrel3 = pi_r - sun_r;             % n×3
    vrel3 = pi_v - sun_v;

    [x_all, y_all] = project_orbit_to_2d(rrel3);
    idx_end = find_one_orbit_end(x_all, y_all);
    
    % 用“一圈窗口”的3D轨迹（你后面本来就会用到）
    rwin = rrel3(1:idx_end,:);
    vwin = vrel3(1:idx_end,:);
    Twin_days = T_days(1:idx_end);
    
    % 用这一圈数据重新确定轨道平面，再投影到2D去拟合椭圆（更稳）
    [x, y] = project_orbit_to_2d(rwin);
    
    E = fit_ellipse_direct(x, y);

    % ========== Kepler 3: P^2 ~ a^3 ==========
    P_sec = T(idx_end) - T(1);           % seconds (one-orbit window)
    P_yr  = P_sec / year_sec;
    
    a_m  = E.a;                          % meters
    a_AU = a_m / AU;
    
    K_obs = (P_sec^2) / (a_m^3);         % s^2 / m^3
    mu = G*(m(1) + m(i));
    K_pred = 4*pi^2 / mu;                % s^2 / m^3 (two-body prediction)
    
    % store for summary
    K3_obs(i) = K_obs;
    K3_pred(i) = K_pred;
    a_AU_all(i) = a_AU;
    P_yr_all(i) = P_yr;
    idx_end_all(i) = idx_end;
    % 太阳在原点（因为我们用的是 r_planet - r_sun）
    sun_to_focus = min(norm(E.F1), norm(E.F2));

    % 距离和
    s = hypot(x - E.F1(1), y - E.F1(2)) + hypot(x - E.F2(1), y - E.F2(2));
    cv_sum = std(s) / mean(s);

    % ========== Kepler 2: equal areas ~ constant areal rate ==========
    
    h = cross(rwin, vwin, 2);
    areal_rate = 0.5 * vecnorm(h,2,2);
    cv_areal = std(areal_rate) / mean(areal_rate);

    fprintf('\n%-8s\n', names{i});
    fprintf('  [Kepler-1] ellipse-fit: a≈%.3e m, e≈%.4f\n', E.a, sqrt(max(1-(E.b/E.a)^2,0)));
    fprintf('            mean(|PF1|+|PF2|)≈%.6e, 2a≈%.6e, CV≈%.3g\n', mean(s), 2*E.a, cv_sum);
    fprintf('            Sun->nearest focus distance≈%.3e (compare to a)\n', sun_to_focus);

    fprintf('  [Kepler-2] areal rate dA/dt CV≈%.3g (smaller = closer to constant)\n', cv_areal);

    fprintf('  [Kepler-3] P≈%.6g days (%.6g yr), a≈%.6g AU\n', P_sec/(24*3600), P_yr, a_AU);
    fprintf('            K=P^2/a^3: obs=%.6e, pred=%.6e, ratio=%.6g\n', K_obs, K_pred, K_obs/K_pred);
    fprintf('            (AU,yr) P^2/a^3≈%.6g (should be ~1)\n', (P_yr^2)/(a_AU^3));

    % --- quick plots (optional) ---
    figure('Name', ['Kepler checks: ', names{i}]); 
    subplot(1,2,1);
    plot(x_all, y_all, '.', 'MarkerSize', 4); hold on; axis equal; grid on;
    plot(0,0,'k*','MarkerSize',8); % Sun at origin
    plot(E.F1(1),E.F1(2),'rx', 'MarkerSize',10, 'LineWidth',1.5);
    plot(E.F2(1),E.F2(2),'rx', 'MarkerSize',10, 'LineWidth',1.5);
    title([names{i}, ' orbit (projected) + foci']);
    xlabel('x'); ylabel('y');

    subplot(1,2,2);
    plot(Twin_days, areal_rate, '-'); grid on;
    xlabel('time (days)'); ylabel('dA/dt');
    title([names{i}, ' areal rate (Kepler-2, ~1 orbit)']);
end

% ===== Summary table for Kepler-3 =====
fprintf('\n===== Kepler-3 Summary (planets) =====\n');
fprintf('Planet     idx_end   P(yr)      a(AU)      (P^2/a^3)_AUyr   K_obs/K_pred\n');
for i = 2:N
    if isnan(P_yr_all(i)), continue; end
    K_AUyr = (P_yr_all(i)^2) / (a_AU_all(i)^3);
    ratio  = K3_obs(i) / K3_pred(i);
    fprintf('%-8s  %6d   %8.4f   %8.4f      %10.4f        %10.4f\n', ...
        names{i}, idx_end_all(i), P_yr_all(i), a_AU_all(i), K_AUyr, ratio);
end

%% ===== Kepler-3 plots =====
valid = ~isnan(P_yr_all) & ~isnan(a_AU_all);
idx = find(valid);
planet_names = names(idx);

K_AUyr = (P_yr_all(idx).^2) ./ (a_AU_all(idx).^3);   % should be ~1
ratio_K = K3_obs(idx) ./ K3_pred(idx);               % should be ~1

% --- Plot 1: (P^2/a^3) in AU-yr, shown around 1 ---
figure('Name','Kepler-3: P^2/a^3 (AU,yr)');
plot(1:numel(idx), K_AUyr, 'o', 'MarkerSize', 8, 'LineWidth', 1.5); hold on; grid on;
yline(1, '--', 'LineWidth', 1.2);
xticks(1:numel(idx));
xticklabels(planet_names);
ylabel('(P^2 / a^3) in (yr^2 / AU^3)');
title('Kepler 3rd Law: (P^2/a^3) should be ~ 1');

% zoom y-limits around 1 to make closeness visible
pad = max(0.002, 3*std(K_AUyr));  % auto padding
ylim([1-pad, 1+pad]);

% annotate values
for k = 1:numel(idx)
    text(k, K_AUyr(k), sprintf(' %.4f', K_AUyr(k)), 'VerticalAlignment','bottom');
end

% --- Plot 2: K_obs/K_pred ratio around 1 (sanity vs theory) ---
figure('Name','Kepler-3: K_obs/K_pred');
plot(1:numel(idx), ratio_K, 'o', 'MarkerSize', 8, 'LineWidth', 1.5); hold on; grid on;
yline(1, '--', 'LineWidth', 1.2);
xticks(1:numel(idx));
xticklabels(planet_names);
ylabel('K_{obs} / K_{pred}');
title('Kepler 3rd Law: observed vs predicted constant');

pad2 = max(0.002, 3*std(ratio_K));
ylim([1-pad2, 1+pad2]);

for k = 1:numel(idx)
    text(k, ratio_K(k), sprintf(' %.4f', ratio_K(k)), 'VerticalAlignment','bottom');
end

% --- Plot 3 (classic): log-log P^2 vs a^3 should be line slope=1 ---
a3 = a_AU_all(idx).^3;
P2 = P_yr_all(idx).^2;

figure('Name','Kepler-3: P^2 vs a^3 (log-log)');
loglog(a3, P2, 'o', 'MarkerSize', 8, 'LineWidth', 1.5); hold on; grid on;

% reference line: P^2 = 1 * a^3
xx = logspace(log10(min(a3)*0.8), log10(max(a3)*1.2), 200);
loglog(xx, xx, '--', 'LineWidth', 1.2);

xlabel('a^3 (AU^3)');
ylabel('P^2 (yr^2)');
title('Kepler 3rd Law: P^2 vs a^3 (should follow y=x)');

% label points
for k = 1:numel(idx)
    text(a3(k), P2(k), [' ', planet_names{k}]);
end

function [x, y] = project_orbit_to_2d(rrel3)
% 把 n×3 的相对太阳轨迹投影到最佳拟合轨道平面，得到 2D 坐标 x,y
P0 = mean(rrel3,1);
X = rrel3 - P0;
[~,~,V] = svd(X,0);
e1 = V(:,1); 
e2 = V(:,2);
x = rrel3 * e1;   % 注意：用未中心化 rrel3 投影，确保太阳仍在 (0,0)
y = rrel3 * e2;
end

function idx_end = find_one_orbit_end(x, y)
theta = unwrap(atan2(y, x));
dtheta = theta - theta(1);

if dtheta(end) >= 0
    idx_end = find(dtheta >= 2*pi, 1, 'first');
else
    idx_end = find(dtheta <= -2*pi, 1, 'first');
end

if isempty(idx_end)
    idx_end = numel(x); % 不够一圈就用全部
end
end

function E = fit_ellipse_direct(x, y)
% Fit ellipse to 2D points using direct least squares (Fitzgibbon-style).
% Input:  x, y (vectors)
% Output: struct E with fields:
%   E.center [2x1], E.a, E.b, E.phi, E.F1 [2x1], E.F2 [2x1]
%
% Notes:
% - This uses an isotropic scaling to improve numerical stability when x,y are large (meters).
% - It fits a conic Ax^2 + Bxy + Cy^2 + Dx + Ey + F = 0 with ellipse constraint.

x = x(:); 
y = y(:);

% --- basic sanity ---
if numel(x) < 6
    error('fit_ellipse_direct: need at least 6 points.');
end

% --- isotropic scaling to avoid huge numbers (meters -> ~1 scale) ---
s = max(hypot(x,y));
if s == 0
    error('fit_ellipse_direct: all points are at origin.');
end
xs = x / s;
ys = y / s;

% Design matrix
D = [xs.^2, xs.*ys, ys.^2, xs, ys, ones(size(xs))];

% Scatter matrix
S = D.' * D;

% Constraint matrix for ellipse: 4AC - B^2 > 0
C = zeros(6);
C(1,3) = 2;
C(2,2) = -1;
C(3,1) = 2;

% Solve generalized eigenvalue problem: S p = lambda C p
[gevec, ~] = eig(S, C);

% Pick eigenvector that gives an ellipse (4AC - B^2 > 0)
bestk = -1;
bestval = -inf;
for k = 1:size(gevec,2)
    A = gevec(1,k); B = gevec(2,k); Cc = gevec(3,k);
    val = 4*A*Cc - B^2;
    if isreal(val) && val > bestval
        bestval = val;
        bestk = k;
    end
end

if bestk < 0 || bestval <= 0
    error('fit_ellipse_direct: failed to find a valid ellipse solution.');
end

p = gevec(:,bestk);

% Conic parameters in scaled coords
A = p(1); B = p(2); Cc = p(3); Dd = p(4); Ee = p(5); Ff = p(6);

% Make sign consistent (helps keep a^2,b^2 positive later)
% If center-evaluated constant ends up positive, flip.
M = [2*A, B; B, 2*Cc];
if rcond(M) < 1e-12
    error('fit_ellipse_direct: conic matrix ill-conditioned.');
end
ctr = - M \ [Dd; Ee];
x0 = ctr(1); y0 = ctr(2);

F0 = Ff + A*x0^2 + B*x0*y0 + Cc*y0^2 + Dd*x0 + Ee*y0;
if F0 > 0
    A = -A; B = -B; Cc = -Cc; Dd = -Dd; Ee = -Ee; Ff = -Ff;
    M = [2*A, B; B, 2*Cc];
    ctr = - M \ [Dd; Ee];
    x0 = ctr(1); y0 = ctr(2);
    F0 = Ff + A*x0^2 + B*x0*y0 + Cc*y0^2 + Dd*x0 + Ee*y0;
end

% Rotation angle
phi = 0.5 * atan2(B, (A - Cc));
cp = cos(phi);
sp = sin(phi);

% Rotate to principal axes: get A' and C'
Apr = A*cp^2 + B*cp*sp + Cc*sp^2;
Cpr = A*sp^2 - B*cp*sp + Cc*cp^2;

% Semi-axes squared in scaled coords
a2 = -F0 / Apr;
b2 = -F0 / Cpr;

% Guard against numerical negatives
if a2 <= 0 || b2 <= 0
    error('fit_ellipse_direct: got non-positive axis lengths (a2=%.3g, b2=%.3g).', a2, b2);
end

% Ensure a >= b
a_s = sqrt(max(a2, b2));
b_s = sqrt(min(a2, b2));

% Focal distance in scaled coords
c_s = sqrt(max(a_s^2 - b_s^2, 0));

% Foci in scaled coords
F1_s = [x0; y0] + c_s * [cp; sp];
F2_s = [x0; y0] - c_s * [cp; sp];

% Scale back to original units
E.center = s * [x0; y0];
E.a = s * a_s;
E.b = s * b_s;
E.phi = phi;
E.F1 = s * F1_s;
E.F2 = s * F2_s;
end
