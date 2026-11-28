clear all
close all

G = 6.6743e-11 % Gravitational constant (m^3/(kg*s^2))
M = 1.989e30 % Mass of sun (kg)
earth_year = 365.25*24*60*60 % duration of year (s)

%Calculate res = distance of earth from sun
%so that period or circular orbit
%is exactly earth_year:
res = 0.5*(sqrt(2*G*M)*earth_year/pi)^(2/3) % (m)

%Set duration of simulation and number of steps.
tmax = earth_year % total time of simulation (s)
clockmax = 1000 % number of time steps
%Then duration of time step is determined:
dt = tmax/clockmax % duration of time step (s)

% initial concditions:
sr = 0.7 % scale factor for initial speed:
       % set sr=1 for circular orbit;
       % try different sr to get other orbits.
x = res
y = 0
u = 0
v = sr*sqrt(G*M/res) 

% arrays to store trajectory:
tsave = zeros(1,clockmax);
xsave = zeros(1,clockmax);
ysave = zeros(1,clockmax);
rsave = zeros(1,clockmax);
esave = zeros(1,clockmax);   % specific energy epsilon
asave = zeros(1,clockmax);   % semi-major axis a(t)

% initialization for animation:
plot(0,0,'r*','linewidth',2)
hold on
% create handles for planet and trajectory:
hp = plot(x,y,'bo','linewidth',2)
ht = plot(x,y,'b','linewidth',2)
% set up and freeze axes:
% (order of the axis commands is important)
a=1.2*res
axis equal %ensure same scales for the two axes
axis([-a,a,-a,a]) %set min and max axis limits
axis manual %freeze axes
mu = G*M;

for clock=1:clockmax
    t = clock*dt;
    r = sqrt(x^2+y^2);
    ax = -mu*x/r^3;
    ay = -mu*y/r^3;

    % half-step velocity
    u_half = u + 0.5*dt*ax;
    v_half = v + 0.5*dt*ay;
    x = x + dt*u_half;
    y = y + dt*v_half;

    % acceleration at new position
    r_new = sqrt(x^2 + y^2);
    ax_new = -mu*x/r_new^3;
    ay_new = -mu*y/r_new^3;

    u = u_half + 0.5*dt*ax_new;
    v = v_half + 0.5*dt*ay_new;
    
    % --- diagnostics: epsilon and a ---
    v2 = u^2 + v^2;
    eps = 0.5*v2 - mu/r_new;        % specific orbital energy
    a_now = -mu/(2*eps);            % semi-major axis (works for bound eps<0)

    rsave(clock) = r_new;
    esave(clock) = eps;
    asave(clock) = a_now;

    tsave(clock) = t;
    xsave(clock) = x;
    ysave(clock) = y;

    hp.XData = x;
    hp.YData = y;
    ht.XData = xsave(1:clock);
    ht.YData = ysave(1:clock);
    drawnow
end
a_est = mean(asave(round(clockmax*0.5):end));
twoa_est = 2*a_est;

% Find perihelion and aphelion from r(t)
[rmin, idx_min] = min(rsave);
[rmax, idx_max] = max(rsave);

Pmin = [xsave(idx_min), ysave(idx_min)];
Pmax = [xsave(idx_max), ysave(idx_max)];

% Semi-major axis direction (from aphelion to perihelion)
e_hat = (Pmin - Pmax);
e_hat = e_hat / norm(e_hat);   % unit vector along major axis

% c = ae, and for ellipse rmin=a(1-e), rmax=a(1+e) => c = (rmax-rmin)/2
c_est = 0.5*(rmax - rmin);

% Focus locations: F1 is the Sun at origin, F2 is along major axis
F1 = [0, 0];
F2 = -2*c_est * e_hat;   % because origin is at focus F1, the other focus is 2c away

% Compute sum of distances to two foci for every point
d1 = sqrt( (xsave - F1(1)).^2 + (ysave - F1(2)).^2 );
d2 = sqrt( (xsave - F2(1)).^2 + (ysave - F2(2)).^2 );
sum_d = d1 + d2;

% Report how constant it is
rel_drift = (max(sum_d) - min(sum_d)) / mean(sum_d);
fprintf('Estimated 2a = %.6e m\n', twoa_est);
fprintf('Mean(|PF1|+|PF2|) = %.6e m\n', mean(sum_d));
fprintf('Relative drift of sum distances = %.3e\n', rel_drift);

% Plot: sum of distances vs time and compare with 2a
figure;
plot(tsave/earth_year, sum_d, 'b-'); hold on;
yline(twoa_est, 'k--');
xlabel('t (years)');
ylabel('|PF_1| + |PF_2| (m)');
title('Kepler 1st law check: sum of distances to two foci');

% Optional: plot orbit and mark both foci
figure;
plot(xsave, ysave, 'b-'); axis equal; hold on;
plot(0,0,'r*','MarkerSize',10,'LineWidth',2);          % F1
plot(F2(1),F2(2),'ko','MarkerSize',8,'LineWidth',2);   % F2
legend('Orbit','Sun (focus F1)','Other focus F2');
title('Orbit with both foci');





cross_z = xsave(1:end-1).*ysave(2:end) - ysave(1:end-1).*xsave(2:end);
dA = 0.5 * abs(cross_z);     % area swept in each step
areal_rate = dA / dt;        % dA/dt per step

fprintf('Areal rate mean = %.6e (m^2/s)\n', mean(areal_rate));
fprintf('Areal rate rel drift = %.3e\n', (max(areal_rate)-min(areal_rate))/mean(areal_rate));

w = 20; % window size
areal_rate_smooth = movmean(areal_rate, w);
figure;
plot(tsave(2:end)/earth_year, areal_rate_smooth);
xlabel('t (years)');
ylabel('dA/dt (m^2/s)');
title('Kepler 2nd law: smoothed areal velocity');


