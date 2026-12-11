%% ME/RBE 4322 Lab 3 - Lumped parameter model of a mechanical dial bathroom scale
% Author: Uyen Dao, Fall 2026 (individual work)
% Artifact: Taylor mechanical dial bathroom scale (0-280 lb)
%
% Lumped model (platform deflection x, positive downward):
%     Meq*x'' + Deq*x' + Keq*x = m*g      (step load applied at t = 0)
% Initial conditions: x(0) = 0 m, x'(0) = 0 m/s (unloaded scale at rest).
% Dial reading: R = (n*x/rp)/(2*pi) * 300 lb per dial revolution.
%
% All lengths and masses are estimates from the disassembly photos
% (about +/-10-20 %); replace them with caliper/scale values when available.

clear; clc; close all;

%% 1. Parameters (SI units)
g     = 9.81;        % gravitational acceleration, m/s^2
m     = 70;          % load: standing person, kg
G     = 79.3e9;      % shear modulus of spring steel, Pa
d     = 2.0e-3;      % main-spring wire diameter, m
Dm    = 18e-3;       % main-spring mean coil diameter, m
Na    = 5;           % main-spring active coils
a     = 0.015;       % lever input arm (pivot to corner load bracket), m
b     = 0.22;        % lever output arm (pivot to nose bracket), m
LL    = 0.22;        % long lever length, m
mL    = 0.050;       % long lever mass (each, 2 levers), kg
LS    = 0.14;        % short lever length, m
mS    = 0.032;       % short lever mass (each, 2 levers), kg
Mp    = 0.50;        % platform + top cover, kg
mr    = 0.020;       % nose bracket + link + rack, kg
rho   = 7850;        % steel density, kg/m^3
md    = 0.006;       % dial disc mass, kg
rd    = 0.060;       % dial disc radius, m
zeta  = 0.10;        % damping ratio (knife-edge and rack friction only)
lbTurn = 300;        % dial calibration, lb per revolution
N_lb  = 4.448;       % newtons per pound-force

%% 2. Lumping (energy method, referred to the platform coordinate x)
n   = b/a;                                  % lever ratio (nose travel / platform travel)
ks  = G*d^4/(8*Dm^3*Na);                    % main spring rate, N/m
mk  = rho*(pi*d^2/4)*(pi*Dm*(Na+2));        % spring mass (active + 2 end coils), kg
rp  = n*lbTurn*N_lb/(2*pi*ks*n^2);          % pinion radius that matches the dial, m
JL  = mL*LL^2/3;                            % long lever inertia about its pivot, kg m^2
JS  = mS*LS^2/3;                            % short lever inertia about its pivot, kg m^2
Jd  = 0.5*md*rd^2;                          % dial disc inertia, kg m^2

M_plat  = Mp;                               % platform moves with x
M_lever = 2*(JL + JS)/a^2;                  % levers rotate at x'/a
M_nose  = (mr + mk/3)*n^2;                  % nose, link, rack, 1/3 spring move at n*x'
M_dial  = Jd*(n/rp)^2;                      % dial turns at n*x'/rp
M0      = M_plat + M_lever + M_nose + M_dial;   % scale alone
Meq     = m + M0;                           % scale + person
Keq     = ks*n^2;                           % spring referred to the platform
Deq     = 2*zeta*sqrt(Keq*Meq);             % equivalent viscous damping
wn      = sqrt(Keq/Meq);                    % natural frequency, rad/s

fprintf('Main spring rate ks      = %8.1f N/m\n', ks);
fprintf('Lever ratio n = b/a      = %8.2f\n', n);
fprintf('Pinion radius rp         = %8.2f mm\n', rp*1e3);
fprintf('Meq parts: platform %.2f, levers %.2f, nose/spring %.2f, dial %.1f kg\n', ...
        M_plat, M_lever, M_nose, M_dial);
fprintf('Meq (with %g kg person)  = %8.1f kg\n', m, Meq);
fprintf('Keq                      = %8.3e N/m\n', Keq);
fprintf('Deq (zeta = %.2f)        = %8.1f N s/m\n', zeta, Deq);
fprintf('Natural frequency        = %8.2f rad/s (%.2f Hz)\n', wn, wn/(2*pi));
fprintf('Static deflection        = %8.3f mm, reading %.1f lb\n', m*g/Keq*1e3, m*g/N_lb);

%% 3. Simulation: model damping (zeta = 0.10) vs. ideal well-damped dial (zeta = 0.70)
zetas = [zeta 0.70];
tspan = linspace(0, 1.5, 3001);
X = zeros(numel(tspan), numel(zetas));
for k = 1:numel(zetas)
    Dk  = 2*zetas(k)*sqrt(Keq*Meq);
    f   = @(t, y) [y(2); (m*g - Dk*y(2) - Keq*y(1))/Meq];
    [~, y] = ode45(f, tspan, [0; 0]);
    X(:, k) = y(:, 1);
end
R = (n*X/rp)/(2*pi)*lbTurn;                 % dial reading, lb
Rss = m*g/N_lb;                             % true weight, lb

%% 4. Plots
figure('Position', [100 100 760 620]);
subplot(2,1,1);
plot(tspan, X(:,1)*1e3, 'b-', 'LineWidth', 1.5); hold on;
plot(tspan, X(:,2)*1e3, 'r--', 'LineWidth', 1.5);
plot(tspan, m*g/Keq*1e3*ones(size(tspan)), 'k:', 'LineWidth', 1.2);
grid on;
xlim([0 1.5]); xlabel('Time t (s)'); ylabel('Platform deflection x (mm)');
title(sprintf('Step response of the scale to a %g kg person', m));
legend('Model, \zeta = 0.10', 'Ideal, \zeta = 0.70', 'Steady state mg/K_{eq}', 'Location', 'southeast');

subplot(2,1,2);
plot(tspan, R(:,1), 'b-', 'LineWidth', 1.5); hold on;
plot(tspan, R(:,2), 'r--', 'LineWidth', 1.5);
plot(tspan, Rss*ones(size(tspan)), 'k:', 'LineWidth', 1.2);
grid on;
xlim([0 1.5]); xlabel('Time t (s)'); ylabel('Dial reading (lb)');
title('Dial reading after stepping on the scale');
legend('Model, \zeta = 0.10', 'Ideal, \zeta = 0.70', sprintf('True weight %.1f lb', Rss), ...
       'Location', 'southeast');

print('-dpng', '-r200', 'lab3_response.png');