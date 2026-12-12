%% ME/RBE 4322 Lab 6 - Part 1: System response in MATLAB (state equations + ode45)
% Uyen Dao, A26 (individual work)
%
% Three lumped models are written as first-order state equations and solved with
% ode45. Every result is checked against the analytical solution or steady state.
%   1. System 1 - single mass-spring-damper, step force          (Fig. 1)
%   2. System 2 - two masses, two springs and one damper, steps   (Fig. 2)
%      (the same equations are used to check the Simscape model of Part 2)
%   3. Permanent-magnet DC motor, step voltage                    (Fig. 3)
% Press Run: results are printed in the Command Window and three figures open.

clear; clc; close all;
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);

%% 1. System 1 - mass-spring-damper:  M x'' + D x' + K x = F0,  x(0) = 0, x'(0) = 0
M = 1;  D = 4;  K = 100;  F0 = 10;              % kg, N*s/m, N/m, N
f1 = @(t, s) [s(2); (F0 - D*s(2) - K*s(1))/M];  % s = [x; v]
t1 = linspace(0, 4, 2001);
[~, S1] = ode45(f1, t1, [0; 0], opts);
wn = sqrt(K/M);  zeta = D/(2*sqrt(K*M));  wd = wn*sqrt(1 - zeta^2);  xss = F0/K;
xa = xss*(1 - exp(-zeta*wn*t1).*(cos(wd*t1) + zeta/sqrt(1 - zeta^2)*sin(wd*t1)));
OS = 100*(max(S1(:,1)) - xss)/xss;
ts = t1(find(abs(S1(:,1)' - xss) > 0.02*xss, 1, 'last') + 1);
fprintf('System 1 (M = %g kg, D = %g N s/m, K = %g N/m, F0 = %g N)\n', M, D, K, F0);
fprintf('  wn = %.2f rad/s, zeta = %.3f, x_ss = %.4f m\n', wn, zeta, xss);
fprintf('  overshoot %.1f %% (theory %.1f %%), 2 %% settling time %.2f s (theory 4/(zeta*wn) = %.2f s)\n', ...
    OS, 100*exp(-zeta*pi/sqrt(1 - zeta^2)), ts, 4/(zeta*wn));
fprintf('  max |ode45 - analytical| = %.2e m\n\n', max(abs(S1(:,1)' - xa)));

newfig('Fig. 1  System 1 - mass-spring-damper', [60 60 900 620]);
subplot(2,1,1); hold on; grid on; box on;
plot(t1, S1(:,1)*1e3, 'LineWidth', 1.8);
plot(t1(1:40:end), xa(1:40:end)*1e3, 'ko', 'MarkerSize', 4);
plot([0 4], xss*1e3*[1 1], 'k--', 'LineWidth', 1);
xlim([0 4]); xlabel('Time t (s)'); ylabel('Displacement x (mm)');
title('System 1: displacement of the mass for a 10 N step force');
legend('ode45 solution', 'Analytical solution', 'Steady state F_0/K', 'Location', 'southeast');
subplot(2,1,2); hold on; grid on; box on;
plot(t1, S1(:,2), 'LineWidth', 1.8, 'Color', [0.85 0.33 0.10]);
xlim([0 4]); xlabel('Time t (s)'); ylabel('Velocity v (m/s)');
title('System 1: velocity of the mass'); legend('ode45 solution', 'Location', 'northeast');

%% 2. System 2 - two masses: k1 from ground to m1; k2 and D in parallel between m1 and m2
% States from the bond graph: q1 = x1 (k1 deflection), q2 = x2 - x1 (k2 deflection), p1, p2
m1 = 1;  m2 = 1;  k1 = 100;  k2 = 100;  D2 = 10;  F1 = 5;  F2 = 5;
f2 = @(t, s) [ s(3)/m1;
               s(4)/m2 - s(3)/m1;
               F1 - k1*s(1) + k2*s(2) + D2*(s(4)/m2 - s(3)/m1);
               F2 - k2*s(2) - D2*(s(4)/m2 - s(3)/m1) ];
t2 = linspace(0, 15, 6001);
[~, S2] = ode45(f2, t2, [0; 0; 0; 0], opts);
x1 = S2(:,1);  x2 = S2(:,1) + S2(:,2);  v1 = S2(:,3)/m1;  v2 = S2(:,4)/m2;
A2 = [0 0 1/m1 0; 0 0 -1/m1 1/m2; -k1 k2 -D2/m1 D2/m2; 0 -k2 D2/m1 -D2/m2];
lam = eig(A2);  lam = lam(imag(lam) > 0);  [~, ix] = sort(abs(lam));  lam = lam(ix);
fprintf('System 2 (m1 = m2 = %g kg, k1 = k2 = %g N/m, D = %g N s/m, F1 = F2 = %g N)\n', m1, k1, D2, F1);
fprintf('  steady state: x1 = %.4f m (theory %.4f), x2 = %.4f m (theory %.4f)\n', x1(end), (F1+F2)/k1, ...
    x2(end), (F1+F2)/k1 + F2/k2);
for i = 1:numel(lam)
    fprintf('  mode %d: wn = %.2f rad/s, zeta = %.3f\n', i, abs(lam(i)), -real(lam(i))/abs(lam(i)));
end
fprintf('  peak x2 = %.4f m at t = %.2f s\n\n', max(x2), t2(find(x2 == max(x2), 1)));

newfig('Fig. 2  System 2 - two masses', [80 80 900 620]);
subplot(2,1,1); hold on; grid on; box on;
plot(t2, x1*1e3, 'LineWidth', 1.8); plot(t2, x2*1e3, 'LineWidth', 1.8);
xlim([0 15]); xlabel('Time t (s)'); ylabel('Displacement (mm)');
title('System 2: displacement of each mass (F_1 = F_2 = 5 N steps)');
legend('Mass 1, x_1', 'Mass 2, x_2', 'Location', 'southeast');
subplot(2,1,2); hold on; grid on; box on;
plot(t2, v1, 'LineWidth', 1.8); plot(t2, v2, 'LineWidth', 1.8);
xlim([0 15]); xlabel('Time t (s)'); ylabel('Velocity (m/s)');
title('System 2: velocity of each mass'); legend('Mass 1, v_1', 'Mass 2, v_2', 'Location', 'northeast');

%% 3. Permanent-magnet DC motor:  L di/dt = V - R i - Ke w,  J dw/dt = Kt i - B w
R = 2;  L = 0.5e-3;  Kt = 0.01;  Ke = 0.01;  J = 1e-6;  B = 1e-6;  V0 = 6;
f3 = @(t, s) [(V0 - R*s(1) - Ke*s(2))/L; (Kt*s(1) - B*s(2))/J];   % s = [i; w]
t3 = linspace(0, 0.15, 6001);
[~, S3] = ode45(f3, t3, [0; 0], opts);
wss = Kt*V0/(R*B + Kt*Ke);  iss = B*wss/Kt;
fprintf('DC motor (R = %g ohm, L = %g mH, Kt = Ke = %g, J = B = %g, V0 = %g V)\n', R, L*1e3, Kt, J, V0);
fprintf('  steady speed %.0f rpm (theory %.0f rpm), steady current %.3f A (theory %.3f A)\n', ...
    S3(end,2)*60/(2*pi), wss*60/(2*pi), S3(end,1), iss);
fprintf('  peak current %.2f A, electrical time constant L/R = %.2f ms, mechanical time constant %.1f ms\n', ...
    max(S3(:,1)), 1e3*L/R, 1e3*J*R/(R*B + Kt*Ke));

newfig('Fig. 3  DC motor', [100 100 900 620]);
subplot(2,1,1); hold on; grid on; box on;
plot(t3*1e3, S3(:,1), 'LineWidth', 1.8);
xlim([0 150]); xlabel('Time t (ms)'); ylabel('Armature current i (A)');
title('DC motor: armature current for a 6 V step'); legend('ode45 solution', 'Location', 'northeast');
subplot(2,1,2); hold on; grid on; box on;
plot(t3*1e3, S3(:,2)*60/(2*pi), 'LineWidth', 1.8, 'Color', [0.85 0.33 0.10]);
plot([0 150], wss*60/(2*pi)*[1 1], 'k--', 'LineWidth', 1);
xlim([0 150]); xlabel('Time t (ms)'); ylabel('Shaft speed (rpm)');
title('DC motor: shaft speed'); legend('ode45 solution', 'Steady state', 'Location', 'southeast');

%% ---------------- Local function ----------------
function f = newfig(name, pos)
    % White figure with dark text, also when MATLAB Online uses the dark theme (R2025a+)
    f = figure('Name', name, 'Color', 'w', 'Position', pos);
    try, theme(f, 'light'); catch, end
    try, set(f, 'defaultAxesToolbarVisible', 'off'); catch, end   % no axes toolbar in screenshots
end
