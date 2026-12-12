%% ME/RBE 4322 Lab 6 - Part 2: Simscape models of System 1 and System 2
% Uyen Dao, A26 (individual work)
%
% This script builds both physical models with Simscape Foundation blocks, runs them
% and plots the results:
%   System 1 - one mass M on a spring K and a damper D to ground, step force F
%   System 2 - mass m1 on spring k1 to ground; spring k2 and damper D in parallel
%              between m1 and m2; step forces F1 on m1 and F2 on m2
% For System 2 the stiffness K, damping D and mass M are changed one at a time (four
% cases, listed in the report). Each Simscape result is checked against the state
% equations of Part 1 solved with ode45. The models are saved as lab6_system1.slx and lab6_system2.slx.
% Requires Simulink and Simscape. Press Run.

clear; clc; close all; bdclose all;

%% Parameters
S1 = struct('M', 1, 'D', 4, 'K', 100, 'F', 10, 'T', 4);            % System 1
F1 = 5;  F2 = 5;  T2 = 15;                                          % System 2 forces (N), time (s)
cases = struct( ...
    'name', {'Case 1: baseline', 'Case 2: K doubled', 'Case 3: D increased', 'Case 4: M doubled'}, ...
    'm1',   {1,   1,   1,   2  }, 'm2', {1,   1,   1,   2  }, ...
    'k1',   {100, 200, 100, 100}, 'k2', {100, 200, 100, 100}, ...
    'D',    {10,  10,  50,  10 });

%% System 1 - build, simulate, check
mdl1 = 'lab6_system1';
build_system1(mdl1, S1);
out = sim(mdl1);
t = out.x_sim.Time;  x = out.x_sim.Data(:);  v = out.v_sim.Data(:);
wn = sqrt(S1.K/S1.M);  z = S1.D/(2*sqrt(S1.K*S1.M));  wd = wn*sqrt(1 - z^2);  xss = S1.F/S1.K;
xa = xss*(1 - exp(-z*wn*t).*(cos(wd*t) + z/sqrt(1 - z^2)*sin(wd*t)));
fprintf('System 1 (Simscape): x_final = %.4f m (F/K = %.4f m), peak %.4f m, max |Simscape - analytical| = %.2e m\n', ...
    x(end), xss, max(x), max(abs(x - xa)));

newfig('System 1 - Simscape', [40 40 900 620]);
subplot(2,1,1); hold on; grid on; box on;
plot(t, x*1e3, 'LineWidth', 1.8);
plot(t(1:max(1,round(numel(t)/60)):end), xa(1:max(1,round(numel(t)/60)):end)*1e3, 'ko', 'MarkerSize', 4);
xlim([0 S1.T]); xlabel('Time t (s)'); ylabel('Displacement x (mm)');
title(sprintf('System 1 (Simscape): displacement, M = %g kg, D = %g N{\\cdot}s/m, K = %g N/m, F = %g N', ...
    S1.M, S1.D, S1.K, S1.F));
legend('Simscape model', 'Analytical solution', 'Location', 'southeast');
subplot(2,1,2); hold on; grid on; box on;
plot(t, v, 'LineWidth', 1.8, 'Color', [0.85 0.33 0.10]);
xlim([0 S1.T]); xlabel('Time t (s)'); ylabel('Velocity v (m/s)');
title('System 1 (Simscape): velocity of the mass'); legend('Simscape model', 'Location', 'northeast');

%% System 2 - build once, then change K, D and M one at a time
mdl2 = 'lab6_system2';
build_system2(mdl2, cases(1), F1, F2, T2);
R = struct('t', {}, 'x1', {}, 'x2', {}, 'v1', {}, 'v2', {});
fprintf('\nSystem 2 (Simscape), F1 = F2 = %g N\n', F1);
fprintf('%-22s %5s %5s %6s %6s %5s | %8s %8s %8s | %7s %6s %7s %6s | %8s\n', 'Case', 'm (kg)', '', 'k (N/m)', '', ...
    'D', 'x1_ss', 'x2_ss', 'x2_max', 'wn1', 'z1', 'wn2', 'z2', 'max err');
for c = 1:numel(cases)
    P = cases(c);
    set_param([mdl2 '/Mass m1'],   'mass', num2str(P.m1));
    set_param([mdl2 '/Mass m2'],   'mass', num2str(P.m2));
    set_param([mdl2 '/Spring k1'], 'spr_rate', num2str(P.k1));
    set_param([mdl2 '/Spring k2'], 'spr_rate', num2str(P.k2));
    set_param([mdl2 '/Damper D'],  'D', num2str(P.D));
    out = sim(mdl2);
    R(c).t = out.x1_sim.Time;  R(c).x1 = out.x1_sim.Data(:);  R(c).x2 = out.x2_sim.Data(:);
    R(c).v1 = out.v1_sim.Data(:);  R(c).v2 = out.v2_sim.Data(:);
    % check against the Part 1 state equations (ode45)
    f = @(tt, s) [ s(3)/P.m1; s(4)/P.m2 - s(3)/P.m1;
                   F1 - P.k1*s(1) + P.k2*s(2) + P.D*(s(4)/P.m2 - s(3)/P.m1);
                   F2 - P.k2*s(2) - P.D*(s(4)/P.m2 - s(3)/P.m1) ];
    [tt, Y] = ode45(f, [0 T2], zeros(4,1), odeset('RelTol', 1e-9, 'AbsTol', 1e-11));
    [tu, iu] = unique(R(c).t);
    err = max(abs([interp1(tt, Y(:,1), tu) - R(c).x1(iu); interp1(tt, Y(:,1) + Y(:,2), tu) - R(c).x2(iu)]));
    A = [0 0 1/P.m1 0; 0 0 -1/P.m1 1/P.m2; -P.k1 P.k2 -P.D/P.m1 P.D/P.m2; 0 -P.k2 P.D/P.m1 -P.D/P.m2];
    lam = eig(A);  lam = sort_modes(lam);
    fprintf('%-22s %5g %5g %6g %6g %5g | %8.4f %8.4f %8.4f | %7.2f %6.3f %7.2f %6.3f | %8.1e\n', P.name, ...
        P.m1, P.m2, P.k1, P.k2, P.D, R(c).x1(end), R(c).x2(end), max(R(c).x2), ...
        abs(lam(1)), -real(lam(1))/abs(lam(1)), abs(lam(2)), -real(lam(2))/abs(lam(2)), err);
end
fprintf('(x in m; wn in rad/s; mode 1 = slow mode, mode 2 = fast mode; max err = |Simscape - ode45| in m)\n');

% Displacements of both masses for every case
newfig('System 2 - displacements', [60 60 1100 700]);
for c = 1:numel(cases)
    subplot(2,2,c); hold on; grid on; box on;
    plot(R(c).t, R(c).x1*1e3, 'LineWidth', 1.6); plot(R(c).t, R(c).x2*1e3, 'LineWidth', 1.6);
    xlim([0 T2]); ylim([0 300]); xlabel('Time t (s)'); ylabel('Displacement (mm)');
    title({cases(c).name, sprintf('m = %g kg, k = %g N/m, D = %g N{\\cdot}s/m', cases(c).m1, cases(c).k1, cases(c).D)});
    legend('Mass 1, x_1', 'Mass 2, x_2', 'Location', 'northeast');
end
% Velocities of both masses for every case
newfig('System 2 - velocities', [80 80 1100 700]);
for c = 1:numel(cases)
    subplot(2,2,c); hold on; grid on; box on;
    plot(R(c).t, R(c).v1, 'LineWidth', 1.6); plot(R(c).t, R(c).v2, 'LineWidth', 1.6);
    xlim([0 T2]); ylim([-1 1]); xlabel('Time t (s)'); ylabel('Velocity (m/s)');
    title(sprintf('%s', cases(c).name));
    legend('Mass 1, v_1', 'Mass 2, v_2', 'Location', 'northeast');
end
% Mass 2 displacement, all cases on one plot
newfig('System 2 - comparison', [100 100 900 450]);
hold on; grid on; box on;
for c = 1:numel(cases), plot(R(c).t, R(c).x2*1e3, 'LineWidth', 1.6); end
xlim([0 T2]); xlabel('Time t (s)'); ylabel('Displacement of mass 2, x_2 (mm)');
title('System 2: effect of K, D and M on the displacement of mass 2');
legend({cases.name}, 'Location', 'northeast');

% Restore the baseline values and save both models
set_param([mdl2 '/Mass m1'], 'mass', '1');  set_param([mdl2 '/Mass m2'], 'mass', '1');
set_param([mdl2 '/Spring k1'], 'spr_rate', '100');  set_param([mdl2 '/Spring k2'], 'spr_rate', '100');
set_param([mdl2 '/Damper D'], 'D', '10');
save_system(mdl1);  save_system(mdl2);
open_system(mdl1);  open_system(mdl2);
fprintf('\nSaved %s.slx and %s.slx in %s\n', mdl1, mdl2, pwd);

%% ---------------- Local functions ----------------
function lam = sort_modes(lam)
    lam = lam(imag(lam) > 1e-9);
    [~, k] = sort(abs(lam));  lam = lam(k);
    if numel(lam) < 2, lam(end+1:2) = NaN; end
end

function h = blk(mdl, lib, name, pos, varargin)
    h = add_block(lib, [mdl '/' name], 'Position', pos, varargin{:});
end

function ph = lc(h, k), s = get_param(h, 'PortHandles'); ph = s.LConn(k); end
function ph = rc(h, k), s = get_param(h, 'PortHandles'); ph = s.RConn(k); end
function ph = inp(h),   s = get_param(h, 'PortHandles'); ph = s.Inport(1); end
function ph = outp(h),  s = get_param(h, 'PortHandles'); ph = s.Outport(1); end

function wire(mdl, a, b)
    add_line(mdl, a, b, 'autorouting', 'smart');
end


function output_chain(mdl, name, sensorPort, unit, x, y)
    % PS-Simulink converter -> To Workspace block (variable name_sim in the output object)
    hC = blk(mdl, 'nesl_utility/PS-Simulink Converter', ['PS-S ' name], [x y-10 x+40 y+10], 'ShowName', 'off');
    set_param(hC, 'Unit', unit);
    hW = blk(mdl, 'simulink/Sinks/To Workspace', [name ' to workspace'], [x+80 y-10 x+160 y+10], ...
        'VariableName', [name '_sim'], 'SaveFormat', 'Timeseries', 'MaxDataPoints', 'inf', 'ShowName', 'off');
    wire(mdl, sensorPort, lc(hC, 1));
    wire(mdl, outp(hC), inp(hW));
end

function force_input(mdl, tag, F, node, xm)
    % Constant -> Simulink-PS converter -> Ideal Force Source (R on the mass node, C on its own ground)
    hC  = blk(mdl, 'simulink/Sources/Constant', ['Force ' tag ' (N)'], [xm-80 445 xm-40 475], 'Value', num2str(F));
    hSP = blk(mdl, 'nesl_utility/Simulink-PS Converter', ['S-PS ' tag], [xm-20 445 xm+20 475], 'ShowName', 'off');
    set_param(hSP, 'Unit', 'N');
    hFS = blk(mdl, 'fl_lib/Mechanical/Mechanical Sources/Ideal Force Source', ['Force source ' tag], ...
        [xm+50 360 xm+100 400]);
    hG  = blk(mdl, 'fl_lib/Mechanical/Translational Elements/Mechanical Translational Reference', ...
        ['Ground ' tag], [xm+67 430 xm+107 460], 'ShowName', 'off');
    wire(mdl, outp(hC), inp(hSP));
    wire(mdl, rc(hSP, 1), rc(hFS, 1));               % physical signal S of the force source
    wire(mdl, rc(hFS, 2), lc(hG, 1));                % C to ground
    wire(mdl, lc(hFS, 1), node);                     % R to the mass
end

function motion_output(mdl, tag, node, xm)
    % Ideal Translational Motion Sensor above the mass (R on the mass, C on its own ground)
    hX = blk(mdl, 'fl_lib/Mechanical/Mechanical Sensors/Ideal Translational Motion Sensor', ...
        ['Motion sensor ' tag], [xm+15 140 xm+65 220]);
    hG = blk(mdl, 'fl_lib/Mechanical/Translational Elements/Mechanical Translational Reference', ...
        ['Ground sensor ' tag], [xm+100 120 xm+140 150], 'ShowName', 'off');
    wire(mdl, lc(hX, 1), node);
    wire(mdl, rc(hX, 1), lc(hG, 1));
    output_chain(mdl, ['v' tag(2:end)], rc(hX, 2), 'm/s', xm+130, 180);
    output_chain(mdl, ['x' tag(2:end)], rc(hX, 3), 'm',   xm+130, 205);
end

function new_model(mdl, T)
    if bdIsLoaded(mdl), close_system(mdl, 0); end
    if exist([mdl '.slx'], 'file'), delete([mdl '.slx']); end
    new_system(mdl); load_system(mdl);
    set_param(mdl, 'StopTime', num2str(T), 'Solver', 'ode23t', 'RelTol', '1e-6', ...
        'MaxStep', '0.002', 'ReturnWorkspaceOutputs', 'on');
    % Note: Simulink.BlockDiagram.arrangeSystem is NOT used. In testing it re-routed the
    % physical lines of System 2 and disconnected spring k1/k2 from mass m1.
end

function build_system1(mdl, P)
    new_model(mdl, P.T);
    lib = 'fl_lib/Mechanical/Translational Elements/';
    hSC = blk(mdl, 'nesl_utility/Solver Configuration', 'Solver Configuration', [20 350 80 380]);
    hG  = blk(mdl, [lib 'Mechanical Translational Reference'], 'Ground', [125 380 165 410], 'ShowName', 'off');
    hK  = blk(mdl, [lib 'Translational Spring'], 'Spring K', [160 235 220 265], 'spr_rate', num2str(P.K));
    hD  = blk(mdl, [lib 'Translational Damper'], 'Damper D', [160 335 220 365], 'D', num2str(P.D));
    hM  = blk(mdl, [lib 'Mass'], 'Mass M', [300 315 360 365], 'mass', num2str(P.M));
    nM  = lc(hM, 1);  gnd = lc(hG, 1);
    wire(mdl, rc(hSC, 1), gnd);
    wire(mdl, lc(hK, 1), gnd);  wire(mdl, rc(hK, 1), nM);      % K: ground - mass
    wire(mdl, lc(hD, 1), gnd);  wire(mdl, rc(hD, 1), nM);      % D: ground - mass
    force_input(mdl, 'F', P.F, nM, 370);                       % step force F on the mass
    % motion sensor and outputs x_sim, v_sim
    hX  = blk(mdl, 'fl_lib/Mechanical/Mechanical Sensors/Ideal Translational Motion Sensor', ...
        'Motion sensor', [345 140 395 220]);
    hGX = blk(mdl, [lib 'Mechanical Translational Reference'], 'Ground sensor', [430 120 470 150], 'ShowName', 'off');
    wire(mdl, lc(hX, 1), nM);  wire(mdl, rc(hX, 1), lc(hGX, 1));
    output_chain(mdl, 'v', rc(hX, 2), 'm/s', 460, 180);
    output_chain(mdl, 'x', rc(hX, 3), 'm',   460, 205);
end

function build_system2(mdl, P, F1, F2, T)
    new_model(mdl, T);
    lib = 'fl_lib/Mechanical/Translational Elements/';
    hSC = blk(mdl, 'nesl_utility/Solver Configuration', 'Solver Configuration', [20 315 80 345]);
    hG  = blk(mdl, [lib 'Mechanical Translational Reference'], 'Ground', [105 345 145 375], 'ShowName', 'off');
    hK1 = blk(mdl, [lib 'Translational Spring'], 'Spring k1', [140 285 200 315], 'spr_rate', num2str(P.k1));
    hM1 = blk(mdl, [lib 'Mass'], 'Mass m1', [310 315 370 365], 'mass', num2str(P.m1));
    hK2 = blk(mdl, [lib 'Translational Spring'], 'Spring k2', [570 235 630 265], 'spr_rate', num2str(P.k2));
    hDd = blk(mdl, [lib 'Translational Damper'], 'Damper D', [570 335 630 365], 'D', num2str(P.D));
    hM2 = blk(mdl, [lib 'Mass'], 'Mass m2', [700 315 760 365], 'mass', num2str(P.m2));
    gnd = lc(hG, 1);  n1 = lc(hM1, 1);  n2 = lc(hM2, 1);
    wire(mdl, rc(hSC, 1), gnd);
    wire(mdl, lc(hK1, 1), gnd);  wire(mdl, rc(hK1, 1), n1);        % k1: ground - m1
    wire(mdl, lc(hK2, 1), n1);   wire(mdl, rc(hK2, 1), n2);        % k2: m1 - m2
    wire(mdl, lc(hDd, 1), n1);   wire(mdl, rc(hDd, 1), n2);        % D : m1 - m2
    force_input(mdl, 'F1', F1, n1, 370);                     % F1 on m1
    force_input(mdl, 'F2', F2, n2, 760);                     % F2 on m2
    motion_output(mdl, 'm1', n1, 340);                        % outputs x1_sim, v1_sim
    motion_output(mdl, 'm2', n2, 730);                        % outputs x2_sim, v2_sim
end

function f = newfig(name, pos)
    % White figure with dark text, also when MATLAB Online uses the dark theme (R2025a+)
    f = figure('Name', name, 'Color', 'w', 'Position', pos);
    try, theme(f, 'light'); catch, end
    try, set(f, 'defaultAxesToolbarVisible', 'off'); catch, end   % no axes toolbar in screenshots
end
