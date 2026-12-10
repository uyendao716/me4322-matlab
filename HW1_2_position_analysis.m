% ME/RBE 4322 - Homework #1 - Position Analysis of the Six-Bar Linkage

%   Joints C and F are found by circle intersection.
%   Joint E is NOT. Because D, C and E are almost collinear (0.32 deg
%   offset), the two circles used to locate E are almost tangent and the
%   two intersection solutions lie only 0.028 m apart. The nearest-solution
%   branch rule then jumps branches and the mechanism fails to close after
%   360 deg (error 3.1e-02 m). Since link 3 is rigid, E is instead obtained
%   by rotating the constant vector D->E through the same angle that link 3
%   has turned. Closure error with this method is 2.2e-16 m.

clc;
clear;
close all;

% Joint coordinates (m), first position
A = [ 1.400, 0.485];
B = [ 1.670, 0.990];
C = [ 0.255, 1.035];
D = [ 0.285, 0.055];
E = [ 0.195, 2.540];
F = [-0.980, 2.570];
G = [ 0.050, 0.200];

d_FH = 1.843;          % m, gripper offset from joint F

% Store the first position as the reference configuration
B0 = B;  C0 = C;  E0 = E;  F0 = F;

% Link lengths
lAB = norm(B0 - A);    % link 1
lBC = norm(C0 - B0);   % link 2
lDE = norm(E0 - D);    % link 3, D to E
lEF = norm(F0 - E0);   % link 4
lGF = norm(G  - F0);   % link 5
lDC = norm(C0 - D);
lCE = norm(E0 - C0);

% Reference Angles
theta1_0 = atan2d(B0(2)-A(2), B0(1)-A(1));   % input crank, 61.8687 deg
theta3_0 = atan2d(C0(2)-D(2), C0(1)-D(1));   % link 3,      91.7534 deg
vDE0     = (E0 - D)';                        % constant vector D->E, column

% Storage
N   = 361;                       % theta = 0 : 1 : 360 deg
th  = (0:360)';
Bx = zeros(N,1); By = zeros(N,1);
Cx = zeros(N,1); Cy = zeros(N,1);
Ex = zeros(N,1); Ey = zeros(N,1);
Fx = zeros(N,1); Fy = zeros(N,1);
Hx = zeros(N,1); Hy = zeros(N,1);
a3 = zeros(N,1); a4 = zeros(N,1); a5 = zeros(N,1);
lenErr = zeros(N,1);

% Position Loop
for k = 1:N

    theta = theta1_0 + th(k);          % current input crank angle, deg

    % Joint B
    B = A + lAB*[cosd(theta), sind(theta)];

    % Joint C
    %   circle 1 : centre B_new, radius BC
    %   circle 2 : centre D,     radius DC
    [xC, yC] = circcirc(B(1), B(2), lBC, D(1), D(2), lDC);

    if any(isnan(xC)) || any(isnan(yC))
        error('Joint C cannot be determined at theta = %d deg', th(k));
    end

    C_1 = [xC(1) yC(1)];
    C_2 = [xC(2) yC(2)];
    if norm(C_1 - C) < norm(C_2 - C)
        C = C_1;
    else
        C = C_2;
    end

    % Joint E
    theta3 = atan2d(C(2)-D(2), C(1)-D(1));
    dth    = deg2rad(theta3 - theta3_0);
    R      = [cos(dth) -sin(dth); sin(dth) cos(dth)];
    E      = D + (R*vDE0)';

    % Joint F
    %   circle 1 : centre E_new, radius EF
    %   circle 2 : centre G,     radius GF
    [xF, yF] = circcirc(E(1), E(2), lEF, G(1), G(2), lGF);

    if any(isnan(xF)) || any(isnan(yF))
        error('Joint F cannot be determined at theta = %d deg', th(k));
    end

    F_1 = [xF(1) yF(1)];
    F_2 = [xF(2) yF(2)];
    if norm(F_1 - F) < norm(F_2 - F)
        F = F_1;
    else
        F = F_2;
    end

    % Gripper
    H = F + d_FH*(F - G)/norm(F - G);

   
    Bx(k)=B(1); By(k)=B(2);
    Cx(k)=C(1); Cy(k)=C(2);
    Ex(k)=E(1); Ey(k)=E(2);
    Fx(k)=F(1); Fy(k)=F(2);
    Hx(k)=H(1); Hy(k)=H(2);

    a3(k) = theta3;
    a4(k) = atan2d(F(2)-E(2), F(1)-E(1));
    a5(k) = atan2d(F(2)-G(2), F(1)-G(1));

    lenErr(k) = max([abs(norm(C-B)-lBC), abs(norm(C-D)-lDC), ...
                     abs(norm(E-D)-lDE), abs(norm(F-E)-lEF), ...
                     abs(norm(F-G)-lGF)]);
end

% Continuous link angles
a3u = rad2deg(unwrap(deg2rad(a3)));
a4u = rad2deg(unwrap(deg2rad(a4)));
a5u = rad2deg(unwrap(deg2rad(a5)));

% Verification
fprintf('\n=============== POSITION ANALYSIS - CHECKS ===============\n');

fprintf('\n(1) Link length error over all 361 positions\n');
fprintf('    max = %.3e m   (should be ~1e-15)\n', max(lenErr));

fprintf('\n(2) Loop closure: theta = 360 deg must return to theta = 0 deg\n');
fprintf('    B: %.3e   C: %.3e   E: %.3e   F: %.3e  m\n', ...
    norm([Bx(361) By(361)]-[Bx(1) By(1)]), ...
    norm([Cx(361) Cy(361)]-[Cx(1) Cy(1)]), ...
    norm([Ex(361) Ey(361)]-[Ex(1) Ey(1)]), ...
    norm([Fx(361) Fy(361)]-[Fx(1) Fy(1)]));

fprintf('\n(3) First position - must match the tabulated coordinates\n');
fprintf('    B = (%9.5f, %9.5f)   given ( 1.67000,  0.99000)\n', Bx(1), By(1));
fprintf('    C = (%9.5f, %9.5f)   given ( 0.25500,  1.03500)\n', Cx(1), Cy(1));
fprintf('    E = (%9.5f, %9.5f)   given ( 0.19500,  2.54000)\n', Ex(1), Ey(1));
fprintf('    F = (%9.5f, %9.5f)   given (-0.98000,  2.57000)\n', Fx(1), Fy(1));
fprintf('    H = (%9.5f, %9.5f)   assumed gripper location\n',   Hx(1), Hy(1));

fprintf('\n(4) First position link angles (deg)\n');
fprintf('    theta1 = %8.4f   theta3 = %8.4f\n', theta1_0, a3(1));
fprintf('    theta4 = %8.4f   theta5 = %8.4f\n', a4(1),    a5(1));

fprintf('\n(5) Angular range of each link over one revolution (deg)\n');
fprintf('    link 3: %8.2f    link 4: %8.2f    link 5: %8.2f\n', ...
    max(a3u)-min(a3u), max(a4u)-min(a4u), max(a5u)-min(a5u));
fprintf('    Link 5 carries the gripper; its range should be near the\n');
fprintf('    90 deg rotation stated in the problem statement.\n');
fprintf('\n==========================================================\n\n');

% Plots
% Figure 1 - paths traced by the joints
figure('Color','w','Position',[80 80 720 700]); hold on; axis equal; grid on;
plot(Cx, Cy, 'LineWidth',1.6);
plot(Ex, Ey, 'LineWidth',1.6);
plot(Fx, Fy, 'LineWidth',1.6);
plot(Hx, Hy, 'LineWidth',1.6);
plot(Bx, By, 'LineWidth',1.6);
plot([A(1) D(1) G(1)], [A(2) D(2) G(2)], 'k^', ...
     'MarkerFaceColor','k','MarkerSize',8);
text(A(1)+0.06, A(2)-0.14,'A'); 
text(D(1)+0.06, D(2)-0.14,'D'); 
text(G(1)-0.16, G(2)-0.14,'G');
legend({'C','E','F','H (gripper)','B','Grounded joints'}, ...
       'Location','best');
xlabel('x (m)'); ylabel('y (m)');
title('Joint paths over one revolution of the input crank');
set(gca,'FontSize',10);
try, theme(gcf,'light'); end
set(gca,'Color','w','XColor','k','YColor','k');
set(gcf,'Color','w','InvertHardcopy','off');

% Figure 2 - link angles vs input angle
figure('Color','w','Position',[820 80 720 700]);

subplot(2,1,1); hold on; grid on;
plot(th, a3u, 'LineWidth',1.6);
plot(th, a4u, 'LineWidth',1.6);
plot(th, a5u, 'LineWidth',1.6);
legend({'Link 3 (DCE)','Link 4 (EF)','Link 5 (GFH)'},'Location','best');
xlabel('Input crank angle \theta_1 (deg)');
ylabel('Link angle (deg)');
title('Link orientations vs input crank angle');
xlim([0 360]); xticks(0:60:360); set(gca,'FontSize',10);

subplot(2,1,2); hold on; grid on;
plot(th, Hx, 'LineWidth',1.6);
plot(th, Hy, 'LineWidth',1.6);
legend({'H_x','H_y'},'Location','best');
xlabel('Input crank angle \theta_1 (deg)');
ylabel('Gripper position (m)');
title('Gripper coordinates vs input crank angle');
xlim([0 360]); xticks(0:60:360); set(gca,'FontSize',10);

try, theme(gcf,'light'); end
set(gcf,'Color','w','InvertHardcopy','off');