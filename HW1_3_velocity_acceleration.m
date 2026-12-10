% ME/RBE 4322 - Homework #1
% Position, Velocity and Acceleration Analysis of the Six-Bar Linkage
%
% Runs the full 360 deg revolution of the input crank and reports the
% first-position results together with the plots required by the handout.
%
% METHOD NOTES
%  - Joints C and F are located by circle intersection; joint E is obtained
%    by rigid-body rotation of link 3 because D, C and E are nearly
%    collinear (0.32 deg) and the circles used to find E are nearly tangent.
%  - The velocity and acceleration relations are the standard relative
%    (cross-product) equations. Each pair of unknowns appears LINEARLY, so
%    the 2x2 systems are assembled and solved directly instead of with the
%    symbolic toolbox. This is mathematically identical but runs in a
%    fraction of the time over 361 positions. The vector forms of the
%    equations are given in the report.

clc;
clear;
close all;

%% ---------------- GIVEN DATA ----------------
A = [ 1.400, 0.485];
B = [ 1.670, 0.990];
C = [ 0.255, 1.035];
D = [ 0.285, 0.055];
E = [ 0.195, 2.540];
F = [-0.980, 2.570];
G = [ 0.050, 0.200];

d_FH = 1.843;                 % m, gripper offset from joint F

nParts = 12500;               % parts per production run
nHours = 9;                   % hours per production run

B0 = B; C0 = C; E0 = E; F0 = F;

lAB = norm(B0 - A);
lBC = norm(C0 - B0);
lDE = norm(E0 - D);
lEF = norm(F0 - E0);
lGF = norm(G  - F0);
lDC = norm(C0 - D);           % not tabulated
lCE = norm(E0 - C0);          % not tabulated

Tcycle = nHours*3600/nParts;          % s per part = s per revolution
omega1 = 2*pi/Tcycle;                 % rad/s, constant
alpha1 = 0;                           % rad/s^2, constant-speed assumption

theta1_0 = atan2d(B0(2)-A(2), B0(1)-A(1));
theta3_0 = atan2d(C0(2)-D(2), C0(1)-D(1));
vDE0     = (E0 - D)';

N  = 361;
th = (0:360)';

Bx=zeros(N,1); By=zeros(N,1); Cx=zeros(N,1); Cy=zeros(N,1);
Ex=zeros(N,1); Ey=zeros(N,1); Fx=zeros(N,1); Fy=zeros(N,1);
Hx=zeros(N,1); Hy=zeros(N,1);

w2=zeros(N,1); w3=zeros(N,1); w4=zeros(N,1); w5=zeros(N,1);
al2=zeros(N,1); al3=zeros(N,1); al4=zeros(N,1); al5=zeros(N,1);

vB=zeros(N,2); vC=zeros(N,2); vE=zeros(N,2); vF=zeros(N,2); vH=zeros(N,2);
aB=zeros(N,2); aC=zeros(N,2); aE=zeros(N,2); aF=zeros(N,2); aH=zeros(N,2);
aS=zeros(N,10);               % [aS1x aS1y aS2x aS2y ... aS5x aS5y]

resid=zeros(N,2);             % closure residuals of the two loops

%% Main Loop
for k = 1:N

    % Pos
    theta = theta1_0 + th(k);
    B = A + lAB*[cosd(theta), sind(theta)];

    [xC,yC] = circcirc(B(1),B(2),lBC, D(1),D(2),lDC);
    if any(isnan(xC)), error('Joint C undefined at theta = %d',th(k)); end
    C1=[xC(1) yC(1)]; C2=[xC(2) yC(2)];
    if norm(C1-C) < norm(C2-C), C = C1; else, C = C2; end

    theta3 = atan2d(C(2)-D(2), C(1)-D(1));
    dth    = deg2rad(theta3 - theta3_0);
    R      = [cos(dth) -sin(dth); sin(dth) cos(dth)];
    E      = D + (R*vDE0)';

    [xF,yF] = circcirc(E(1),E(2),lEF, G(1),G(2),lGF);
    if any(isnan(xF)), error('Joint F undefined at theta = %d',th(k)); end
    F1=[xF(1) yF(1)]; F2=[xF(2) yF(2)];
    if norm(F1-F) < norm(F2-F), F = F1; else, F = F2; end

    H = F + d_FH*(F - G)/norm(F - G);

    rBA = B - A;   rCB = C - B;   rCD = C - D;
    rED = E - D;   rFE = F - E;   rFG = F - G;   rHG = H - G;

    % Vel
    % Loop 1:  vB + w2 x rCB = w3 x rCD
    vB_k = crossZ(omega1, rBA);
    W    = solve2(rCB, rCD, -vB_k);
    w2(k)= W(1);   w3(k) = W(2);

    vC_k = crossZ(w3(k), rCD);
    vE_k = crossZ(w3(k), rED);

    % Loop 2:  vE + w4 x rFE = w5 x rFG
    W    = solve2(rFE, rFG, -vE_k);
    w4(k)= W(1);   w5(k) = W(2);

    vF_k = crossZ(w5(k), rFG);
    vH_k = crossZ(w5(k), rHG);

    % Acc
    aB_k = crossZ(alpha1, rBA) - omega1^2*rBA;

    % Loop 1:  aB + a2 x rCB - w2^2 rCB = a3 x rCD - w3^2 rCD
    rhs  = -aB_k + w2(k)^2*rCB - w3(k)^2*rCD;
    AL   = solve2(rCB, rCD, rhs);
    al2(k)=AL(1);  al3(k)=AL(2);

    aC_k = crossZ(al3(k), rCD) - w3(k)^2*rCD;
    aE_k = crossZ(al3(k), rED) - w3(k)^2*rED;

    % Loop 2:  aE + a4 x rFE - w4^2 rFE = a5 x rFG - w5^2 rFG
    rhs  = -aE_k + w4(k)^2*rFE - w5(k)^2*rFG;
    AL   = solve2(rFE, rFG, rhs);
    al4(k)=AL(1);  al5(k)=AL(2);

    aF_k = crossZ(al5(k), rFG) - w5(k)^2*rFG;
    aH_k = crossZ(al5(k), rHG) - w5(k)^2*rHG;

   
    S1 = (A+B)/2;   S2 = (B+C)/2;   S3 = (D+E)/2;
    S4 = (E+F)/2;   S5 = (G+H)/2;

    aS1 = crossZ(alpha1,S1-A) - omega1^2*(S1-A);
    aS2 = aB_k + crossZ(al2(k),S2-B) - w2(k)^2*(S2-B);
    aS3 = crossZ(al3(k),S3-D) - w3(k)^2*(S3-D);
    aS4 = aE_k + crossZ(al4(k),S4-E) - w4(k)^2*(S4-E);
    aS5 = crossZ(al5(k),S5-G) - w5(k)^2*(S5-G);

    
    resid(k,1) = norm( (vB_k + crossZ(w2(k),rCB)) - crossZ(w3(k),rCD) );
    resid(k,2) = norm( (aB_k + crossZ(al2(k),rCB) - w2(k)^2*rCB) ...
                     - (crossZ(al3(k),rCD) - w3(k)^2*rCD) );

   
    Bx(k)=B(1); By(k)=B(2); Cx(k)=C(1); Cy(k)=C(2);
    Ex(k)=E(1); Ey(k)=E(2); Fx(k)=F(1); Fy(k)=F(2);
    Hx(k)=H(1); Hy(k)=H(2);

    vB(k,:)=vB_k; vC(k,:)=vC_k; vE(k,:)=vE_k; vF(k,:)=vF_k; vH(k,:)=vH_k;
    aB(k,:)=aB_k; aC(k,:)=aC_k; aE(k,:)=aE_k; aF(k,:)=aF_k; aH(k,:)=aH_k;
    aS(k,:) = [aS1 aS2 aS3 aS4 aS5];
end

% First Position 
fprintf('\n========== VELOCITY AND ACCELERATION - FIRST POSITION ==========\n');
fprintf('\nInput: %d parts in %d h  ->  T = %.5f s/rev\n', nParts, nHours, Tcycle);
fprintf('       omega1 = %.5f rad/s (%.4f RPM),  alpha1 = %.1f\n', ...
        omega1, omega1*60/(2*pi), alpha1);

fprintf('\nAngular velocities (rad/s)\n');
fprintf('  w2 = %9.5f   w3 = %9.5f   w4 = %9.5f   w5 = %9.5f\n', ...
        w2(1), w3(1), w4(1), w5(1));
fprintf('\nAngular accelerations (rad/s^2)\n');
fprintf('  a2 = %9.5f   a3 = %9.5f   a4 = %9.5f   a5 = %9.5f\n', ...
        al2(1), al3(1), al4(1), al5(1));

fprintf('\nJoint velocities (m/s)\n');
pv('vB',vB(1,:)); pv('vC',vC(1,:)); pv('vE',vE(1,:));
pv('vF',vF(1,:)); pv('vH',vH(1,:));

fprintf('\nJoint accelerations (m/s^2)\n');
pv('aB',aB(1,:)); pv('aC',aC(1,:)); pv('aE',aE(1,:));
pv('aF',aF(1,:)); pv('aH',aH(1,:));

fprintf('\nMass-centre accelerations (m/s^2)\n');
for i = 1:5
    pv(sprintf('aS%d',i), aS(1,2*i-1:2*i));
end

fprintf('\nConsistency check - both branches must give the same result\n');
fprintf('  max velocity residual     = %.3e m/s\n',   max(resid(:,1)));
fprintf('  max acceleration residual = %.3e m/s^2\n', max(resid(:,2)));
fprintf('\n===============================================================\n\n');

%% Plots
% Figure 1 - angular velocities and accelerations
figure('Color','w','Position',[60 60 780 720]);

subplot(2,1,1); hold on; grid on;
plot(th, omega1*ones(N,1),'LineWidth',1.6);
plot(th, w2,'LineWidth',1.6); plot(th, w3,'LineWidth',1.6);
plot(th, w4,'LineWidth',1.6); plot(th, w5,'LineWidth',1.6);
legend({'\omega_1','\omega_2','\omega_3','\omega_4','\omega_5'},'Location','best');
xlabel('Input crank angle \theta_1 (deg)');
ylabel('Angular velocity (rad/s)');
title('Angular velocity of each link'); xlim([0 360]); xticks(0:60:360);

subplot(2,1,2); hold on; grid on;
plot(th, zeros(N,1),'LineWidth',1.6);
plot(th, al2,'LineWidth',1.6); plot(th, al3,'LineWidth',1.6);
plot(th, al4,'LineWidth',1.6); plot(th, al5,'LineWidth',1.6);
legend({'\alpha_1','\alpha_2','\alpha_3','\alpha_4','\alpha_5'},'Location','best');
xlabel('Input crank angle \theta_1 (deg)');
ylabel('Angular acceleration (rad/s^2)');
title('Angular acceleration of each link'); xlim([0 360]); xticks(0:60:360);
try, theme(gcf,'light'); end
set(gcf,'Color','w','InvertHardcopy','off');

% Figure 2 - joint speed and acceleration magnitudes
figure('Color','w','Position',[860 60 780 720]);

subplot(2,1,1); hold on; grid on;
plot(th, vecnorm(vB,2,2),'LineWidth',1.6);
plot(th, vecnorm(vC,2,2),'LineWidth',1.6);
plot(th, vecnorm(vE,2,2),'LineWidth',1.6);
plot(th, vecnorm(vF,2,2),'LineWidth',1.6);
plot(th, vecnorm(vH,2,2),'LineWidth',1.6);
legend({'B','C','E','F','H'},'Location','best');
xlabel('Input crank angle \theta_1 (deg)'); ylabel('Speed (m/s)');
title('Joint speed magnitude'); xlim([0 360]); xticks(0:60:360);

subplot(2,1,2); hold on; grid on;
plot(th, vecnorm(aB,2,2),'LineWidth',1.6);
plot(th, vecnorm(aC,2,2),'LineWidth',1.6);
plot(th, vecnorm(aE,2,2),'LineWidth',1.6);
plot(th, vecnorm(aF,2,2),'LineWidth',1.6);
plot(th, vecnorm(aH,2,2),'LineWidth',1.6);
legend({'B','C','E','F','H'},'Location','best');
xlabel('Input crank angle \theta_1 (deg)'); ylabel('Acceleration (m/s^2)');
title('Joint acceleration magnitude'); xlim([0 360]); xticks(0:60:360);
try, theme(gcf,'light'); end
set(gcf,'Color','w','InvertHardcopy','off');

% Local Functions
function v = crossZ(w, r)
% (w*k) x r  for planar vectors, r = [rx ry]
    v = w*[-r(2), r(1)];
end

function x = solve2(r1, r2, rhs)
% Solves   x1*(k x r1) - x2*(k x r2) = rhs
% for the two scalar unknowns x = [x1; x2].
    M = [-r1(2)  r2(2);
          r1(1) -r2(1)];
    x = M\rhs(:);
end

function pv(name, v)
    fprintf('  %-4s = (%10.5f, %10.5f)   magnitude = %9.5f\n', ...
            name, v(1), v(2), norm(v));
end