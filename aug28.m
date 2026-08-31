% six bar linkage
% Static Equlibrium

clc;
clear;

% define the joints
A = [7 4 0];
B = [5 16 0];
C = [25 25 0];
D = [23 10 0];
E = [18 35 0];
F = [43 32 0];
G = [45 17 0];

% define the lengths of the bars
lAB = norm(B-A);
lBC = norm(C-B);
lCD = norm(D-C);
lBE = norm(E-B);
lEF = norm(F-E);
lFG = norm(G-F);

%Weight of each link
WAB = [0 -1 0];
WBEC = [0 -1 0];
WCD = [0 -1 0];
WEF = [0 -1 0];
WFG = [0 -1 0];

% center of mass of each link
S1 = (A+B)/2;
S2 = (B+C+E)/2; % not accurate
S3 = (C+D)/2;
S4 = (E+F)/2;
S5 = (F+G)/2;

syms FAx FAy FBx FBy FCx FCy FDx FDy FEx FEy FFx FFy FGx FGy Tin

ForceA = [FAx FAy 0];
ForceB = [FBx FBy 0];
ForceC = [FCx FCy 0];
ForceD = [FDx FDy 0];
ForceE = [FEx FEy 0];
ForceF = [FFx FFy 0];
ForceG = [FGx FGy 0];
InputTorque = [0 0 Tin];

%Applied Force

AppliedForce = [50 0 0];

% Static Equilibrium Conditions for LInk A 

% Sum of forces = 0
% Fa + Fb + WeightofAB == 0
eqn1 = ForceA + ForceB + WAB == 0;

% Sum of Moments = 0 with respect to CoM of Link AB
% S1A x FA + S1B + InputTorque = 0 
eqn2 = cross(A-S1, ForceA) + cross(B-S1, ForceB) + InputTorque == 0;

% Equations for Link BEC
% Sum of Forces = 0
% -Fb + Fc + Fe + WBEC = 0

eqn3 = -ForceB + ForceC + ForceE + WBEC == 0;

% Sum of Moments = 0 
% Sum of Moments = 0 with respect to CoM of Link BEC
% S2B x FB + S2C x FC + S2E x FE = 0
eqn4 = cross(B-S2, -ForceB) + cross(C-S2, ForceC) + cross(E-S2, ForceE) == 0;

% Equation for Link CD
% Sum of Forces = 0 For Link CD
% -Fc +Fd + WCD = 0
eqn5 = -ForceC + ForceD + WCD == 0;

% Sum of Moments = 0
% Sum of Moments = 0 with respect to CoM of Link CD
% S3C x -FC + S3D x FD = 0
eqn6 = cross(C-S3, -ForceC) + cross(D-S3, ForceD) == 0;

% Sum of Forces = 0
eqn7 = -ForceE + ForceF + WEF == 0;

% Sum of Moments = 0
% S4
eqn8 = cross(E-S4, -ForceE) + cross(F-S4, ForceF) == 0;

% Equations for Link FG
% Sum of Forces = 0
eqn9 = -ForceF + ForceG + WFG + AppliedForce == 0;

% Sum of Moments = 0
% Sum of Moments = 0 with respect to CoM of Link FG
%S5F x -FF + S5G x FG = 0
eqn10 = cross(F-S5, -ForceF) + cross(G-S5, ForceG) == 0;

% Solve the 10 equations
eqnMatrix = [eqn1, eqn2, eqn3, eqn4, eqn5, eqn6, eqn7, eqn8, eqn9, eqn10];
vars = [FAx, FAy, FBx, FBy, FCx, FCy, FDx, FDy, FEx, FEy, FFx, FFy, FGx, FGy, Tin];
StaticSolution = solve(eqnMatrix, vars);

Force_Ax = double(StaticSolution.FAx);
Force_Ay = double(StaticSolution.FAy);
Force_Bx = double(StaticSolution.FBx);
Force_By = double(StaticSolution.FBy);
Force_Cx = double(StaticSolution.FCx);
Force_Cy = double(StaticSolution.FCy);
Force_Dx = double(StaticSolution.FDx);
Force_Dy = double(StaticSolution.FDy);
Force_Ex = double(StaticSolution.FEx);
Force_Ey = double(StaticSolution.FEy);
Force_Fx = double(StaticSolution.FFx);
Force_Fy = double(StaticSolution.FFy);
Force_Gx = double(StaticSolution.FGx);
Force_Gy = double(StaticSolution.FGy);
TorqueIn = double(StaticSolution.Tin);

disp('Force A');
disp([Force_Ax, (Force_Ay)]);
disp('Force B');
disp([Force_Bx, (Force_By)]);
disp('Force C');
disp([Force_Cx, (Force_Cy)]);
disp('Force D');
disp([Force_Dx, (Force_Dy)]);
disp('Force E');
disp([Force_Ex, (Force_Ey)]);
disp('Force F');
disp([Force_Fx, (Force_Fy)]);
disp('Force G');
disp([Force_Gx, (Force_Gy)]);

% Angular Velocity Calculations
% Loop ABCDA

syms wBEC wCD
omega_AB = [0 0 1];
omega_BEC = [0 0 wBEC];
omega_CD = [0 0 wCD];

eqn11 = cross(omega_AB,B-A) + cross(omega_BEC,C-B) + cross(omega_CD,D-C) == 0;

loop1Solution = solve(eqn11,[wBEC wCD]);

% Extract angular velocities from the loop solution
angularVelocity_BEC = double(loop1Solution.wBEC)
angularVelocity_CD = double(loop1Solution.wCD)

omegaBEC = [0 0 angularVelocity_BEC];
omegaCD = [0 0 angularVelocity_CD];

% Second Loop
% Loop DCEFGD

syms wEF wFG
omega_EF = [0 0 wEF];
omega_FG = [0 0 wFG];

eqn12 = cross(omegaCD,C-D) + cross(omegaBEC,E-C) + cross(omega_EF,F-E) + cross(omega_FG,G-F) == 0;

loop2Solution = solve(eqn12, [wEF wFG]);

% Extract angular velocities from the loop solution
angularVelocity_EF = double(loop2Solution.wEF)
angularVelocity_FG = double(loop2Solution.wFG)

% Angular Acceleration
% Loop 1 ABCDA
% Angular Acceleration for Loop 1 ABCDA
syms aBEC aCD
alpha_AB = [0 0 0]; % Assuming no angular acceleration for AB
alpha_BEC = [0 0 aBEC];
alpha_CD = [0 0 aCD];

a_B_A = cross(alpha_AB,B-A) + cross(omega_AB,cross(omega_AB,B-A));
a_C_B = cross(alpha_BEC,C-B) + cross(omegaBEC,cross(omegaBEC,C-B));
a_D_C = cross(alpha_CD,D-C) + cross(omegaCD,cross(omegaCD,D-C));

eqn13 = a_B_A + a_C_B + a_D_C == 0;

loop1AccSolution = solve(eqn13,[aBEC aCD]);

alphaBEC = double(loop1AccSolution.aBEC)
alphaCD = double(loop1AccSolution.aCD)

alphaBEC_vector = [0 0 alphaBEC];
alphaCD_vector = [0 0 alphaCD];

% Loop 2 DCEFGD
syms aEF aFG
alpha_EF = [0 0 aEF];
alpha_FG = [0 0 aFG];

% a_C_D + a_E_C + a_F_E + a_G_F = 0
a_C_D = cross(alphaCD_vector,C-D) + cross(omegaCD,cross(omegaCD,C-D));
a_E_C = cross(alphaBEC_vector,E-C) + cross(omegaBEC,cross(omegaBEC,E-C));

angVel_EF = [0 0 angularVelocity_EF];
angVel_FG = [0 0 angularVelocity_FG];

a_F_E = cross(alpha_EF,F-E) + cross(angVel_EF,cross(angVel_EF,F-E));
a_G_F = cross(alpha_FG,G-F) + cross(angVel_FG,cross(angVel_FG,G-F));

% Angular Acceleration for Loop 2 DCEFGD
eqn14 = a_C_D + a_E_C + a_F_E + a_G_F == 0

loop2AccSolution = solve(eqn14,[aEF, aFG]);

% Extract angular accelerations from the loop solution
alphaEF = double(loop2AccSolution.aEF);
alphaFG = double(loop2AccSolution.aFG);

% Velocity at Joint

vB_A = cross(omega_AB,B-A);

% VE_A + V_E_B + V_B_A;

v_E_B = cross(omegaBEC,E-B);
v_E_C = v_E_B + vB_A;

% V_S4/G = V_S4_F + V_F_G

V_S4_F = cross(angVel_EF,S4-F);
V_F_G = cross(angVel_FG,F-G);
vS4_G = V_S4_F + V_F_G;

%Acceleration at com ogg every link
aS1_A = cross(alpha_AB, S1-A) + cross(omega_AB,cross(omega_AB,S1-A));
aS2_A = cross(alphaBEC_vector,S2-B) + cross(omegaBEC,cross(omegaBEC,S2-B)) + a_B_A;
aS3_D = cross(alphaCD_vector,S3-D) + cross(omegaCD,cross(omegaCD,S3-D));
aS4_E = cross([0 0 alphaEF],S4-F) + cross(angVel_EF, cross(angVel_EF,S4-F)) + a_F_E;
aS5_G = cross([0 0 alphaFG],S5-G) + cross(angVel_FG, cross(angVel_EF,S5-G));

% Newton's Second Law Implementation

MassAB = 1;
MassBEC = 1;
MassCD = 1;
MassEF = 1;
MassFG = 1;

% Mass Moment of Inertia
J_AB = 1;
J_BEC = 1;
J_CD = 1;
J_EF = 1;
J_FG = 1;

syms NFAx NFAy NFBx NFBy NFCx NFCy NFDx NFDy NFEx NFEy NFFx NFFy NFGx NFGy NTin

% Define Forces
NForceA = [NFAx NFAy 0];
NForceB = [NFBx NFBy 0];
NForceC = [NFCx NFCy 0];
NForceD = [NFDx NFDy 0];
NForceE = [NFEx NFEy 0];
NForceF = [NFFx NFFy 0];
NForceG = [NFGx NFGy 0];
NInputTorque = [0 0 NTin];

% Equations for Link AB
% sum of forces
eqn15 = NForceA + NForceB + WAB == MassAB * aS1_A;

% Sum of moments = 0
eqn16 = cross(A-S1,NForceA) + cross(B-S1,NForceB) + NInputTorque == J_AB * alpha_AB;

% Equations for Link BEC
% Sum of Forces
eqn17 = -NForceB + NForceC + NForceE + WBEC == MassBEC * aS2_A;

% Sum of moments
eqn18 = cross(B-S2, -NForceB) + cross(C-S2,NForceC) + cross(E-S2,NForceE) == J_BEC * alphaBEC_vector;

% Equations for Link CD
% Sum of Forces
eqn19 = -NForceC + NForceD + WCD == MassCD * aS3_D;

% Sum of moments
eqn20 = cross(C-S3, NForceC) + cross(D-S3,NForceD) == J_CD * alphaCD_vector;

% Equations for Link EF
% Sum of Forces
eqn21 =  NForceE + NForceF + WEF == MassEF * aS4_E;

%Sum of Moments
eqn22 = cross(E-S4,-NForceE) + cross(F-S4,NForceF) == J_EF * [0 0 alphaEF];

% Equations for Link FG
% Sum of Forces
eqn23 = -NForceF + NForceG + WFG + AppliedForce == MassFG * aS5_G;

% Sum of Moments
eqn24 = cross(F-S5,-NForceF) + cross(G-S5,NForceG) == J_FG * [0 0 alphaFG];

% Solving equations
NeqnMatrix = [eqn15, eqn16, eqn17, eqn17, eqn18, eqn19, eqn20, eqn21, eqn22, eqn23, eqn24];
DynamicSolution = solve(NeqnMatrix, [NFAx, NFAy, NFBx, NFBy, NFCx, NFCy, NFDx, NFDy, NFEx, NFEy, NFFx, NFFy, NFGx, NFGy, NTin]);

% Extract forces from the dynamic solution
NForce_Ax = double(DynamicSolution.NFAx)
NForce_Ay = double(DynamicSolution.NFAy)
NForce_Bx = double(DynamicSolution.NFBx)
NForce_By = double(DynamicSolution.NFBy)
NForce_Cx = double(DynamicSolution.NFCx)
NForce_Cy = double(DynamicSolution.NFCy)
NForce_Dx = double(DynamicSolution.NFDx)
NForce_Dy = double(DynamicSolution.NFDy)
NForce_Ex = double(DynamicSolution.NFEx)
NForce_Ey = double(DynamicSolution.NFEy)
NForce_Fx = double(DynamicSolution.NFFx)
NForce_Fy = double(DynamicSolution.NFFy)
NForce_Gx = double(DynamicSolution.NFGx)
NForce_Gy = double(DynamicSolution.NFGy)
NTorqueIn = double(DynamicSolution.NTin)

disp(NForce_Ax);
disp(NForce_Ay);
disp(NForce_Bx);
disp(NForce_By);
disp(NForce_Cx);
disp(NForce_Cy);
disp(NForce_Dx);
disp(NForce_Dy);
disp(NForce_Ex);
disp(NForce_Ey);
disp(NForce_Fx);
disp(NForce_Fy);
disp(NForce_Gx);
disp(NForce_Gy);
disp(NTorqueIn);

% Circle Intersection Technique

% Joints coordination has been defined
% Length of links has also been defined

% Compute intial angle input of link AB
initial_theta = atan2(B(2) - A(2),B(1)-A(1));

if (initial_theta < 0)
    inputAngle = 2*pi + initial_theta;
else
    inputAngle = initial_theta;
end

for theta=1:1:360
    % new position of joint B
    B_new = A + [lAB*cos(inputAngle+deg2rad(theta)), lAB*sin(inputAngle+deg2rad(theta)), 0];

    % new position of C
    % with B_new as center, BC as radius
    % with D as center and DC as radius

    [Cx,Cy] = circcirc(B_new(1),B_new(2),lBC,D(1),D(2),lCD);



end