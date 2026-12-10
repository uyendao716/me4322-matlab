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

W_artifact = 200;      % N, weight of the transported artifact
d_FH       = 1.843;    % m, gripper offset from joint F

% Gripper Location
% Distance FH given but not direction
% H assumed to lie on link 5 along G->F extended beyond F
% Link G-F-H
u_GF = (F - G)/norm(F - G);
H    = F + d_FH*u_GF;

% Link lengths
L.AB = norm(B - A);    % link 1
L.BC = norm(C - B);    % link 2
L.DE = norm(E - D);    % link 3 (ternary D-C-E)
L.EF = norm(F - E);    % link 4
L.GF = norm(G - F);    % link 5 (ternary G-F-H)

% Lengths tabulated
L.DC = norm(C - D);
L.CE = norm(E - C);
L.AD = norm(D - A);    % fixed frame, first four-bar
L.DG = norm(G - D);    % fixed frame, second four-bar

fprintf('\n--- Link lengths computed from joint coordinates (m) ---\n');
fprintf('  Link 1  AB = %.5f   (tabulated 0.5726)\n', L.AB);
fprintf('  Link 2  BC = %.5f   (tabulated 1.4157)\n', L.BC);
fprintf('  Link 3  DE = %.5f   (tabulated 2.4866)\n', L.DE);
fprintf('  Link 4  EF = %.5f   (tabulated 1.1754)\n', L.EF);
fprintf('  Link 5  GF = %.5f   (tabulated 2.5841)\n', L.GF);
fprintf('--- Additional lengths required for circle intersection ---\n');
fprintf('  DC = %.5f    CE = %.5f\n', L.DC, L.CE);
fprintf('  AD = %.5f    DG = %.5f\n', L.AD, L.DG);
fprintf('  Gripper:  H = (%.5f, %.5f)\n\n', H(1), H(2));

% Kinematic Outline
figure('Color','w','Position',[100 100 760 780]); hold on; axis equal;

lw = 2.6;                                   % link line width
col1 = [0.85 0.33 0.10];                    % link 1  (input crank)
col2 = [0.40 0.40 0.40];                    % binary links 2 and 4
col3 = [0.00 0.55 0.35];                    % link 3  (ternary)
col5 = [0.35 0.25 0.75];                    % link 5  (ternary, carries H)

% links
plot([A(1) B(1)],[A(2) B(2)],'-','Color',col1,'LineWidth',lw+0.6);
plot([B(1) C(1)],[B(2) C(2)],'-','Color',col2,'LineWidth',lw);
plot([D(1) C(1) E(1)],[D(2) C(2) E(2)],'-','Color',col3,'LineWidth',lw+0.6);
plot([E(1) F(1)],[E(2) F(2)],'-','Color',col2,'LineWidth',lw);
plot([G(1) F(1) H(1)],[G(2) F(2) H(2)],'-','Color',col5,'LineWidth',lw+0.6);

% joints
P     = [A;B;C;D;E;F;G];
names = {'A','B','C','D','E','F','G'};
plot(P(:,1),P(:,2),'o','MarkerSize',8,'MarkerFaceColor','w', ...
     'MarkerEdgeColor','k','LineWidth',1.4);
plot(H(1),H(2),'s','MarkerSize',9,'MarkerFaceColor',col5, ...
     'MarkerEdgeColor','k','LineWidth',1.2);

% ground symbols at A, D, G
groundSymbol(A); groundSymbol(D); groundSymbol(G);

% joint labels with coordinates 
off = [ 0.40 -0.05;   % A
        0.13  0.06;   % B
       -0.13  0.14;   % C
        0.20 -0.14;   % D
        0.13  0.10;   % E
       -0.12  0.18;   % F
       -0.28  0.06];  % G
align = {'left','left','right','left','left','right','right'};
for k = 1:7
    text(P(k,1)+off(k,1), P(k,2)+off(k,2), ...
        sprintf('%s (%.3f, %.3f)', names{k}, P(k,1), P(k,2)), ...
        'FontSize',9,'FontWeight','bold','Interpreter','none', ...
        'HorizontalAlignment',align{k});
end
text(H(1)+0.10, H(2)+0.10, sprintf('H (%.3f, %.3f)',H(1),H(2)), ...
     'FontSize',9,'FontWeight','bold','Color',col5,'Interpreter','none');

% link numbers at midpoints
mid = @(P1,P2) (P1+P2)/2;
text_num = @(p,s,c) text(p(1),p(2),s,'FontSize',12,'FontWeight','bold', ...
                         'Color',c,'HorizontalAlignment','center', ...
                         'BackgroundColor','w','Margin',0.5);
text_num(mid(A,B)+[0.24 0.12],'1',col1);
text_num(mid(B,C)+[0 0.14],    '2',col2);
text_num(mid(D,C)+[0.20 0],    '3',col3);
text_num(mid(E,F)+[0 -0.22],   '4',col2);
text_num(mid(G,F)+[-0.20 0],   '5',col5);

% 200 N artifact load at H (acting downward)
quiver(H(1), H(2), 0, -0.62, 0, 'LineWidth',2.2,'Color',[0.75 0 0], ...
       'MaxHeadSize',0.9);
text(H(1)+0.10, H(2)-0.42, sprintf('%d N', W_artifact), ...
     'FontSize',10,'FontWeight','bold','Color',[0.75 0 0]);

% input torque marker at A
th = linspace(-0.6, 2.5, 40); r = 0.30;
plot(A(1)+r*cos(th), A(2)+r*sin(th),'-','Color',col1,'LineWidth',1.6);
text(A(1)-0.62, A(2)+0.30,'T_{in}, \omega_1','FontSize',10, ...
     'FontWeight','bold','Color',col1,'HorizontalAlignment','right');

% coordinate axes
ox = -1.95; oy = -0.30; aLen = 0.55;
quiver(ox,oy,aLen,0,0,'k','LineWidth',1.5,'MaxHeadSize',0.6);
quiver(ox,oy,0,aLen,0,'k','LineWidth',1.5,'MaxHeadSize',0.6);
text(ox+aLen+0.08, oy,'x','FontSize',11,'FontWeight','bold');
text(ox, oy+aLen+0.10,'y','FontSize',11,'FontWeight','bold');
plot(ox,oy,'ko','MarkerFaceColor','k','MarkerSize',4);

xlabel('x (m)','FontSize',11); ylabel('y (m)','FontSize',11);
title({'Kinematic Outline of the Six-Bar Linkage','First Position'}, ...
      'FontSize',13,'FontWeight','bold');
grid on; box on;
xlim([-2.9 2.6]); ylim([-0.6 4.9]);
set(gca,'FontSize',10);
try, theme(gcf,'light'); end  
set(gca,'Color','w','XColor','k','YColor','k','GridColor',[0.15 0.15 0.15]);
set(gcf,'Color','w','InvertHardcopy','off');

%  Local function: ground (fixed pivot) symbol
function groundSymbol(P)
    w = 0.14; h = 0.22;
    fill([P(1)-w P(1)+w P(1)],[P(2)-h P(2)-h P(2)], ...
         [0.85 0.85 0.85],'EdgeColor','k','LineWidth',1.1);
    plot([P(1)-1.5*w P(1)+1.5*w],[P(2)-h P(2)-h],'k-','LineWidth',1.4);
    for s = -1.4:0.7:1.4
        plot([P(1)+s*w P(1)+s*w-0.06],[P(2)-h P(2)-h-0.09], ...
             'k-','LineWidth',0.9);
    end
end