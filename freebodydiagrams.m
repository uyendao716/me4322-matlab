% ME/RBE 4322 - Homework #1
% FBDs of the Five Moving Links (First Position)
% Each figure places the diagram on the left and its explanation on the right.
% The force named at a joint acts in the POSITIVE sense on the first link
% listed for that joint and in the NEGATIVE sense on the second.
% Directions are assumed positive only; solved values may come out negative.

clc; clear; close all;

SAVEPNG = true;                      

if ispc
    homeDir = getenv('Downloads');
else
    homeDir = getenv('HOME');       
end
OUTDIR = fullfile(homeDir,'Downloads','HW1_FBDs');
if SAVEPNG && ~exist(OUTDIR,'dir'), mkdir(OUTDIR); end

%% GEOMETRY (first position, metres)
A = [ 1.400, 0.485];   B = [ 1.670, 0.990];   C = [ 0.255, 1.035];
D = [ 0.285, 0.055];   E = [ 0.195, 2.540];   F = [-0.980, 2.570];
G = [ 0.050, 0.200];
H = F + 1.843*(F - G)/norm(F - G);           % (-1.71459, 4.26027)

S1 = (A+B)/2;  S2 = (B+C)/2;  S3 = (D+E)/2;  S4 = (E+F)/2;  S5 = (G+H)/2;

%% COLOURS
cLink = [0.15 0.15 0.15];
cReac = [0.85 0.33 0.10];
cWt   = [0.00 0.45 0.74];
cLoad = [0.75 0.00 0.00];
cTrq  = [0.47 0.25 0.80];

%% ===================== LINK 1 : A - B  (input crank) =====================
[fig,axD,axT] = newFBD('Link 1  (AB)  -  Input Crank');
axes(axD); P = [A;B]; L = armLen(P);
drawBody(P,cLink);
reac(A,'A',L,cReac,+1); reac(B,'B',L,cReac,+1);
joint(A); joint(B);
weight(S1,'W_1','S_1',L,cWt,P,[A;B]);
torque(A,L,cTrq);
finish(axD,P,L,[A;B;S1]);

axes(axT);
explain({ ...
 '\bfRole\rm';
 'Link 1 is the input crank. It is grounded at A and driven';
 'directly by the motor, and it is the only link on which the';
 'input torque T acts.';
 '';
 '\bfForces acting\rm';
 '   F_A    reaction from the frame at the grounded joint A';
 '   F_B    force from link 2, acting in the + sense here';
 '   W_1    weight of link 1, applied at the mass centre S_1';
 '   T      input torque supplied by the motor at A';
 '';
 '\bfEquilibrium expressions\rm';
 '   \SigmaF = F_A + F_B + W_1';
 '   \SigmaM_{S1} = (A-S_1)\timesF_A + (B-S_1)\timesF_B + T';
 '';
 '\bfNotes\rm';
 'Because T appears in only one of the fifteen equations, the';
 'moment equation of this link is what fixes the motor torque';
 'once the joint forces are known.';
 'The crank rotates continuously (Grashof crank-rocker), so';
 '\omega_1 is constant and \alpha_1 = 0.'});

if SAVEPNG, saveFig(fig,'HW1_FBD_link1',OUTDIR); end

%% ===================== LINK 2 : B - C  (coupler) =========================
[fig,axD,axT] = newFBD('Link 2  (BC)  -  Coupler');
axes(axD); P = [B;C]; L = armLen(P);
drawBody(P,cLink);
reac(B,'B',L,cReac,-1); reac(C,'C',L,cReac,+1);
joint(B); joint(C);
weight(S2,'W_2','S_2',L,cWt,P,[B;C]);
finish(axD,P,L,[B;C;S2]);

axes(axT);
explain({ ...
 '\bfRole\rm';
 'Link 2 is a binary coupler. It transmits motion from the';
 'crank at B to the ternary link 3 at C. It touches no grounded';
 'joint and carries no external load.';
 '';
 '\bfForces acting\rm';
 '   -F_B   reaction to the force link 2 exerts on link 1';
 '   F_C    force from link 3, acting in the + sense here';
 '   W_2    weight of link 2, applied at the mass centre S_2';
 '';
 '\bfEquilibrium expressions\rm';
 '   \SigmaF = -F_B + F_C + W_2';
 '   \SigmaM_{S2} = (B-S_2)\times(-F_B) + (C-S_2)\timesF_C';
 '';
 '\bfNotes\rm';
 'The arrows at B point opposite to those on link 1, which is';
 'Newton''s third law expressed through the sign convention.';
 'Were gravity neglected this would be a two-force member with';
 'both joint forces directed along BC; including the weight';
 'removes that simplification.'});

if SAVEPNG, saveFig(fig,'HW1_FBD_link2',OUTDIR); end

%% ===================== LINK 3 : D - C - E  (ternary) =====================
[fig,axD,axT] = newFBD('Link 3  (DCE)  -  Ternary Link');
axes(axD); P = [D;C;E]; L = armLen(P);
drawBody(P,cLink);
reac(C,'C',L,cReac,-1); reac(D,'D',L,cReac,+1); reac(E,'E',L,cReac,+1);
joint(D); joint(C); joint(E);
weight(S3,'W_3','S_3',L,cWt,P,[D;C;E]);
finish(axD,P,L,[D;C;E;S3]);

axes(axT);
explain({ ...
 '\bfRole\rm';
 'Link 3 carries three joints: grounded at D, driven by link 2';
 'at C, and driving link 4 at E. It is the member shared by the';
 'two four-bar loops, acting as the output of loop A-B-C-D and';
 'the input of loop D-E-F-G.';
 '';
 '\bfForces acting\rm';
 '   -F_C   reaction to the force on link 2';
 '   F_D    reaction from the frame at the grounded joint D';
 '   F_E    force from link 4, acting in the + sense here';
 '   W_3    weight of link 3, applied at the mass centre S_3';
 '';
 '\bfEquilibrium expressions\rm';
 '   \SigmaF = -F_C + F_D + F_E + W_3';
 '   \SigmaM_{S3} = (C-S_3)\times(-F_C) + (D-S_3)\timesF_D';
 '                  + (E-S_3)\timesF_E';
 '';
 '\bfNotes\rm';
 'Joint C does not lie exactly on line DE: the offset between';
 'directions D\rightarrowC and D\rightarrowE is 0.32\circ. The link is therefore';
 'treated as a genuine ternary member, not a straight bar.';
 'S_3 is taken at the midpoint of D-E for the bar model used in';
 'the mass calculation.'});

if SAVEPNG, saveFig(fig,'HW1_FBD_link3',OUTDIR); end

%% ===================== LINK 4 : E - F  (coupler) =========================
[fig,axD,axT] = newFBD('Link 4  (EF)  -  Coupler');
axes(axD); P = [E;F]; L = armLen(P);
drawBody(P,cLink);
reac(E,'E',L,cReac,-1); reac(F,'F',L,cReac,+1);
joint(E); joint(F);
weight(S4,'W_4','S_4',L,cWt,P,[E;F]);
finish(axD,P,L,[E;F;S4]);

axes(axT);
explain({ ...
 '\bfRole\rm';
 'Link 4 is the binary coupler of the second four-bar loop. It';
 'transmits motion from the ternary link 3 at E to the output';
 'link 5 at F. Like link 2 it touches no grounded joint and';
 'carries no external load.';
 '';
 '\bfForces acting\rm';
 '   -F_E   reaction to the force on link 3';
 '   F_F    force from link 5, acting in the + sense here';
 '   W_4    weight of link 4, applied at the mass centre S_4';
 '';
 '\bfEquilibrium expressions\rm';
 '   \SigmaF = -F_E + F_F + W_4';
 '   \SigmaM_{S4} = (E-S_4)\times(-F_E) + (F-S_4)\timesF_F';
 '';
 '\bfNotes\rm';
 'This is the shortest member of the second loop and sees the';
 'smallest joint forces in the mechanism. Its peak loading still';
 'falls near \theta_1 = 133\circ, where the first four-bar approaches';
 'its toggle position and forces throughout the chain are';
 'amplified.'});

if SAVEPNG, saveFig(fig,'HW1_FBD_link4',OUTDIR); end

%% ============== LINK 5 : G - F - H  (output link with gripper) ===========
[fig,axD,axT] = newFBD('Link 5  (GFH)  -  Output Link with Gripper');
axes(axD); P = [G;F;H]; L = armLen(P);
drawBody(P,cLink);
reac(F,'F',L,cReac,-1); reac(G,'G',L,cReac,+1);
joint(G); joint(F);
plot(H(1),H(2),'s','MarkerSize',10,'MarkerFaceColor',cLoad, ...
     'MarkerEdgeColor','k','LineWidth',1.2);
text(H(1)-0.20*L, H(2)+0.20*L,'H','FontSize',12,'FontWeight','bold', ...
     'HorizontalAlignment','right','VerticalAlignment','bottom');
weight(S5,'W_5','S_5',L,cWt,P,[G;F;H]);
quiver(H(1),H(2),0,-1.15*L,0,'LineWidth',2.6,'Color',cLoad,'MaxHeadSize',0.8);
text(H(1)-0.18*L, H(2)-0.70*L,'P = 200 N','FontSize',11, ...
     'FontWeight','bold','Color',cLoad,'HorizontalAlignment','right');
finish(axD,[P; H(1) H(2)-1.15*L],L,[G;F;H;S5]);

axes(axT);
explain({ ...
 '\bfRole\rm';
 'Link 5 is the output link. It is grounded at G, driven by';
 'link 4 at F, and carries the gripper at H. It is the only link';
 'on which an external applied load acts.';
 '';
 '\bfForces acting\rm';
 '   -F_F   reaction to the force on link 4';
 '   F_G    reaction from the frame at the grounded joint G';
 '   W_5    weight of link 5, applied at the mass centre S_5';
 '   P      200 N artifact load, acting downward at H';
 '';
 '\bfEquilibrium expressions\rm';
 '   \SigmaF = -F_F + F_G + W_5 + P';
 '   \SigmaM_{S5} = (F-S_5)\times(-F_F) + (G-S_5)\timesF_G';
 '                  + (H-S_5)\timesP';
 '';
 '\bfNotes\rm';
 'The term (H-S_5)\timesP is essential. The load acts at H, not at';
 'the mass centre, so omitting it would leave the applied load';
 'with no moment arm and give a wrong input torque.';
 'S_5 lies only 0.37 m from joint F, so its weight arrow is drawn';
 'offset to one side with a dotted leader back to S_5.';
 'H is assumed to lie along G\rightarrowF extended, 1.843 m beyond F,';
 'making this a ternary link G-F-H of total length 4.427 m.'});

if SAVEPNG, saveFig(fig,'HW1_FBD_link5',OUTDIR); end

if SAVEPNG
    fprintf('\n5 FBD figures written to:\n  %s\n\n', OUTDIR);
end

%% ========================= LOCAL FUNCTIONS ==============================
function [fig,axD,axT] = newFBD(ttl)
    fig = figure('Color','w','Position',[60 60 1280 620]);
    axD = axes('Position',[0.06 0.10 0.40 0.80]); hold(axD,'on');
    axis(axD,'equal');
    title(axD, ttl, 'FontSize',13,'FontWeight','bold');
    axT = axes('Position',[0.52 0.04 0.46 0.92]); axis(axT,'off');
    xlim(axT,[0 1]); ylim(axT,[0 1]);
    try, theme(fig,'light'); end
    set(fig,'Color','w','InvertHardcopy','off');
end

function L = armLen(P)
% Shorter arrows than before: 11 % of the link's largest dimension.
    L = 0.11*max([max(P(:,1))-min(P(:,1)), max(P(:,2))-min(P(:,2)), 0.4]);
end

function drawBody(P,c)
    plot(P(:,1),P(:,2),'-','Color',c,'LineWidth',5);
end

function joint(P)
    plot(P(1),P(2),'o','MarkerSize',10,'MarkerFaceColor','w', ...
         'MarkerEdgeColor','k','LineWidth',1.6);
end

function reac(P,name,L,c,s)
% Component arrows at joint P. s = +1 or -1 sets their direction.
    quiver(P(1),P(2), s*L, 0, 0,'LineWidth',2.2,'Color',c,'MaxHeadSize',0.7);
    quiver(P(1),P(2), 0, s*L, 0,'LineWidth',2.2,'Color',c,'MaxHeadSize',0.7);
    if s > 0, hax = 'left';   vay = 'bottom';
    else,     hax = 'right';  vay = 'top';    end
    text(P(1)+s*L*1.22, P(2), ['F_{' name 'x}'], 'FontSize',10, ...
        'Color',c,'FontWeight','bold','HorizontalAlignment',hax, ...
        'VerticalAlignment','middle','Interpreter','tex');
    text(P(1), P(2)+s*L*1.22, ['F_{' name 'y}'], 'FontSize',10, ...
        'Color',c,'FontWeight','bold','HorizontalAlignment','center', ...
        'VerticalAlignment',vay,'Interpreter','tex');
    text(P(1)-s*L*0.45, P(2)-s*L*0.45, name,'FontSize',12, ...
        'FontWeight','bold','HorizontalAlignment','center');
end

function weight(S,lab,sLab,L,c,linkP,joints)
% Weight arrow drawn OFF the link, on whichever side is farther from the
% joints, with a dotted leader back to the mass centre.
    d = linkP(end,:) - linkP(1,:);  d = d/norm(d);
    n1 = [ d(2) -d(1) ];  n2 = -n1;
    p1 = S + n1*1.8*L;    p2 = S + n2*1.8*L;
    if min(vecnorm(joints-p1,2,2)) >= min(vecnorm(joints-p2,2,2))
        n = n1;
    else
        n = n2;
    end
    Q = S + n*1.8*L;
    plot([S(1) Q(1)],[S(2) Q(2)],':','Color',c,'LineWidth',1.3);
    plot(S(1),S(2),'x','MarkerSize',11,'Color',c,'LineWidth',2.0);
    quiver(Q(1),Q(2),0,-1.05*L,0,'LineWidth',2.4,'Color',c,'MaxHeadSize',0.8);
    text(Q(1)+0.20*L, Q(2)-0.60*L, lab,'FontSize',11,'FontWeight','bold', ...
        'Color',c,'HorizontalAlignment','left','Interpreter','tex');
    text(S(1)-n(1)*0.55*L, S(2)-n(2)*0.55*L, sLab,'FontSize',10, ...
        'Color',c,'HorizontalAlignment','center','Interpreter','tex');
end

function torque(Apt,L,c)
% Torque arc drawn around joint A, outside the reaction arrows.
    r = 1.9*L;
    th = linspace(0.75, 3.45, 60);
    plot(Apt(1)+r*cos(th), Apt(2)+r*sin(th),'-','Color',c,'LineWidth',2.2);
    tip = [Apt(1)+r*cos(th(end)), Apt(2)+r*sin(th(end))];
    quiver(tip(1),tip(2),-0.05*r,-0.30*r,0,'LineWidth',2.2,'Color',c, ...
           'MaxHeadSize',10);
    text(Apt(1)+r*1.35*cos(2.1), Apt(2)+r*1.35*sin(2.1),'T', ...
        'FontSize',13,'FontWeight','bold','Color',c, ...
        'HorizontalAlignment','center');
end

function finish(ax,P,L,pts)
    pad = 3.0*L;
    xlo = min([P(:,1);pts(:,1)])-pad;  xhi = max([P(:,1);pts(:,1)])+pad;
    ylo = min([P(:,2);pts(:,2)])-pad;  yhi = max([P(:,2);pts(:,2)])+pad;
    xlim(ax,[xlo xhi]); ylim(ax,[ylo yhi]);
    a = 0.70*L; ox = xlo+0.35*L; oy = ylo+0.35*L;
    quiver(ox,oy,a,0,0,'k','LineWidth',1.6,'MaxHeadSize',0.9);
    quiver(ox,oy,0,a,0,'k','LineWidth',1.6,'MaxHeadSize',0.9);
    text(ox+a*1.25,oy,'x','FontSize',11,'FontWeight','bold');
    text(ox,oy+a*1.28,'y','FontSize',11,'FontWeight','bold');
    xlabel(ax,'x (m)'); ylabel(ax,'y (m)');
    grid(ax,'on'); box(ax,'on');
    set(ax,'FontSize',10,'Color','w','XColor','k','YColor','k');
end

function explain(lines)
    y = 0.99; dy = 0.048;
    for k = 1:numel(lines)
        text(0.0, y, lines{k}, 'FontSize',10.5,'Interpreter','tex', ...
             'VerticalAlignment','top');
        y = y - dy;
    end
end

function saveFig(fig,name,OUTDIR)
    f = fullfile(OUTDIR,[name '.png']);
    exportgraphics(fig,f,'Resolution',300);
    fprintf('  saved: %s\n', f);
end