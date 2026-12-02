function Figure_3

clc; close all;
% --- Path to experimental data files -----------------------------------
scriptFolder = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptFolder, 'Experimental_Data'));

% --- Fitted parameter sets (X_CU, K_Ca, K_Mg, alpha) -------------------
% Provided estimates; used as-is, no re-optimization.
P.Bragdin       = [2.32006784822948e-02, 1.36937091722614e-05, 9.20318242012415e-05, 60.0];
P.Vinogradov    = [1.77467601689711e-02, 1.14888050788206e-05, 1.00000000000000e-04, 60.0];
P.Scarpa        = [3.28147377997999e-02, 1.76372812110913e-05, 1.00000000000000e-04, 60.0];
P.Crompton1     = [5.98003947688893e-04, 5.11738836097917e-06, 3.00000000000000e-04, 60.0];
P.Crompton2     = [1.46995120111653e-03, 1.06504947128210e-05, 2.95691831402761e-04, 60.0];
P.Wingrove      = [2.26262811585062e-01, 1.50000000000000e-05, 3.00000000000000e-04, 50.0];
P.Szanda_Ca     = [2.95397590400406e-01, 1.74538976194919e-06, 3.00000000000000e-04, 60.0];
P.Szanda_Mg     = [3.16518095222146e-01, 1.82051581582580e-06, 2.92195257163156e-04, 60.0];
P.Szanda_dPsi   = [0.3,                  2.0e-6,               3.3e-4,               60.0];

% --- One figure, 3x3 grid ----------------------------------------------
figure('Units','inches','Position',[0.4 0.4 14 10]);

Plot_Bragdin      (subplot(3,3,1), P.Bragdin);
Plot_Vinogradov   (subplot(3,3,2), P.Vinogradov);
Plot_Scarpa       (subplot(3,3,3), P.Scarpa);
Plot_Crompton1    (subplot(3,3,4), P.Crompton1);
Plot_Crompton2    (subplot(3,3,5), P.Crompton2);
Plot_Wingrove     (subplot(3,3,6), P.Wingrove);
Plot_Szanda_Ca    (subplot(3,3,7), P.Szanda_Ca);
Plot_Szanda_Mg    (subplot(3,3,8), P.Szanda_Mg);
Plot_Szanda_dPsi  (subplot(3,3,9), P.Szanda_dPsi);

end

%% =======================================================================
%  Font style settings
%% =======================================================================
function S = FontStyle()
S.Axis   = 11;   % tick labels / axes
S.Label  = 11;   % x-label and y-label
S.Text   = 10;   % annotations inside plots
S.Legend = 10;   % legends
S.Panel  = 16;   % panel letters A-I
end

%% =======================================================================
%  Panel 1: Bragdin et al. (1979) — Mg_e = 0, 2, 5 mM
%% =======================================================================
function Plot_Bragdin(ax, params)
S = FontStyle();
axes(ax); hold on;

D0 = load('Bragdin_JCU_vCae_fMge_0mM.txt','-ASCII');
D2 = load('Bragdin_JCU_vCae_fMge_2mM.txt','-ASCII');
D5 = load('Bragdin_JCU_vCae_fMge_5mM.txt','-ASCII');

Cax = 250e-9; dPsi = 0.18;
Mg0 = 0.0e-3; Mg2 = 2.0e-3; Mg5 = 5.0e-3;
Cae = (0:1:210)*1e-6;

Len = numel(Cae);
J0 = zeros(Len,1); J2 = zeros(Len,1); J5 = zeros(Len,1);

for i = 1:Len
    J0(i) = 60 * MCU_Model(Cae(i), Cax, Mg0, dPsi, params);
    J2(i) = 60 * MCU_Model(Cae(i), Cax, Mg2, dPsi, params);
    J5(i) = 60 * MCU_Model(Cae(i), Cax, Mg5, dPsi, params);
end

plot(Cae*1e6, J0, 'b','linewidth',2);
plot(Cae*1e6, J2, 'r','linewidth',2);
plot(Cae*1e6, J5, 'g','linewidth',2);

plot(D0(:,1), D0(:,2), 'o','linewidth',1.5,'MarkerEdgeColor','b','MarkerFaceColor','b','MarkerSize',6);
plot(D2(:,1), D2(:,2), 's','linewidth',1.5,'MarkerEdgeColor','r','MarkerFaceColor','r','MarkerSize',6);
plot(D5(:,1), D5(:,2), '^','linewidth',1.5,'MarkerEdgeColor','g','MarkerFaceColor','g','MarkerSize',6);

axis([0 205 0 1000]); box off; grid off

set(gca,'LineWidth',1.2,'FontSize',S.Axis, ...
    'XTick',0:50:200,'YTick',0:200:1000);

ylabel('Ca^{2+} Uptake (nmol/mg/min)','FontSize',S.Label);
xlabel('Extra-Matrix [Ca^{2+}] (\muM)','FontSize',S.Label);

text(0.03,0.95,'A','Units','normalized','FontSize',S.Panel,'FontWeight','bold', ...
    'HorizontalAlignment','left','VerticalAlignment','top');

text(120, 90,'[Pi]_c = 2 mM','FontSize',S.Text);
text(110, 900,'[Mg^{2+}]_c = 0 mM','FontSize',S.Text,'Color','b','Rotation',0);
text(110, 600,'[Mg^{2+}]_c = 2 mM','FontSize',S.Text,'Color','r','Rotation',5);
text(110, 175,'[Mg^{2+}]_c = 5 mM','FontSize',S.Text,'Color','g','Rotation',10);

end

%% =======================================================================
%  Panel 2: Vinogradov & Scarpa (1973) — liver, Mg_e = 2 mM
%% =======================================================================
function Plot_Vinogradov(ax, params)
S = FontStyle();
axes(ax); hold on;

Data = load('Vinogradov_JCU_vCae_fMge_2mM.txt','-ASCII');
Cae = (0:0.5:160)*1e-6;
Cax = 250e-9;
Mge = 2.0e-3;
dPsi = 0.19;

JCU_Mod = zeros(numel(Cae),1);

for i = 1:numel(Cae)
    JCU_Mod(i) = MCU_Model(Cae(i), Cax, Mge, dPsi, params);
end

plot(Data(:,1), Data(:,2), 'ro','linewidth',1.5, ...
    'MarkerEdgeColor','r','MarkerFaceColor','r','Markersize',6);

plot(Cae*1e6, JCU_Mod, '-r','linewidth',2.0);

axis([0 155 0 10]); box off; grid off

set(gca,'LineWidth',1.2,'FontSize',S.Axis, ...
    'XTick',0:30:150,'YTick',0:2:10);

xlabel('Extra-Matrix [Ca^{2+}] (\muM)','FontSize',S.Label);
ylabel('Ca^{2+} Uptake (nmol/mg/sec)','FontSize',S.Label);

text(0.03,0.95,'B','Units','normalized','FontSize',S.Panel,'FontWeight','bold', ...
    'HorizontalAlignment','left','VerticalAlignment','top');

text(90,0.8,'[Pi]_c = 5 mM','FontSize',S.Text);
text(75,7.3,'[Mg^{2+}]_c = 2 mM','FontSize',S.Text,'Color','r','Rotation',18);

end

%% =======================================================================
%  Panel 3: Scarpa & Vinogradov (1973) — heart, Mg_e = 5 mM
%% =======================================================================
function Plot_Scarpa(ax, params)
S = FontStyle();
axes(ax); hold on;

Data = load('Scarpa_JCU_vCae_fMge_5mM.txt','-ASCII');
Cae = (0:1:210)*1e-6;
Cax = 250e-9;
Mge = 5.0e-3;
dPsi = 0.18;

JCU_mod = zeros(numel(Cae),1);

for i = 1:numel(Cae)
    JCU_mod(i) = MCU_Model(Cae(i), Cax, Mge, dPsi, params);
end

plot(Data(:,1), Data(:,2), 'go','linewidth',1.5, ...
    'MarkerEdgeColor','g','MarkerFaceColor','g','Markersize',6);

plot(Cae*1e6, JCU_mod, '-g','linewidth',2.0);

axis([0 205 0 10]); box off; grid off

set(gca,'LineWidth',1.2,'FontSize',S.Axis, ...
    'XTick',0:40:200,'YTick',0:2:12);

xlabel('Extra-Matrix [Ca^{2+}] (\muM)','FontSize',S.Label);
ylabel('Ca^{2+} Uptake (nmol/mg/sec)','FontSize',S.Label);

text(0.03,0.95,'C','Units','normalized','FontSize',S.Panel,'FontWeight','bold', ...
    'HorizontalAlignment','left','VerticalAlignment','top');

text(120,0.8,'[Pi]_c = 2 mM','FontSize',S.Text);
text(100,6.4,'[Mg^{2+}]_c = 5 mM','FontSize',S.Text,'Color','g','Rotation',25);

end

%% =======================================================================
%  Panel 4: Crompton et al. (1976) — 0 mM Mg2+, 0 mM Pi
%% =======================================================================
function Plot_Crompton1(ax, params)
S = FontStyle();
axes(ax); hold on;

D1 = load('Crompton_JCU_vCae_fMge_0mM_1.txt','-ASCII');
D2 = load('Crompton_JCU_vCae_fMge_0mM_2.txt','-ASCII');

Cax = 250e-9;
Mge1 = 0.0e-3;
Mge2 = 0.0e-3;
Cae = (0:0.1:40)*1e-6;
dPsi = 0.18;

Len = numel(Cae);
J_CU1 = zeros(Len,1);
J_CU2 = zeros(Len,1);

for i = 1:Len
    J_CU1(i) = MCU_Model(Cae(i), Cax, Mge1, dPsi, params);
    J_CU2(i) = MCU_Model(Cae(i), Cax, Mge2, dPsi, params);
end

plot(Cae*1e6, J_CU1, 'b','linewidth',2);
plot(Cae*1e6, J_CU2, 'b','linewidth',2);

plot(D1(:,1), D1(:,2), 'o','linewidth',1.5, ...
    'MarkerEdgeColor','b','MarkerFaceColor','b','Markersize',6);

plot(D2(:,1), D2(:,2), 's','linewidth',1.5, ...
    'MarkerEdgeColor','b','MarkerFaceColor','b','Markersize',6);

axis([0 35 0 0.4]); box off; grid off

set(gca,'LineWidth',1.2,'FontSize',S.Axis, ...
    'XTick',0:10:40,'YTick',0:0.1:0.5);

ylabel('Ca^{2+} Uptake (nmol/mg/sec)','FontSize',S.Label);
xlabel('Extra-Matrix [Ca^{2+}] (\muM)','FontSize',S.Label);

text(0.03,0.95,'D','Units','normalized','FontSize',S.Panel,'FontWeight','bold', ...
    'HorizontalAlignment','left','VerticalAlignment','top');

text(22,0.05,'[Pi]_c = 0 mM','FontSize',S.Text);
text(16,0.37,'[Mg^{2+}]_c = 0 mM','FontSize',S.Text,'Color','b','Rotation',5);

end

%% =======================================================================
%  Panel 5: Crompton et al. (1976) — 0 and 1 mM Mg2+
%% =======================================================================
function Plot_Crompton2(ax, params)
S = FontStyle();
axes(ax); hold on;

D0 = load('Crompton_JCU_vCae_fMge_0mM_4.txt','-ASCII');
D1 = load('Crompton_JCU_vCae_fMge_1mM_5.txt','-ASCII');

Cax = 250e-9;
Mge0 = 0.0e-3;
Mge1 = 1.0e-3;
Cae = (0:1:50)*1e-6;
dPsi = 0.18;

Len = numel(Cae);
J0 = zeros(Len,1);
J1 = zeros(Len,1);

for i = 1:Len
    J0(i) = MCU_Model(Cae(i), Cax, Mge0, dPsi, params);
    J1(i) = MCU_Model(Cae(i), Cax, Mge1, dPsi, params);
end

plot(Cae*1e6, J0, 'b','linewidth',2);
plot(Cae*1e6, J1, 'r','linewidth',2);

plot(D0(:,1), D0(:,2), 'o','linewidth',1.5, ...
    'MarkerEdgeColor','b','MarkerFaceColor','b','MarkerSize',6);

plot(D1(:,1), D1(:,2), 's','linewidth',1.5, ...
    'MarkerEdgeColor','r','MarkerFaceColor','r','MarkerSize',6);

axis([0 50 0 1]); box off; grid off

set(gca,'LineWidth',1.2,'FontSize',S.Axis, ...
    'XTick',0:10:50,'YTick',0:0.2:1);

ylabel('Ca^{2+} Uptake (nmol/mg/sec)','FontSize',S.Label);
xlabel('Extra-Matrix [Ca^{2+}] (\muM)','FontSize',S.Label);

text(0.03,0.95,'E','Units','normalized','FontSize',S.Panel,'FontWeight','bold', ...
    'HorizontalAlignment','left','VerticalAlignment','top');

text(32,0.10,'[Pi]_c = 1 mM','FontSize',S.Text);
text(25,0.80,'[Mg^{2+}]_c = 0 mM','FontSize',S.Text,'Color','b','Rotation',10);
text(25,0.32,'[Mg^{2+}]_c = 1 mM','FontSize',S.Text,'Color','r','Rotation',30);

end

%% =======================================================================
%  Panel 6: Wingrove et al. (1979) — liver, J vs dPsi
%% =======================================================================
function Plot_Wingrove(ax, params)
S = FontStyle();
axes(ax); hold on;

Data1 = load('Wingrove_JCU_vdPsi_fCae_0.5uM.txt','-ASCII');  % Ca_e = 0.5 uM
Data2 = load('Wingrove_JCU_vdPsi_fCae_1.0uM.txt','-ASCII');  % Ca_e = 1.0 uM
Data3 = load('Wingrove_JCU_vdPsi_fCae_1.5uM.txt','-ASCII');  % Ca_e = 1.5 uM

Cae1 = 0.5e-6;
Cae2 = 1.0e-6;
Cae3 = 1.5e-6;
Cax = 250e-9;
Mge = 0.0e-3;

dPsi1_mV = Data1(:,1);
J1_dat = Data1(:,2);

dPsi2_mV = Data2(:,1);
J2_dat = Data2(:,2);

dPsi3_mV = Data3(:,1);
J3_dat = Data3(:,2);

dPsi_grid_mV = (50:1:200).';
dPsi_grid = dPsi_grid_mV * 1e-3;

J1_mod = zeros(size(dPsi_grid));
J2_mod = zeros(size(dPsi_grid));
J3_mod = zeros(size(dPsi_grid));

for k = 1:numel(dPsi_grid)
    J1_mod(k) = 60 * 1.00 * MCU_Model(Cae1, Cax, Mge, dPsi_grid(k), params);
    J2_mod(k) = 60 * 0.67 * MCU_Model(Cae2, Cax, Mge, dPsi_grid(k), params);
    J3_mod(k) = 60 * 0.90 * MCU_Model(Cae3, Cax, Mge, dPsi_grid(k), params);
end

plot(dPsi1_mV, J1_dat, 'b^','linewidth',1.5, ...
    'MarkerEdgeColor','b','MarkerFaceColor','b','MarkerSize',6);

plot(dPsi2_mV, J2_dat, 'rs','linewidth',1.5, ...
    'MarkerEdgeColor','r','MarkerFaceColor','r','MarkerSize',6);

plot(dPsi3_mV, J3_dat, 'go','linewidth',1.5, ...
    'MarkerEdgeColor','g','MarkerFaceColor','g','MarkerSize',6);

plot(dPsi_grid_mV, J1_mod, 'b','linewidth',2);
plot(dPsi_grid_mV, J2_mod, 'r','linewidth',2);
plot(dPsi_grid_mV, J3_mod, 'g','linewidth',2);

axis([50 200 0 50]); box off; grid off

set(gca,'LineWidth',1.2,'FontSize',S.Axis, ...
    'XTick',50:30:200,'YTick',0:10:50);

xlabel('Membrane Potential, \Delta\Psi (mV)','FontSize',S.Label);
ylabel('Ca^{2+} Uptake (nmol/mg/min)','FontSize',S.Label);

text(0.03,0.95,'F','Units','normalized','FontSize',S.Panel,'FontWeight','bold', ...
    'HorizontalAlignment','left','VerticalAlignment','top');

text(55,38,'[Pi]_c = 0.2 mM','FontSize',S.Text);
text(55,33,'[Mg^{2+}]_c = 0.5 mM','FontSize',S.Text);

text(145,2.0,'[Ca^{2+}]_c = 0.5 \muM','FontSize',S.Text,'Color','b','Rotation',10);
text(125,13.0,'[Ca^{2+}]_c = 1.0 \muM','FontSize',S.Text,'Color','r','Rotation',30);
text(100,24.0,'[Ca^{2+}]_c = 1.5 \muM','FontSize',S.Text,'Color','g','Rotation',48);

end

%% =======================================================================
%  Panel 7: Szanda HEK — J vs [Ca2+]_e for Mg_e = 0.25/0.5/1/2 mM
%% =======================================================================
function Plot_Szanda_Ca(ax, params)
S = FontStyle();
axes(ax); hold on;

D025 = load('HEKJCu_Cae_Mg0.25mM.txt','-ASCII');
D05  = load('HEKJCu_Cae_Mg0.5mM.txt' ,'-ASCII');
D1   = load('HEKJCu_Cae_Mg1mM.txt'   ,'-ASCII');
D2   = load('HEKJCu_Cae_Mg2mM.txt'   ,'-ASCII');

Cax = 250e-9;
dPsi = 0.18;

Ca_nM = linspace(0, 2500, 600)';
Cae = Ca_nM * 1e-9;
Len = numel(Cae);

Mgs = [0.25e-3, 0.50e-3, 1.00e-3, 2.00e-3];
clr = {'r','b','g','m'};

J_curves = zeros(Len,4);

for j = 1:4
    for i = 1:Len
        J_curves(i,j) = MCU_Model(Cae(i), Cax, Mgs(j), dPsi, params);
    end
end

for j = 1:4
    plot(Ca_nM, J_curves(:,j), '-','Color',clr{j},'LineWidth',2);
end

errorbar(D025(:,1),D025(:,2),D025(:,3),'o','Color','r','linewidth',1.2, ...
    'MarkerEdgeColor','r','MarkerFaceColor','r','Markersize',6);

errorbar(D05(:,1),D05(:,2),D05(:,3),'^','Color','b','linewidth',1.2, ...
    'MarkerEdgeColor','b','MarkerFaceColor','b','Markersize',6);

errorbar(D1(:,1),D1(:,2),D1(:,3),'d','Color','g','linewidth',1.2, ...
    'MarkerEdgeColor','g','MarkerFaceColor','g','Markersize',6);

errorbar(D2(:,1),D2(:,2),D2(:,3),'*','Color','m','linewidth',1.2, ...
    'MarkerEdgeColor','m','MarkerFaceColor','m','Markersize',6);

xlim([0 2500]);
ylim([0 100]);
box off; grid off

set(gca,'LineWidth',1.2,'FontSize',S.Axis);

xlabel('Extra-Matrix [Ca^{2+}] (nM)','FontSize',S.Label);
ylabel('Ca^{2+} Uptake (nM s^{-1})','FontSize',S.Label);

text(0.03,0.95,'G','Units','normalized','FontSize',S.Panel,'FontWeight','bold', ...
    'HorizontalAlignment','left','VerticalAlignment','top');

legend({'[Mg^{2+}]_c=0.25 mM','[Mg^{2+}]_c=0.5 mM', ...
    '[Mg^{2+}]_c=1.0 mM','[Mg^{2+}]_c=2.0 mM'}, ...
    'Location','northwest','Box','off','FontSize',S.Legend);

end

%% =======================================================================
%  Panel 8: Szanda HEK — J vs [Mg2+]_e for Ca_e = 0.5/1/2 uM
%% =======================================================================
function Plot_Szanda_Mg(ax, params)
S = FontStyle();
axes(ax); hold on;

Data21 = load('HEKJCu_Mge_Cae_0.5uM.txt','-ASCII');
Data22 = load('HEKJCu_Mge_Cae_1uM.txt'  ,'-ASCII');
Data23 = load('HEKJCu_Mge_Cae_2uM.txt'  ,'-ASCII');

Cax = 250e-9;
dPsi = 0.18;

Cae1 = 0.5e-6;
Cae2 = 1.0e-6;
Cae3 = 2.0e-6;

Mge_mM = (0:0.01:2.5)';
Mge_M = Mge_mM * 1e-3;
Len = numel(Mge_M);

J1 = zeros(Len,1);
J2 = zeros(Len,1);
J3 = zeros(Len,1);

for i = 1:Len
    J1(i) = MCU_Model(Cae1, Cax, Mge_M(i), dPsi, params);
    J2(i) = MCU_Model(Cae2, Cax, Mge_M(i), dPsi, params);
    J3(i) = MCU_Model(Cae3, Cax, Mge_M(i), dPsi, params);
end

plot(Mge_mM, J1,'-b','linewidth',2);
plot(Mge_mM, J2,'-r','linewidth',2);
plot(Mge_mM, J3,'-g','linewidth',2);

errorbar(Data21(:,1),Data21(:,2),Data21(:,3),'o','Color','b','linewidth',1.2, ...
    'MarkerEdgeColor','b','MarkerFaceColor','b','Markersize',6);

errorbar(Data22(:,1),Data22(:,2),Data22(:,3),'^','Color','r','linewidth',1.2, ...
    'MarkerEdgeColor','r','MarkerFaceColor','r','Markersize',6);

errorbar(Data23(:,1),Data23(:,2),Data23(:,3),'d','Color','g','linewidth',1.2, ...
    'MarkerEdgeColor','g','MarkerFaceColor','g','Markersize',6);

axis([0 2.5 0 100]); box off; grid off

set(gca,'LineWidth',1.2,'FontSize',S.Axis, ...
    'XTick',0:0.5:2.5,'YTick',0:25:100);

ylabel('Ca^{2+} Uptake (nM s^{-1})','FontSize',S.Label);
xlabel('Extra-Matrix [Mg^{2+}] (mM)','FontSize',S.Label);

text(0.03,0.95,'H','Units','normalized','FontSize',S.Panel,'FontWeight','bold', ...
    'HorizontalAlignment','left','VerticalAlignment','top');

legend({'[Ca^{2+}]_c=0.5 \muM','[Ca^{2+}]_c=1.0 \muM', ...
    '[Ca^{2+}]_c=2.0 \muM'}, ...
    'Location','northeast','Box','off','FontSize',S.Legend);

end

%% =======================================================================
%  Panel 9: Szanda HEK simulation — J vs [Ca2+]_e across dPsi
%% =======================================================================
function Plot_Szanda_dPsi(ax, params)
S = FontStyle();
axes(ax); hold on;

Cae = (0.1:100:2600) * 1e-9;
Cax = 100e-9;
Mg = 0.5e-3;

Len = numel(Cae);

dPsi_mV = [150 170 190 210 230];
dPsi_V = dPsi_mV * 1e-3;
nPsi = numel(dPsi_V);

c = {'k','m','b','g','r'};

J_MCU = zeros(Len, nPsi);

for k = 1:nPsi
    for i = 1:Len
        J_MCU(i,k) = MCU_Model(Cae(i), Cax, Mg, dPsi_V(k), params);
    end
end

% Curve handles captured so the legend lists only these five entries.
h = gobjects(nPsi,1);

for k = 1:nPsi
    h(k) = plot(Cae*1e9, J_MCU(:,k), 'Color', c{k}, 'LineWidth', 2);
end

xlim([0 2500]);
ylim([0 100]);
box off; grid off

set(gca,'FontSize',S.Axis,'LineWidth',1.2);

xlabel('Extra-Matrix [Ca^{2+}] (nM)','FontSize',S.Label);
ylabel('Ca^{2+} Uptake (nM s^{-1})','FontSize',S.Label);

text(0.03,0.95,'I','Units','normalized','FontSize',S.Panel,'FontWeight','bold', ...
    'HorizontalAlignment','left','VerticalAlignment','top');

% ---- Curved arrow indicating increasing Delta Psi ----------------------
% HandleVisibility off keeps these lines out of the legend.
s  = linspace(0,1,120);
P0 = [2050 28];
P1 = [2230 55];
P2 = [1700 78];

bx = (1-s).^2*P0(1) + 2*(1-s).*s*P1(1) + s.^2*P2(1);
by = (1-s).^2*P0(2) + 2*(1-s).*s*P1(2) + s.^2*P2(2);

plot(bx, by, 'k', 'LineWidth', 1.8, 'HandleVisibility','off');

% Arrowhead at terminal end.
xr = diff(xlim);
yr = diff(ylim);

un = 2*(P2 - P1);
un = [un(1)/xr, un(2)/yr];
un = un/norm(un);

L = 0.045;
ang = 150*pi/180;

R1 = [cos(ang) -sin(ang); sin(ang) cos(ang)];
R2 = [cos(-ang) -sin(-ang); sin(-ang) cos(-ang)];

b1 = (R1*un')';
b2 = (R2*un')';

tip = [bx(end) by(end)];
p1  = tip + [b1(1)*xr, b1(2)*yr]*L;
p2  = tip + [b2(1)*xr, b2(2)*yr]*L;

plot([tip(1) p1(1)], [tip(2) p1(2)], 'k','LineWidth',1.8,'HandleVisibility','off');
plot([tip(1) p2(1)], [tip(2) p2(2)], 'k','LineWidth',1.8,'HandleVisibility','off');

legend(h, {'\Delta\Psi = 150 mV','\Delta\Psi = 170 mV','\Delta\Psi = 190 mV', ...
    '\Delta\Psi = 210 mV','\Delta\Psi = 230 mV'}, ...
    'Location','northwest','FontSize',S.Legend,'Box','off');

text(100,38,'[Mg^{2+}]_c = 0.5 mM','FontSize',S.Text);
text(100,30,'[Ca^{2+}]_m = 0.1 \muM','FontSize',S.Text);

end

%% =======================================================================
%  MCU_Model — mitochondrial Ca2+ uniporter flux (nmol/mg/s)
%% =======================================================================
function [MCU_Flux] = MCU_Model(Cae, Cax, Mg, dPsi, params)

% Thermodynamic constants
Z_Ca = 2;          % Valency of Ca
F = 96484.6;       % Faraday's constant (C/mol)
R = 8314e-3;       % Universal gas constant (J/mol/K)
T = 298;           % Temperature (K)
FRT = F/(R*T);     % 1/V

% Model parameters
X_CU  = params(1); % Uniporter activity coefficient (nmol/mg/s)
K_Ca  = params(2); % Ca binding constant (M)
K_Mg  = params(3); % Mg binding constant (M)
alpha = params(4); % Mg2+ inhibition scaling
nH = 2.7;          % Hill coefficient for membrane potential dependency

% Eyring-type voltage term
dPhi = Z_Ca*dPsi*FRT;

if (nH == 0 || dPhi == 0)
    E_dPhi = 1;
else
    E_dPhi = ((dPhi/nH)/sinh(dPhi/nH))^nH;
end

beta  = 0.5*(1 + log(E_dPhi)/dPhi);
exp_e = exp(+2*beta*dPhi);
exp_x = exp(-2*(1-beta)*dPhi);

Case = 1;   % Case 1: K_Ce = K_Cx | Case 2: asymmetric K_Ce ~= K_Cx

if Case == 1
    K_Ce = K_Ca;
    K_Cx = K_Ce;

    num = X_CU*((Cae./K_Ce).^2 * exp_e - (Cax./K_Ce).^2 * exp_x);

    denom = 1 + (Cae./K_Ce).^2 + Mg./K_Mg + ...
        (Cae./K_Ce).^2 .* (Mg./(alpha*K_Mg)) + ...
        (Cax./K_Cx).^2;

elseif Case == 2
    K_Ce = K_Ca;
    K_Cx = K_Ce * 10;

    num = X_CU*((Cae./K_Ce).^2 * exp_e - (Cax./K_Ce).^2 * exp_x);

    denom = 1 + (Cae./K_Ce).^2 + Mg./K_Mg + ...
        (Cae./K_Ce).^2 .* (Mg./(alpha*K_Mg)) + ...
        (Cax./K_Cx).^2;
end

MCU_Flux = num ./ denom;  % nmol/mg/s

end