close all; clear; clc;
% =========================================================================
% Figure 6 
% =========================================================================

%% Paths:
addpath('.\Cation_Fluxes')

%% ---- Toggle biphasic [Ca2+]m regulation (all conditions) ----
USE_INACTIVATION = 0;    % 0 -> P_open_x = 1 ; 1 -> P_open_x = S_O + S_R

%% ---- Base parameters common to both runs ----
pBase = cation_params();
pBase.use_inactivation = USE_INACTIVATION;
pBase.t_Ca_add = 700;  
t_end = 1100;

options = odeset('RelTol',1e-12,'AbsTol',1e-10,'MaxStep',0.2,'NonNegative',1:13,'Refine',1);

col_k = [0 0 0]; col_b = [0 0 1]; col_r = [1 0 0];

%% =======================================================================
%  RUN #1 
%% =======================================================================

p = pBase;
p.Ca_Pulse = 0.3e-6;

%% Initial conditions (13-state)
IC0 = p.IC0;

figure(701); clf; set(gcf,'Position',[60,160,1400,600]);
axBlank = nexttile; axis(axBlank,'off');
axP = nexttile; hold(axP,'on'); ylabel(axP,'P_{Open} (unitless)'); xlabel(axP,'Time (s)');
xlim(axP,[650 1000]); xticks(axP,700:100:1000); ylim(axP,[0 0.35]); yticks(axP,0:0.1:0.2); set(axP,'FontSize',14);
axCx = nexttile; hold(axCx,'on'); ylabel(axCx,'[Ca^{2+}]_m (\muM)'); xlabel(axCx,'Time (s)');
xlim(axCx,[650 1000]); xticks(axCx,700:100:1000); ylim(axCx,[0.048 0.062]); yticks(axCx,0.008:0.004:0.5); set(axCx,'FontSize',14);
axCe = nexttile; hold(axCe,'on'); ylabel(axCe,'[Ca^{2+}]_c (nM)'); xlabel(axCe,'Time (s)');
xlim(axCe,[650 1000]); xticks(axCe,700:100:1000); ylim(axCe,[0 470]); set(axCe,'FontSize',14);
axJ = nexttile; hold(axJ,'on'); ylabel(axJ,'J_{MCUx} (nmol mg^{-1} s^{-1})'); xlabel(axJ,'Time (s)');
xlim(axJ,[650 1000]); set(axJ,'FontSize',14); %ylim(axJ,[0 0.0230]); yticks(axJ,0:0.006:.1); 
axBP = nexttile; hold(axBP,'on'); ylabel(axBP,'[BPCa]_m (\muM)'); xlabel(axBP,'Time (s)');
xlim(axBP,[650 1000]); xticks(axBP,700:100:1000); ylim(axBP,[470 620]); yticks(axBP,80:40:1400); set(axBP,'FontSize',14);

% WT
pW = p; pW.mode = 'WT';
[tW,yW] = ode15s(@(t,y) cation_dynamics_odes(t,y,pW), [0 t_end], IC0, options);
plot_one(axP,axCx,axCe,axJ,axBP, tW,yW,pW, col_k,'nM');
% MICU2-KO
pB = p; pB.mode = 'MICU2KO';
[tB,yB] = ode15s(@(t,y) cation_dynamics_odes(t,y,pB), [0 t_end], IC0, options);
plot_one(axP,axCx,axCe,axJ,axBP, tB,yB,pB, col_b,'nM');
% MICU1-KO (constitutively open, G_open = 1)
pR = p; pR.mode = 'MICU1KO'; pR.G_open = 1.0;
[tR,yR] = ode15s(@(t,y) cation_dynamics_odes(t,y,pR), [0 t_end], IC0, options);
plot_one(axP,axCx,axCe,axJ,axBP, tR,yR,pR, col_r,'nM');

%legend(axJ, {'WT','MICU2-KO','MICU1-KO'}, 'Location','northeast', 'Box','off');

%% =======================================================================
%  RUN #2
%% =======================================================================

t_dense = linspace(0, t_end, 1600);
t_focus = linspace(pBase.t_Ca_add-10, pBase.t_Ca_add+10, 400);
t_eval  = unique([t_dense, t_focus]);
t_eval  = t_eval(t_eval >= 0 & t_eval <= t_end);

p2 = pBase;            
p2.kz_on = p2.kz_off/(0.75e-6)^2;     % RUN #2 KO Kd^2
p2.Ca_Pulse = 3e-6;

figure(702); clf; set(gcf,'Position',[160,160,1350,600]);
axBlank = nexttile; axis(axBlank,'off');
axP = nexttile; hold(axP,'on'); ylabel(axP,'P_{Open} (unitless)'); xlabel(axP,'Time (s)');
xlim(axP,[650 1000]); ylim(axP,[0 1.04]); set(axP,'FontSize',14);
axCx = nexttile; hold(axCx,'on'); ylabel(axCx,'[Ca^{2+}]_m (\muM)'); xlabel(axCx,'Time (s)');
xlim(axCx,[650 1000]); ylim(axCx,[0.03 0.22]); yticks(axCx,0:0.05:0.5); set(axCx,'FontSize',14);
axCe = nexttile; hold(axCe,'on'); ylabel(axCe,'[Ca^{2+}]_c (\muM)'); xlabel(axCe,'Time (s)');
xlim(axCe,[650 1000]); ylim(axCe,[0 3.5]); set(axCe,'FontSize',14);
axJ = nexttile; hold(axJ,'on'); ylabel(axJ,'J_{MCUx} (nmol mg^{-1} s^{-1})'); xlabel(axJ,'Time (s)');
xlim(axJ,[650 1000]); ylim(axJ,[0 0.017]); yticks(axJ,0:0.005:.1); set(axJ,'FontSize',14);
axBP = nexttile; hold(axBP,'on'); ylabel(axBP,'[BPCa]_m (\muM)'); xlabel(axBP,'Time (s)');
xlim(axBP,[650 1000]); ylim(axBP,[300 2000]); yticks(axBP,0:500:2000); set(axBP,'FontSize',14);

% WT
pW = p2; pW.mode = 'WT';
[tW,yW] = ode15s(@(t,y) cation_dynamics_odes(t,y,pW), t_eval, IC0, options);
plot_one(axP,axCx,axCe,axJ,axBP, tW,yW,pW, col_k,'uM');
% MICU2-KO
pB = p2; pB.mode = 'MICU2KO';
[tB,yB] = ode15s(@(t,y) cation_dynamics_odes(t,y,pB), t_eval, IC0, options);
plot_one(axP,axCx,axCe,axJ,axBP, tB,yB,pB, col_b,'uM');
% MICU1-KO
pR = p2; pR.mode = 'MICU1KO'; pR.G_open = 1.0;
[tR,yR] = ode15s(@(t,y) cation_dynamics_odes(t,y,pR), t_eval, IC0, options);
plot_one(axP,axCx,axCe,axJ,axBP, tR,yR,pR, col_r,'uM');

%legend(axCe, {'WT','MICU2-KO','MICU1-KO'}, 'Location','northeast', 'Box','off');

%%  local Simulation
function plot_one(axP,axCx,axCe,axJ,axBP, t,y,p, col, ceUnit)
    f = cation_fluxes(t, y, p);
    Ca_e = y(:,5);  Ca_x = y(:,6);
    [~, BPCa] = Ca_Buffering_in(Ca_x);
    if strcmpi(ceUnit,'nM'), ce = Ca_e*1e9; else, ce = Ca_e*1e6; end
    plot(axP,  t, f.G,          '-','Color',col,'LineWidth',2.0);  % effective gate
    plot(axCx, t, Ca_x*1e6,     '-','Color',col,'LineWidth',2.0);
    plot(axCe, t, ce,           '-','Color',col,'LineWidth',2.0);
    plot(axJ,  t, f.J_MCU*1e3,  '-','Color',col,'LineWidth',2.0);
    plot(axBP, t, BPCa*1e6,     '-','Color',col,'LineWidth',2.0);
end
