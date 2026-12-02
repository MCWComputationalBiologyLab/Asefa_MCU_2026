close all; clear; clc;
% =========================================================================
% Figure 7
%   Four conditions: WT / MICU2-KO / MICU1-KO / MCU-KO (no MCU)
%   Repeated Ca2+ pulses at t = 500,600,700,800,900 s.
% =========================================================================

%% Paths:
addpath('.\Cation_Fluxes')

USE_INACTIVATION = 0;   % 0 -> P_open_x = 1 ; 1 -> P_open_x = S_O + S_R

%% Parameters
p = cation_params();

p.Vmax_MCU = 3*p.Vmax_MCU;         
p.use_inactivation = USE_INACTIVATION;
p.Ca_Pulse = 200e-9; 

t_end  = 1000;
t_adds = [500, 600, 700, 800, 900];
options = odeset('RelTol',1e-12,'AbsTol',1e-10,'NonNegative',1:13);

%% Initial conditions (13-state)
IC0 = p.IC0;

%%  Figure layout 
xLims = [440, 1000];  Pr = [0.6 0.4 0.8];
figure(9); clf; set(gcf,'Position',[160,160,1550,600]);
axBlank = nexttile; axis(axBlank,'off');
axPopen = nexttile; hold(axPopen,'on'); ylabel(axPopen,'P_{Open} (unitless)'); xlabel(axPopen,'Time (s)');
xlim(axPopen,xLims); ylim(axPopen,[0 0.55]); yticks(axPopen,0:0.1:0.3); set(axPopen,'FontSize',14);
axCx = nexttile; hold(axCx,'on'); ylabel(axCx,'[Ca^{2+}]_m (\muM)'); xlabel(axCx,'Time (s)');
xlim(axCx,xLims); ylim(axCx,[0.046,0.076]); yticks(axCx,0:0.01:0.5); set(axCx,'FontSize',14);
axCe = nexttile; hold(axCe,'on'); ylabel(axCe,'[Ca^{2+}]_c (nM)'); xlabel(axCe,'Time (s)');
xlim(axCe,xLims); ylim(axCe,[0,1000]); yticks(axCe,0:200:1000); set(axCe,'FontSize',14);
axJmcu = nexttile; hold(axJmcu,'on'); ylabel(axJmcu,'J_{MCUx} (nmol mg^{-1} s^{-1})'); xlabel(axJmcu,'Time (s)');
xlim(axJmcu,xLims); set(axJmcu,'FontSize',14); 
axBPCa = nexttile; hold(axBPCa,'on'); ylabel(axBPCa,'[BPCa]_m (\muM)'); xlabel(axBPCa,'Time (s)');
xlim(axBPCa,xLims); ylim(axBPCa,[450,750]); yticks(axBPCa,0:100:1600); set(axBPCa,'FontSize',14);

%%  Simulate + plot the four conditions 
% WT
pA = p; pA.mode = 'WT';
[tA,yA] = simulate_all_segments(IC0, t_adds, t_end, pA, options);
plot_cond(axPopen,axCx,axCe,axJmcu,axBPCa, tA,yA,pA, [0 0 0], 'WT',       true);
% MICU2-KO
pB = p; pB.mode = 'MICU2KO';
[tB,yB] = simulate_all_segments(IC0, t_adds, t_end, pB, options);
plot_cond(axPopen,axCx,axCe,axJmcu,axBPCa, tB,yB,pB, [0 0 1], 'MICU2-KO', true);
% MICU1-KO
pC = p; pC.mode = 'MICU1KO';
[tC,yC] = simulate_all_segments(IC0, t_adds, t_end, pC, options);
plot_cond(axPopen,axCx,axCe,axJmcu,axBPCa, tC,yC,pC, [1 0 0], 'MICU1-KO', true);
% MCU-KO (no MCU) -- no P_open trace
pN = p; pN.mode = 'NO_MCU';
[tN,yN] = simulate_all_segments(IC0, t_adds, t_end, pN, options);
plot_cond(axPopen,axCx,axCe,axJmcu,axBPCa, tN,yN,pN, Pr, 'MCU-KO', false);

lg = legend(axCe, 'Location','northwest'); set(lg,'Box','off');

%%  local simulation
function [t_all, y_all] = simulate_all_segments(IC0, t_adds, t_end, p, opts)
    t_all = [];  y_all = [];  IC_now = IC0;  t_prev = 0;
    for j = 1:numel(t_adds)
        p.t_Ca_add = t_adds(j);
        ode = @(t,y) cation_dynamics_odes(t,y,p);
        [t_seg, y_seg] = ode15s(ode, t_prev:0.1:t_adds(j), IC_now, opts);
        if j == 1
            t_all = [t_all; t_seg];        y_all = [y_all; y_seg];
        else
            t_all = [t_all; t_seg(2:end)]; y_all = [y_all; y_seg(2:end,:)];
        end
        IC_now = y_seg(end,:);  t_prev = t_adds(j);
    end
    p.t_Ca_add = t_adds(end);
    ode = @(t,y) cation_dynamics_odes(t,y,p);
    [t_seg, y_seg] = ode15s(ode, t_prev:0.1:t_end, IC_now, opts);
    t_all = [t_all; t_seg(2:end)];  y_all = [y_all; y_seg(2:end,:)];
end

function plot_cond(axPopen,axCx,axCe,axJmcu,axBPCa, t,y,p, col, dispName, showPopen)
    f = cation_fluxes(t, y, p);
    Ca_e = y(:,5);  Ca_x = y(:,6);
    [~, BPCa] = Ca_Buffering_in(Ca_x);
    if showPopen
        plot(axPopen, t, f.G, '-','Color',col,'LineWidth',2.0);
    end
    plot(axCx,   t, Ca_x*1e6,    '-','Color',col,'LineWidth',2.0);
    plot(axCe,   t, Ca_e*1e9,    '-','Color',col,'LineWidth',2.0,'DisplayName',dispName);
    plot(axJmcu, t, f.J_MCU*1e3, '-','Color',col,'LineWidth',2.0);
    plot(axBPCa, t, BPCa*1e6,    '-','Color',col,'LineWidth',2.0);
end
