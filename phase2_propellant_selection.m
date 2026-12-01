%% Phase 2: Propellant Selection, Weighted Trade Study, and Tank Sizing (MATLAB)
% Liquid Rocket Engine Design Project
% Theory & Data: Sutton, Biblarz, & Morehart,
%   Rocket Propulsion Elements, 10th Edition, Chapters 3, 5, & 7 (ISBN 978-1-394-18721-8)
%
% Requires helper function in the same folder:
%   - ideal_nozzle_cf.m
%
% Outputs:
%   - Command Window trade study, chamber-pressure justification, and tank sizing tables
%   - phase2_trade_study.csv
%   - phase2_propellant_trade_study_matlab.png
%   - phase2_tank_sizing_layout_matlab.png

clear; clc; close all;

%% 1. Global Constants & Baseline Engine Requirements
g0        = 9.80665;        % Standard gravity [m/s^2]
P_atm     = 101325.0;       % Sea-level ambient pressure [Pa]
Pc_ref    = 6894757.0;      % 1000 psia Sutton Table 5-5 reference pressure [Pa]
Pc_20     = 2.0e6;          % 2.0 MPa nominal chamber pressure [Pa]
Pc_25     = 2.5e6;          % 2.5 MPa justified design chamber pressure [Pa]

F         = 5000.0;         % Constant sea-level thrust [N]
tp        = 30.0;           % Propellant burn time [s]
ms_p1     = 25.0;           % Phase 1 structural/inert mass budget [kg]
mpay      = 10.0;           % Payload mass [kg]

eta_cstar = 0.96;           % Combustion efficiency (Sutton Ch. 3)
eta_CF    = 0.97;           % Nozzle efficiency (divergence + boundary layer)
eta_Isp   = eta_cstar * eta_CF; % 0.9312 overall delivered efficiency

%% 2. Trade Study Criteria & Weights (Sum = 1.00)
critNames = {'Specific Impulse', 'Density-Isp', 'Safety/Toxicity', 'Cooling', ...
             'Storability', 'Non-Cryo Handling', 'Ignition', 'Cost/Heritage'};
wMain = [0.22, 0.13, 0.20, 0.15, 0.08, 0.07, 0.07, 0.08];
wAlt  = [0.30, 0.18, 0.15, 0.12, 0.07, 0.06, 0.06, 0.06]; % Performance-heavy check

%% 3. Candidate Propellant Database (Sutton Tables 5-5 & 7-1)
cands = struct([]);

% 1. LOX / RP-1
cands(1).name      = 'LOX / RP-1';
cands(1).rho_o     = 1141.0;  cands(1).rho_f     = 807.0;
cands(1).Tboil_o   = 90.2;    cands(1).Tfreeze_o = 54.8;
cands(1).Tboil_f   = 489.0;   cands(1).Tfreeze_f = 225.0;
cands(1).r_peak    = 2.60;    cands(1).r_design  = 2.25;
cands(1).cstar_ref = 1785.0;  cands(1).T1_peak   = 3670.0;
cands(1).T1_des    = 3470.0;  cands(1).k_eff     = 1.19;
cands(1).M_mol     = 22.8;
cands(1).scores    = [5.0, 4.0, 4.0, 3.5, 2.5, 2.5, 3.0, 5.0];

% 2. LOX / Ethanol (anhydrous ethyl alcohol)
cands(2).name      = 'LOX / Ethanol';
cands(2).rho_o     = 1141.0;  cands(2).rho_f     = 789.0;
cands(2).Tboil_o   = 90.2;    cands(2).Tfreeze_o = 54.8;
cands(2).Tboil_f   = 351.5;   cands(2).Tfreeze_f = 159.0;
cands(2).r_peak    = 1.75;    cands(2).r_design  = 1.50;
cands(2).cstar_ref = 1715.0;  cands(2).T1_peak   = 3410.0;
cands(2).T1_des    = 3250.0;  cands(2).k_eff     = 1.19;
cands(2).M_mol     = 22.1;
cands(2).scores    = [3.5, 3.0, 4.5, 5.0, 2.5, 2.5, 3.0, 4.5];

% 3. N2O4 / MMH
cands(3).name      = 'N2O4 / MMH';
cands(3).rho_o     = 1447.0;  cands(3).rho_f     = 874.0;
cands(3).Tboil_o   = 294.3;   cands(3).Tfreeze_o = 261.9;
cands(3).Tboil_f   = 360.4;   cands(3).Tfreeze_f = 220.7;
cands(3).r_peak    = 2.16;    cands(3).r_design  = 1.65;
cands(3).cstar_ref = 1725.0;  cands(3).T1_peak   = 3395.0;
cands(3).T1_des    = 3150.0;  cands(3).k_eff     = 1.21;
cands(3).M_mol     = 21.4;
cands(3).scores    = [4.0, 4.5, 1.0, 4.0, 4.5, 4.5, 5.0, 1.5];

% 4. 90% H2O2 / RP-1
cands(4).name      = '90% H2O2 / RP-1';
cands(4).rho_o     = 1392.0;  cands(4).rho_f     = 807.0;
cands(4).Tboil_o   = 414.0;   cands(4).Tfreeze_o = 261.7;
cands(4).Tboil_f   = 489.0;   cands(4).Tfreeze_f = 225.0;
cands(4).r_peak    = 7.50;    cands(4).r_design  = 6.50;
cands(4).cstar_ref = 1650.0;  cands(4).T1_peak   = 2930.0;
cands(4).T1_des    = 2840.0;  cands(4).k_eff     = 1.19;
cands(4).M_mol     = 22.0;
cands(4).scores    = [2.5, 5.0, 2.5, 3.0, 3.5, 4.0, 4.5, 2.5];

%% 4. Evaluate All Four Candidates
fprintf('=== PHASE 2 PROPELLANT TRADE STUDY (2.0 MPa Nominal vs. 2.5 MPa Design) ===\n');
fprintf('Delivered Efficiency: eta_c* = %.2f, eta_CF = %.2f, eta_Isp = %.4f\n\n', ...
    eta_cstar, eta_CF, eta_Isp);

nC = numel(cands);
for i = 1:nC
    [cands(i).CF_ref, ~]              = ideal_nozzle_cf(cands(i).k_eff, Pc_ref, P_atm);
    [cands(i).CF_20, cands(i).eps_20] = ideal_nozzle_cf(cands(i).k_eff, Pc_20,  P_atm);
    [cands(i).CF_25, cands(i).eps_25] = ideal_nozzle_cf(cands(i).k_eff, Pc_25,  P_atm);

    % Mild dissociation reduction in c* at lower chamber pressures
    cands(i).Isp_th_ref = (cands(i).cstar_ref * cands(i).CF_ref) / g0;
    cands(i).Isp_th_20  = (cands(i).cstar_ref * 0.990 * cands(i).CF_20) / g0;
    cands(i).Isp_del_20 = cands(i).Isp_th_20 * eta_Isp;
    cands(i).Isp_th_25  = (cands(i).cstar_ref * 0.993 * cands(i).CF_25) / g0;
    cands(i).Isp_del_25 = cands(i).Isp_th_25 * eta_Isp;

    % Bulk density & density specific impulse (Sutton Ch. 7)
    r = cands(i).r_design;
    cands(i).rho_bulk  = (1.0 + r) / (r / cands(i).rho_o + 1.0 / cands(i).rho_f);
    cands(i).SG_bulk   = cands(i).rho_bulk / 1000.0;
    cands(i).Id_del_20 = cands(i).SG_bulk * cands(i).Isp_del_20;
    cands(i).Id_del_25 = cands(i).SG_bulk * cands(i).Isp_del_25;

    % Flow rates & usable propellant mass for F = 5 kN, tp = 30 s
    cands(i).mdot_20      = F / (cands(i).Isp_del_20 * g0);
    cands(i).mp_usable_20 = cands(i).mdot_20 * tp;
    cands(i).mdot_25      = F / (cands(i).Isp_del_25 * g0);
    cands(i).mdot_o_25    = cands(i).mdot_25 * (r / (1.0 + r));
    cands(i).mdot_f_25    = cands(i).mdot_25 * (1.0 / (1.0 + r));
    cands(i).mp_usable_25 = cands(i).mdot_25 * tp;
    cands(i).Vol_liq_25_L = (cands(i).mp_usable_25 / cands(i).rho_bulk) * 1000.0;

    cands(i).weighted_score = sum(wMain .* cands(i).scores);
    cands(i).alt_score      = sum(wAlt  .* cands(i).scores);

    fprintf('--- %s (r_peak=%.2f, r_des=%.2f, k_eff=%.2f) ---\n', ...
        cands(i).name, cands(i).r_peak, cands(i).r_design, cands(i).k_eff);
    fprintf('  [6.895 MPa Ref] CF_id=%.4f | Isp_th=%.1f s\n', cands(i).CF_ref, cands(i).Isp_th_ref);
    fprintf('  [2.0 MPa Nom]   CF_id=%.4f | Ae/At=%.3f | Isp_del=%.2f s | Id=%.1f s | mp_use=%.2f kg\n', ...
        cands(i).CF_20, cands(i).eps_20, cands(i).Isp_del_20, cands(i).Id_del_20, cands(i).mp_usable_20);
    fprintf('  [2.5 MPa Des]   CF_id=%.4f | Ae/At=%.3f | Isp_del=%.2f s | Id=%.1f s | mp_use=%.2f kg | V_liq=%.2f L\n', ...
        cands(i).CF_25, cands(i).eps_25, cands(i).Isp_del_25, cands(i).Id_del_25, cands(i).mp_usable_25, cands(i).Vol_liq_25_L);
    fprintf('  rho_bulk = %.1f kg/m^3 (SG=%.3f) | Weighted Score = %.3f/5.00 | Alt Score = %.3f/5.00\n\n', ...
        cands(i).rho_bulk, cands(i).SG_bulk, cands(i).weighted_score, cands(i).alt_score);
end

%% 5. Detailed Propellant & Tank Sizing for Winner: LOX / RP-1 (r = 2.25)
sel     = cands(1);
resFrac = 0.02;   % 2.0% residual/trapped propellant allowance
ullOx   = 0.10;   % 10.0% ullage for cryogenic LOX
ullFu   = 0.07;   % 7.0% ullage for storable RP-1

% Chamber pressure trade check (2.0 MPa vs. 2.5 MPa)
mp_load_20 = sel.mp_usable_20 * (1.0 + resFrac);
m0_20      = mp_load_20 + ms_p1 + mpay;
TW0_20     = F / (m0_20 * g0);

% Selected Pc = 2.5 MPa sizing
mo_usable = sel.mdot_o_25 * tp;
mf_usable = sel.mdot_f_25 * tp;
mp_usable = mo_usable + mf_usable;

mo_res    = mo_usable * resFrac;
mf_res    = mf_usable * resFrac;
mo_load   = mo_usable + mo_res;
mf_load   = mf_usable + mf_res;
mp_load   = mo_load + mf_load;

Vo_liq    = (mo_load / sel.rho_o) * 1000.0; % [L]
Vf_liq    = (mf_load / sel.rho_f) * 1000.0; % [L]
Vo_ull    = Vo_liq * ullOx;
Vf_ull    = Vf_liq * ullFu;
Vo_tank   = Vo_liq + Vo_ull;
Vf_tank   = Vf_liq + Vf_ull;
V_tot     = Vo_tank + Vf_tank;

% 6061-T6 aluminum cylindrical tanks with hemispherical domes
Pc_MPa    = 2.50;
dP_inj    = 0.50;   % 20% of Pc for injector stiffness (Sutton Ch. 8)
dP_feed   = 0.30;   % valves, lines, fittings, cooling jacket
P_tank    = Pc_MPa + dP_inj + dP_feed; % 3.30 MPa MEOP

Di        = 0.190;  % Tank inner diameter [m] (inside 0.200 m Phase 1 airframe OD)
Ri        = Di / 2.0;
tw        = 0.0025; % Wall thickness [m] (2.5 mm)
Do        = Di + 2.0 * tw;
rho_Al    = 2700.0; % 6061-T6 aluminum density [kg/m^3]
Sy_Al     = 276.0;  % Yield strength [MPa]
Su_Al     = 310.0;  % Ultimate tensile strength [MPa]

sigma_hoop = (P_tank * Ri) / tw;
SF_yield   = Sy_Al / sigma_hoop;
SF_ult     = Su_Al / sigma_hoop;

Ai        = pi * Ri^2;
V_domes   = (4.0 / 3.0) * pi * Ri^3; % Two hemispherical domes = 1 sphere [m^3]

L_cyl_o   = (Vo_tank / 1000.0 - V_domes) / Ai;
L_tot_o   = L_cyl_o + Di;
L_cyl_f   = (Vf_tank / 1000.0 - V_domes) / Ai;
L_tot_f   = L_cyl_f + Di;

% Tank dry mass (shell + 15% weld/boss/flange factor)
Rm        = Ri + tw / 2.0;
m_tank_o  = (2*pi*Rm*L_cyl_o + 4*pi*Rm^2) * tw * rho_Al * 1.15;
m_tank_f  = (2*pi*Rm*L_cyl_f + 4*pi*Rm^2) * tw * rho_Al * 1.15;

% Regulated Helium COPV pressurant estimate (30 MPa initial storage)
R_He      = 2077.0;  % [J/(kg*K)]
k_He      = 1.667;
P_copv    = 30.0;    % [MPa]
T_He_o    = 180.0;   % Effective collapsed He temp in LOX tank [K]
T_He_f    = 260.0;   % Effective He temp in RP-1 tank [K]
m_He_o    = (P_tank * 1e6 * (Vo_tank / 1000.0)) / (R_He * T_He_o) * (k_He / (1.0 - P_tank / P_copv));
m_He_f    = (P_tank * 1e6 * (Vf_tank / 1000.0)) / (R_He * T_He_f) * (k_He / (1.0 - P_tank / P_copv));
m_He_tot  = m_He_o + m_He_f;
V_copv_L  = (m_He_tot * R_He * 293.0) / (P_copv * 1e6) * 1000.0;

m0_25     = mp_load + ms_p1 + mpay;
TW0_25    = F / (m0_25 * g0);

fprintf('=== CHAMBER PRESSURE JUSTIFICATION (2.0 MPa Nominal vs. 2.5 MPa Design) ===\n');
fprintf('  At 2.0 MPa: Isp_del = %.2f s | mp_load (+2%% res) = %.2f kg | m0 = %.2f kg | T/W0 = %.3f\n', ...
    sel.Isp_del_20, mp_load_20, m0_20, TW0_20);
fprintf('  At 2.5 MPa: Isp_del = %.2f s | mp_load (+2%% res) = %.2f kg | m0 = %.2f kg | T/W0 = %.3f\n\n', ...
    sel.Isp_del_25, mp_load, m0_25, TW0_25);

fprintf('=== SELECTED PROPELLANT & TANK SIZING: LOX / RP-1 (r = 2.25, Pc = 2.5 MPa) ===\n');
fprintf('  Delivered SL Isp = %.2f s | Total mdot = %.4f kg/s | Ae/At = %.3f\n', ...
    sel.Isp_del_25, sel.mdot_25, sel.eps_25);
fprintf('  LOX: mdot_o = %.4f kg/s | usable = %.2f kg | +2%% res = %.2f kg | loaded = %.2f kg\n', ...
    sel.mdot_o_25, mo_usable, mo_res, mo_load);
fprintf('  RP1: mdot_f = %.4f kg/s | usable = %.2f kg | +2%% res = %.2f kg | loaded = %.2f kg\n', ...
    sel.mdot_f_25, mf_usable, mf_res, mf_load);
fprintf('  LOX Vol: liq = %.2f L | +10%% ullage = %.2f L | tank = %.2f L (L_tot = %.3f m, m_tank = %.2f kg)\n', ...
    Vo_liq, Vo_ull, Vo_tank, L_tot_o, m_tank_o);
fprintf('  RP1 Vol: liq = %.2f L | +7%% ullage  = %.2f L | tank = %.2f L (L_tot = %.3f m, m_tank = %.2f kg)\n', ...
    Vf_liq, Vf_ull, Vf_tank, L_tot_f, m_tank_f);
fprintf('  Total Tank Vol = %.2f L | Combined Length = %.3f m | Combined Mass = %.2f kg\n', ...
    V_tot, L_tot_o + L_tot_f, m_tank_o + m_tank_f);
fprintf('  6061-T6 MEOP = %.2f MPa | Hoop Stress = %.1f MPa | SF_yield = %.2f | SF_ult = %.2f\n', ...
    P_tank, sigma_hoop, SF_yield, SF_ult);
fprintf('  Regulated He (30 MPa COPV): m_He = %.3f kg | COPV Volume = %.2f L\n\n', m_He_tot, V_copv_L);

%% 6. Export Trade Study CSV
T_trade = table( ...
    {cands.name}', [cands.r_peak]', [cands.r_design]', [cands.T1_des]', [cands.k_eff]', ...
    [cands.cstar_ref]', [cands.Isp_th_ref]', [cands.Isp_del_20]', [cands.Isp_del_25]', ...
    [cands.rho_bulk]', [cands.Id_del_25]', [cands.mdot_25]', [cands.mp_usable_25]', ...
    [cands.Vol_liq_25_L]', [cands.weighted_score]', [cands.alt_score]', ...
    'VariableNames', {'Candidate', 'r_peak', 'r_design', 'T1_des_K', 'k_eff', ...
                      'cstar_ref_ms', 'Isp_th_ref_s', 'Isp_del_20MPa_s', 'Isp_del_25MPa_s', ...
                      'rho_bulk_kgm3', 'Density_Isp_25MPa_s', 'mdot_25MPa_kgs', ...
                      'mp_usable_25MPa_kg', 'V_liq_25MPa_L', 'Weighted_Score', 'Alt_Weighted_Score'});
writetable(T_trade, 'phase2_trade_study.csv');
fprintf('Exported CSV: phase2_trade_study.csv\n');

%% 7. Figure 1: Propellant Trade Study (Performance & Weighted Decision Matrix)
fig1 = figure('Color', 'w', 'Position', [70, 70, 1450, 650]);

% Panel (a): Delivered Isp vs Density-Isp
subplot(1, 2, 1); hold on; grid on; box on;
perfData = [[cands.Isp_del_25]', [cands.Id_del_25]'];
b1 = bar(1:nC, perfData, 'grouped');
b1(1).FaceColor = [40, 115, 190] / 255;
b1(2).FaceColor = [225, 125, 40] / 255;

yline(250, '--', 'Color', [0.43, 0.43, 0.57], 'LineWidth', 1.3, 'HandleVisibility', 'off');
text(0.55, 266, 'Phase 1 Assumed I_s (250 s)', 'FontAngle', 'italic', 'Color', [0.31, 0.31, 0.45], 'FontSize', 9);

off2 = [-0.145, 0.145];
for j = 1:2
    if isprop(b1(j), 'XEndPoints'), xPos = b1(j).XEndPoints; else, xPos = (1:nC) + off2(j); end
    for i = 1:nC
        text(xPos(i), perfData(i, j) + 5, sprintf('%.1f', perfData(i, j)), ...
            'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 9);
    end
end

xLabA = cell(1, nC);
for i = 1:nC
    xLabA{i} = sprintf('%s\nr=%.2f, SG=%.2f', cands(i).name, cands(i).r_design, cands(i).SG_bulk);
end
set(gca, 'XTick', 1:nC, 'XTickLabel', xLabA, 'FontSize', 9.5);
ylim([0, 320]);
ylabel('Specific Impulse / Density-I_s (s)', 'FontWeight', 'bold');
title('(a) Delivered Sea-Level I_s vs. Density Specific Impulse (2.5 MPa)', 'FontWeight', 'bold');
legend({'Delivered Sea-Level I_s (s)', 'Density Specific Impulse, SG \times I_s (s)'}, 'Location', 'northwest');

% Panel (b): Stacked Weighted Decision Matrix
subplot(1, 2, 2); hold on; grid on; box on;
stackData = zeros(nC, numel(wMain));
for i = 1:nC
    stackData(i, :) = wMain .* cands(i).scores;
end
b2 = bar(1:nC, stackData, 'stacked', 'BarWidth', 0.55);
stackCols = [35 105 180; 75 155 215; 45 165 120; 235 145 45; ...
             145 105 195; 195 85 85; 100 175 175; 140 145 155] / 255;
for k = 1:numel(wMain)
    b2(k).FaceColor = stackCols(k, :);
    b2(k).EdgeColor = 'w';
end

for i = 1:nC
    tot = cands(i).weighted_score;
    if i == 1
        lbl = sprintf('%.2f (Selected)', tot);
        col = [15, 75, 140] / 255;
    else
        lbl = sprintf('%.2f', tot);
        col = [0, 0, 0];
    end
    text(i, tot + 0.10, lbl, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Color', col, 'FontSize', 9.5);
end

xLabB = cell(1, nC);
for i = 1:nC
    xLabB{i} = sprintf('%s\nAlt wt: %.2f', cands(i).name, cands(i).alt_score);
end
set(gca, 'XTick', 1:nC, 'XTickLabel', xLabB, 'FontSize', 9.5);
ylim([0, 5.0]);
ylabel('Weighted Score (1-5 Scale)', 'FontWeight', 'bold');
title('(b) Weighted Decision Matrix Score Breakdown (Max = 5.00)', 'FontWeight', 'bold');

legTxt = cell(1, numel(critNames));
for k = 1:numel(critNames)
    legTxt{k} = sprintf('%s (%.0f%%)', critNames{k}, wMain(k) * 100);
end
legend(legTxt, 'Location', 'northeast', 'NumColumns', 2, 'FontSize', 8);

if exist('sgtitle', 'file')
    sgtitle('Phase 2 Propellant Trade Study (Pc = 2.5 MPa SL, Delivered Efficiency = 93.1% | Sutton 10th Ed. Ch. 5 & 7)', ...
        'FontWeight', 'bold', 'FontSize', 12);
end
save_figure(fig1, 'phase2_propellant_trade_study_matlab.png');

%% 8. Figure 2: Tank Volume & Mass Breakdown
fig2 = figure('Color', 'w', 'Position', [100, 100, 1050, 520]);
hold on; grid on; box on;

baseVals = [Vo_liq, Vf_liq, Vo_liq + Vf_liq, mo_load];
topVals  = [Vo_ull, Vf_ull, Vo_ull + Vf_ull, mf_load];
bt = bar(1:4, [baseVals', topVals'], 'stacked', 'BarWidth', 0.52);
bt(1).FaceColor = [45, 130, 205] / 255;
bt(2).FaceColor = [225, 145, 70] / 255;

for i = 1:4
    tot = baseVals(i) + topVals(i);
    text(i, tot + 2.2, sprintf('%.2f', tot), 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 10);
end

set(gca, 'XTick', 1:4, 'XTickLabel', { ...
    sprintf('LOX Tank\n(L=%.3f m, Vol L)', L_tot_o), ...
    sprintf('RP-1 Tank\n(L=%.3f m, Vol L)', L_tot_f), ...
    'Total Tank\nVolume (L)', ...
    'Loaded Propellant\nMass (kg)'}, 'FontSize', 9.5);
ylim([0, 82]);
ylabel('Volume (Liters) / Mass (kg)', 'FontWeight', 'bold');
title(sprintf('Phase 2 Selected LOX / RP-1 Tank Sizing (r = 2.25, P_c = 2.5 MPa, MEOP = %.2f MPa, SF_y = %.2f)', ...
    P_tank, SF_yield), 'FontWeight', 'bold', 'FontSize', 11.5);
legend({'Liquid Propellant Volume (or LOX Mass)', 'Ullage Allowance: 10% LOX / 7% RP-1 (or RP-1 Mass)'}, ...
    'Location', 'northwest');

save_figure(fig2, 'phase2_tank_sizing_layout_matlab.png');
fprintf('Saved MATLAB figures: phase2_propellant_trade_study_matlab.png, phase2_tank_sizing_layout_matlab.png\n');

%% Helper: Save Figure Across MATLAB Versions
function save_figure(figHandle, filename)
    if exist('exportgraphics', 'file')
        exportgraphics(figHandle, filename, 'Resolution', 200);
    else
        print(figHandle, filename, '-dpng', '-r200');
    end
end
