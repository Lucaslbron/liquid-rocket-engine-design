%% Phase 2 Supplement: RP-1 Compatible Structural Material Trade Study (MATLAB)
% Compares candidate tank/hardware alloys on Tank Shell Mass, Yield Strength,
% Specific Strength, Relative Cost, and RP-1 / LOX Compatibility.
%
% Sized to Phase 2 closed-loop tank geometry:
%   - RP-1 Fuel Tank:        26.11 L (Di = 190 mm, L_cyl = 0.794 m, hemispherical domes)
%   - Combined LOX + RP-1:   68.82 L (LOX L_cyl = 1.380 m + RP-1 L_cyl = 0.794 m)
%   - Tank MEOP:             3.30 MPa, Target Safety Factor on Yield SF_y >= 2.20
%   - Mass factor:           +15% for welds, end-dome bosses, and fittings
%
% Reference data file:
%   - Phase_2_Dependencies/material_properties_reference.csv
%
% Outputs (saved to Phase_2_Outputs/ if present, otherwise current folder):
%   - material_comparison_data.csv
%   - material_selection_mass_strength_cost.png

clear; close all;

%% 1. Tank Design Basis (Carried Directly from Phase 2)
P_tank = 3.30;      % Tank MEOP [MPa]
Ri     = 0.095;     % Tank inner radius [m] (Di = 190 mm)
SF_y   = 2.20;      % Target yield safety factor [-]
Lcyl_f = 0.794;     % RP-1 tank cylindrical length [m]
Lcyl_o = 1.380;     % LOX tank cylindrical length [m]
weld_f = 1.15;      % +15% allowance for welds, bosses, and ports

%% 2. Candidate Material Database (RP-1 Compatible Alloys)
% Properties: ASM / MMPDS room-temp yield strength & density; Sutton Ch. 7 LOX/RP-1 compatibility
mats = struct([]);

mats(1).name        = '6061-T6 Al (Selected)';
mats(1).short_name  = {'6061-T6 Al', '(Selected)'};
mats(1).rho         = 2700.0;   % [kg/m^3]
mats(1).Sy          = 276.0;    % [MPa]
mats(1).tw_prac_mm  = 2.50;     % Practical manufacturable/buckling min wall [mm]
mats(1).cost_usd_kg = 5.0;      % Approx. raw stock [USD/kg]
mats(1).cost_idx    = 1.3;      % Relative material + fab cost index (1=lowest, 5=highest)
mats(1).compat_tag  = 'RP-1 & LOX OK';
mats(1).rp1_compat  = 'Compatible';
mats(1).lox_compat  = 'Compatible (ductile at 90 K)';
mats(1).verdict     = 'Selected - best mass/cost balance inside 25 kg dry budget';
mats(1).color       = [20, 145, 95] / 255;

mats(2).name        = '2219-T87 Al';
mats(2).short_name  = {'2219-T87 Al', ''};
mats(2).rho         = 2840.0;
mats(2).Sy          = 393.0;
mats(2).tw_prac_mm  = 2.00;
mats(2).cost_usd_kg = 22.0;
mats(2).cost_idx    = 3.4;
mats(2).compat_tag  = 'RP-1 & LOX OK';
mats(2).rp1_compat  = 'Compatible';
mats(2).lox_compat  = 'Excellent (aerospace cryo standard)';
mats(2).verdict     = 'Best aerospace upgrade; ~3-4x raw material cost';
mats(2).color       = [40, 115, 195] / 255;

mats(3).name        = '7075-T6 Al';
mats(3).short_name  = {'7075-T6 Al', ''};
mats(3).rho         = 2810.0;
mats(3).Sy          = 503.0;
mats(3).tw_prac_mm  = 2.00;
mats(3).cost_usd_kg = 9.0;
mats(3).cost_idx    = 2.5;
mats(3).compat_tag  = 'RP-1 OK / Non-Weld';
mats(3).rp1_compat  = 'Compatible';
mats(3).lox_compat  = 'Poor (non-TIG-weldable, lower cryo toughness)';
mats(3).verdict     = 'Rejected - not TIG-weldable; requires heavy bolted closures';
mats(3).color       = [145, 105, 195] / 255;

mats(4).name        = '304L Stainless';
mats(4).short_name  = {'304L SS', ''};
mats(4).rho         = 8000.0;
mats(4).Sy          = 205.0;
mats(4).tw_prac_mm  = 3.40;
mats(4).cost_usd_kg = 6.0;
mats(4).cost_idx    = 2.2;
mats(4).compat_tag  = 'RP-1 & LOX OK';
mats(4).rp1_compat  = 'Compatible';
mats(4).lox_compat  = 'Excellent (ductile at 90 K)';
mats(4).verdict     = 'Rejected for tanks (48.7 kg); selected for chamber shell & lines';
mats(4).color       = [225, 125, 40] / 255;

mats(5).name        = 'Ti-6Al-4V';
mats(5).short_name  = {'Ti-6Al-4V', ''};
mats(5).rho         = 4430.0;
mats(5).Sy          = 880.0;
mats(5).tw_prac_mm  = 1.25;
mats(5).cost_usd_kg = 45.0;
mats(5).cost_idx    = 4.8;
mats(5).compat_tag  = 'RP-1 Only (No LOX!)';
mats(5).rp1_compat  = 'Compatible';
mats(5).lox_compat  = 'PROHIBITED (impact-sensitive ignition in LOX, Sutton Ch. 7)';
mats(5).verdict     = 'Disqualified - LOX ignition hazard and highest cost';
mats(5).color       = [205, 65, 55] / 255;

%% 3. Compute Hoop-Stress Wall Thickness, Specific Strength & Tank Masses
nM = numel(mats);
fprintf('=== RP-1 COMPATIBLE MATERIAL COMPARISON (MEOP = %.2f MPa, SF_y >= %.2f) ===\n', P_tank, SF_y);
fprintf('%-22s | %7s | %8s | %7s | %7s | %9s | %10s | %7s\n', ...
    'Material', 'Sy(MPa)', 'Sy/rho', 'tw_min', 'tw_use', 'RP1 (kg)', 'Comb (kg)', 'CostIdx');
fprintf('%s\n', repmat('-', 1, 95));

for i = 1:nM
    mats(i).spec_strength = (mats(i).Sy * 1e3) / mats(i).rho; % [kN*m/kg]
    mats(i).tw_min_mm     = (SF_y * P_tank * (Ri * 1e3)) / mats(i).Sy;
    mats(i).tw_use_mm     = max(mats(i).tw_min_mm, mats(i).tw_prac_mm);

    tw_m = mats(i).tw_use_mm / 1e3;
    Rm   = Ri + tw_m / 2.0;
    Af   = 2*pi*Rm*Lcyl_f + 4*pi*Rm^2; % RP-1 tank surface area (cyl + 2 hemispheres)
    Ao   = 2*pi*Rm*Lcyl_o + 4*pi*Rm^2; % LOX tank surface area

    mats(i).m_rp1_kg  = Af * tw_m * mats(i).rho * weld_f;
    mats(i).m_comb_kg = (Af + Ao) * tw_m * mats(i).rho * weld_f;
    mats(i).sf_actual = mats(i).Sy / ((P_tank * (Ri * 1e3)) / mats(i).tw_use_mm);

    fprintf('%-22s | %7.0f | %8.1f | %6.2f  | %6.2f  | %9.2f | %10.2f | %7.1f\n', ...
        mats(i).name, mats(i).Sy, mats(i).spec_strength, mats(i).tw_min_mm, ...
        mats(i).tw_use_mm, mats(i).m_rp1_kg, mats(i).m_comb_kg, mats(i).cost_idx);
end

%% 4. Export Computed Tabular Data to CSV
outDir = 'Phase_2_Outputs';
if ~exist(outDir, 'dir')
    outDir = '.';
end

T_mat = table( ...
    {mats.name}', [mats.rho]', [mats.Sy]', [mats.spec_strength]', ...
    [mats.tw_min_mm]', [mats.tw_use_mm]', [mats.sf_actual]', ...
    [mats.m_rp1_kg]', [mats.m_comb_kg]', [mats.cost_usd_kg]', [mats.cost_idx]', ...
    {mats.rp1_compat}', {mats.lox_compat}', {mats.verdict}', ...
    'VariableNames', {'Material', 'Density_kgm3', 'Yield_Strength_MPa', 'Specific_Strength_kNm_kg', ...
                      'Min_Wall_mm', 'Practical_Wall_mm', 'Actual_SF_yield', ...
                      'RP1_Tank_Mass_kg', 'Combined_Tanks_Mass_kg', 'Raw_Cost_USD_per_kg', ...
                      'Relative_Cost_Index_1to5', 'RP1_Compatibility', 'LOX_Compatibility', 'Verdict'});

csvFile = fullfile(outDir, 'material_comparison_data.csv');
writetable(T_mat, csvFile);
fprintf('\nExported CSV: %s\n', csvFile);

%% 5. Generate Two-Panel Comparison Figure (Mass, Yield Strength & Cost)
fig = figure('Color', 'w', 'Position', [70, 70, 1450, 680]);

% --- Panel (a): Grouped Bar Chart of RP-1 & Combined Tank Shell Mass ---
subplot(1, 2, 1); hold on; grid on; box on;
massData = [[mats.m_rp1_kg]', [mats.m_comb_kg]'];
b = bar(1:nM, massData, 'grouped');
b(1).FaceColor = [40, 120, 195] / 255;
b(2).FaceColor = [225, 130, 45] / 255;

yline(25.0, '--', 'Color', [185, 45, 45]/255, 'LineWidth', 1.6, 'HandleVisibility', 'off');
text(0.55, 26.6, 'Total Vehicle Dry Mass Budget (25.0 kg)', 'FontWeight', 'bold', ...
    'Color', [170, 35, 35]/255, 'FontSize', 9);

off2 = [-0.145, 0.145];
for j = 1:2
    if isprop(b(j), 'XEndPoints'), xPos = b(j).XEndPoints; else, xPos = (1:nM) + off2(j); end
    for i = 1:nM
        text(xPos(i), massData(i, j) + 1.1, sprintf('%.1f', massData(i, j)), ...
            'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 9);
    end
end

xLblA = cell(1, nM);
for i = 1:nM
    if isempty(mats(i).short_name{2})
        xLblA{i} = sprintf('%s\nSy=%.0f MPa', mats(i).short_name{1}, mats(i).Sy);
    else
        xLblA{i} = sprintf('%s\n%s\nSy=%.0f MPa', mats(i).short_name{1}, mats(i).short_name{2}, mats(i).Sy);
    end
end
set(gca, 'XTick', 1:nM, 'XTickLabel', xLblA, 'FontSize', 9);
ylim([0, 55]);
ylabel('Tank Shell Mass (kg)', 'FontWeight', 'bold');
title('(a) Tank Shell Mass by Candidate Material (kg)', 'FontWeight', 'bold');
legend({'RP-1 Tank Only (26.1 L)', 'Combined LOX + RP-1 Tanks (68.8 L)'}, 'Location', 'northwest');

% --- Panel (b): Mass vs. Cost vs. Yield Strength Bubble Trade Space ---
subplot(1, 2, 2); hold on; grid on; box on;

% University Target Zone (Cost <= 2.2, Mass <= 6.5 kg)
rectangle('Position', [0, 0, 2.2, 6.5], 'FaceColor', [232, 247, 238]/255, ...
    'EdgeColor', [95, 175, 130]/255, 'LineStyle', '--', 'LineWidth', 1.2);
text(0.12, 5.6, sprintf('University Target Zone\n(Low Mass & Low Cost)'), ...
    'FontAngle', 'italic', 'Color', [25, 115, 65]/255, 'FontSize', 8.5);

% Staggered label coordinates to prevent overlap
lxData     = [1.30, 3.35, 2.50, 2.65, 4.95];
lyData     = [9.80, 10.6, 1.35, 19.3, 13.6];
hAligns    = {'center', 'center', 'center', 'left', 'right'};
useLeader  = [true, true, false, false, true];

for i = 1:nM
    px = mats(i).cost_idx;
    py = mats(i).m_rp1_kg;
    sz = 380 + mats(i).Sy * 2.1; % Bubble area proportional to Yield Strength

    if useLeader(i)
        plot([px, lxData(i)], [py + 1.1, lyData(i) - 0.9], '-', 'Color', [0.45, 0.48, 0.53], 'LineWidth', 1.1);
    end

    scatter(px, py, sz, mats(i).color, 'filled', ...
        'MarkerEdgeColor', [0.15, 0.18, 0.22], 'LineWidth', 1.5 + (i == 1));
    text(px, py, sprintf('%.0f\nMPa', mats(i).Sy), 'HorizontalAlignment', 'center', ...
        'Color', 'w', 'FontWeight', 'bold', 'FontSize', 8);

    lblCol = [0, 0, 0];
    if i == 1, lblCol = [15, 110, 65] / 255; end
    text(lxData(i), lyData(i), sprintf('%s\n%.1f kg | %s', mats(i).name, py, mats(i).compat_tag), ...
        'HorizontalAlignment', hAligns{i}, 'FontWeight', 'bold', 'Color', lblCol, 'FontSize', 8.5);
end

xlim([0, 5.5]); ylim([0, 22]);
xlabel('Relative Material & Fabrication Cost Index (1 = Lowest, 5 = Highest)', 'FontWeight', 'bold');
ylabel('RP-1 Tank Mass (kg)', 'FontWeight', 'bold');
title('(b) Mass vs. Cost vs. Yield Strength Trade Space (RP-1 Tank)', 'FontWeight', 'bold');

if exist('sgtitle', 'file')
    sgtitle('RP-1 Compatible Material Trade Study: Tank Mass, Yield Strength, and Cost (MEOP = 3.30 MPa, SF_y >= 2.20)', ...
        'FontWeight', 'bold', 'FontSize', 12);
end

pngFile = fullfile(outDir, 'material_selection_mass_strength_cost.png');
if exist('exportgraphics', 'file')
    exportgraphics(fig, pngFile, 'Resolution', 200);
else
    print(fig, pngFile, '-dpng', '-r200');
end
fprintf('Saved figure: %s\n', pngFile);
