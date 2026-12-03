%% Phase 1: Mission and Performance Budget (MATLAB Driver)
% Liquid Rocket Engine Design Project
% Theory & Equations: Sutton, Biblarz, & Morehart,
%   Rocket Propulsion Elements, 10th Edition, Chapter 4 (ISBN 978-1-394-18721-8)
%
% Requires helper functions in the same folder:
%   - atmosphere_ussa1976.m
%   - integrate_vertical_rk4.m
%   - run_phase1_case.m
%
% Outputs:
%   - Command Window verification residuals & performance/sensitivity tables
%   - phase1_baseline_trajectory.csv
%   - velocity_altitude_vs_time.png
%   - sensitivity_study.png

clear; close all;

%% 1. Baseline Requirements & Phase 1 Assumptions
% Update Isp0, ms0, d_body, and F in Phase 3 to close the design loop.
F      = 5000.0;                 % Constant sea-level thrust [N]
Isp0   = 250.0;                  % Assumed average delivered specific impulse [s]
tp0    = 30.0;                   % Propellant burn duration [s]
ms0    = 25.0;                   % Vehicle structural/inert mass [kg]
mpay   = 10.0;                   % Instrument payload mass [kg]
d_body = 0.20;                   % Airframe outer diameter [m]
Aref   = pi * d_body^2 / 4.0;    % Aerodynamic reference area [m^2]
Cd     = 0.40;                   % Effective mission-averaged drag coefficient [-]

%% 2. Run Baseline & Sensitivity Study Cases
cBase = run_phase1_case( ...
    'Baseline Reference (Isp=250s, ms=25kg)', ...
    {'Baseline Reference', 'Isp=250 s, ms=25.0 kg, tp=30 s'}, ...
    F, Isp0, tp0, ms0, mpay, Cd, Aref);

% Case A1: -5% Isp, fixed F and fixed mp (tank-limited -> shorter burn time tp = 28.5 s)
cIspFixedMp = run_phase1_case( ...
    '-5% Isp: Tank-Limited (Fixed mp, tp=28.5s)', ...
    {'-5% Isp: Tank-Limited', 'Fixed mp=61.2 kg -> Early Burnout (28.5 s)'}, ...
    F, Isp0 * 0.95, tp0 * 0.95, ms0, mpay, Cd, Aref);

% Case A2: -5% Isp, fixed F and fixed tp = 30 s (impulse-limited -> higher mp = 64.4 kg)
cIspFixedTp = run_phase1_case( ...
    '-5% Isp: Fixed 30 s Burn (+3.2 kg prop)', ...
    {'-5% Isp: Fixed 30 s Burn', 'Loads +3.2 kg Propellant (mp=64.4 kg)'}, ...
    F, Isp0 * 0.95, tp0, ms0, mpay, Cd, Aref);

% Case B: +10% structural mass (ms = 27.5 kg)
cMsHigh = run_phase1_case( ...
    '+10% Structural Mass (ms=27.5kg)', ...
    {'+10% Structural Mass', 'Heavier Dry Hardware (ms=27.5 kg)'}, ...
    F, Isp0, tp0, ms0 * 1.10, mpay, Cd, Aref);

cases = [cBase, cIspFixedMp, cIspFixedTp, cMsHigh];

%% 3. Verify Analytical vs. RK4 Numerical Solution (Constant g0, Zero Drag)
bo = cBase.traj_nodrag_cg.bo_idx;
fprintf('=== VERIFICATION: Analytical vs. RK4 Numerical (const g0, zero drag) ===\n');
fprintf('  Burnout velocity err : %.4e m/s\n', abs(cBase.traj_nodrag_cg.v(bo)  - cBase.vp_analyt_nodrag));
fprintf('  Burnout altitude err : %.4e m\n',   abs(cBase.traj_nodrag_cg.h(bo)  - cBase.hp_analyt_nodrag));
fprintf('  Apogee altitude err  : %.4e m\n',   abs(cBase.traj_nodrag_cg.h(end) - cBase.hapogee_analyt_nodrag));
fprintf('  Apogee time err      : %.4e s\n\n', abs(cBase.traj_nodrag_cg.t(end) - cBase.tapogee_analyt_nodrag));

fprintf('Aerodynamic reference: d = %.2f m, Aref = %.6f m^2, Cd = %.2f\n\n', d_body, Aref, Cd);

%% 4. Print Performance & Sensitivity Results
for i = 1:numel(cases)
    r = cases(i);
    fprintf('======================================================================\n');
    fprintf('CASE: %s\n', r.name);
    fprintf('  Isp = %.2f s | c = %.2f m/s | mdot = %.4f kg/s | tp = %.2f s\n', ...
        r.Isp, r.c, r.mdot, r.tp);
    fprintf('  mp = %.3f kg | ms = %.2f kg | mpay = %.2f kg | mf = %.2f kg | m0 = %.3f kg\n', ...
        r.mp, r.ms, r.mpay, r.mf, r.m0);
    fprintf('  MR (mf/m0) = %.4f | m0/mf = %.4f | zeta = %.4f | T/W0 = %.3f\n', ...
        r.MR, 1.0/r.MR, r.zeta, r.TW0);
    fprintf('  Ideal dV = %.2f m/s | Gravity loss (const g0) = %.2f m/s\n', ...
        r.dv_ideal, r.dv_g_analyt);
    fprintf('  [No Drag, Const g0] vp = %.2f m/s | hp = %.2f km | h_coast = %.2f km | h_ap = %.2f km | t_ap = %.2f s\n', ...
        r.vp_analyt_nodrag, r.hp_analyt_nodrag/1e3, r.hcoast_analyt_nodrag/1e3, ...
        r.hapogee_analyt_nodrag/1e3, r.tapogee_analyt_nodrag);
    fprintf('  [No Drag, Var g(h)] vp = %.2f m/s | hp = %.2f km | dv_g = %.2f m/s | h_ap = %.2f km | t_ap = %.2f s\n', ...
        r.vp_num_nodrag, r.hp_num_nodrag/1e3, r.dv_g_num_nodrag, ...
        r.hapogee_num_nodrag/1e3, r.tapogee_num_nodrag);
    fprintf('  [Drag, Const g0]    vp = %.2f m/s | hp = %.2f km | dv_d(burn) = %.2f | dv_d(coast) = %.2f | h_ap = %.2f km | t_ap = %.2f s | MaxQ = %.2f kPa\n', ...
        r.vp_num_drag_cg, r.hp_num_drag_cg/1e3, r.dv_d_burn_cg, r.dv_d_coast_cg, ...
        r.hapogee_num_drag_cg/1e3, r.tapogee_num_drag_cg, r.maxQ_cg/1e3);
    fprintf('  [Drag, Var g(h)]    vp = %.2f m/s | hp = %.2f km | dv_g = %.2f | dv_d(burn) = %.2f | dv_d(coast) = %.2f | h_ap = %.2f km | t_ap = %.2f s | MaxQ = %.2f kPa @ t=%.2fs, h=%.2fkm\n', ...
        r.vp_num_drag_vg, r.hp_num_drag_vg/1e3, r.dv_g_vg, r.dv_d_burn_vg, r.dv_d_coast_vg, ...
        r.hapogee_num_drag_vg/1e3, r.tapogee_num_drag_vg, r.maxQ_vg/1e3, r.t_maxQ_vg, r.h_maxQ_vg/1e3);
end

%% 5. Export Baseline Trajectory CSV (0.5 s cadence + exact apogee point)
tr = cBase.traj_drag_vg;
sampleIdx = unique([1:25:numel(tr.t), numel(tr.t)]);
T_out = table( ...
    tr.t(sampleIdx), ...
    tr.h(sampleIdx) / 1e3, ...
    tr.v(sampleIdx), ...
    tr.m(sampleIdx), ...
    tr.a(sampleIdx), ...
    tr.q(sampleIdx) / 1e3, ...
    tr.D(sampleIdx), ...
    'VariableNames', {'time_s', 'altitude_km_drag_varg', 'velocity_ms_drag_varg', ...
                      'mass_kg', 'accel_ms2', 'q_kPa', 'drag_N'});
writetable(T_out, 'phase1_baseline_trajectory.csv');
fprintf('\nExported CSV: phase1_baseline_trajectory.csv\n');

%% 6. Figure 1: Velocity and Altitude vs. Time
fig1 = figure('Color', 'w', 'Position', [80, 80, 1400, 620]);

colNoDragCG = [30, 110, 190] / 255;
colNoDragVG = [120, 175, 225] / 255;
colDragCG   = [215, 70, 40] / 255;
colDragVG   = [20, 145, 95] / 255;

tMax = ceil(max(cBase.tapogee_num_nodrag, cBase.tapogee_analyt_nodrag) / 25) * 25;

% Panel (a): Velocity vs. Time
subplot(1, 2, 1); hold on; grid on; box on;
p1 = plot(cBase.traj_nodrag_cg.t, cBase.traj_nodrag_cg.v, '--', 'Color', colNoDragCG, 'LineWidth', 2.0);
p2 = plot(cBase.traj_nodrag_vg.t, cBase.traj_nodrag_vg.v, ':',  'Color', colNoDragVG, 'LineWidth', 1.8);
p3 = plot(cBase.traj_drag_cg.t,   cBase.traj_drag_cg.v,   '-',  'Color', colDragCG,   'LineWidth', 2.4);
p4 = plot(cBase.traj_drag_vg.t,   cBase.traj_drag_vg.v,   '-',  'Color', colDragVG,   'LineWidth', 2.0);

xline(tp0, '--', 'Color', [0.55, 0.55, 0.55], 'LineWidth', 1.2, 'HandleVisibility', 'off');
text(tp0 + 4, 80, 'Burnout (30 s)', 'FontAngle', 'italic', 'Color', [0.4, 0.4, 0.4], 'FontSize', 9);

plot(tp0, cBase.vp_analyt_nodrag, 'o', 'MarkerFaceColor', colNoDragCG, 'MarkerEdgeColor', colNoDragCG, 'MarkerSize', 6, 'HandleVisibility', 'off');
text(tp0 + 6, cBase.vp_analyt_nodrag + 45, sprintf('No drag: %.0f m/s', cBase.vp_analyt_nodrag), ...
    'Color', colNoDragCG, 'FontWeight', 'bold', 'FontSize', 9.5);

plot(tp0, cBase.vp_num_drag_cg, 'o', 'MarkerFaceColor', colDragCG, 'MarkerEdgeColor', colDragCG, 'MarkerSize', 6, 'HandleVisibility', 'off');
text(tp0 + 6, cBase.vp_num_drag_cg - 70, sprintf('With drag: %.0f m/s', cBase.vp_num_drag_cg), ...
    'Color', colDragCG, 'FontWeight', 'bold', 'FontSize', 9.5);

xlim([0, tMax]); ylim([0, 2500]);
xlabel('Time, t (s)', 'FontWeight', 'bold');
ylabel('Velocity, u (m/s)', 'FontWeight', 'bold');
title('(a) Vertical Velocity vs. Time', 'FontWeight', 'bold');

% Panel (b): Altitude vs. Time
subplot(1, 2, 2); hold on; grid on; box on;
plot(cBase.traj_nodrag_cg.t, cBase.traj_nodrag_cg.h / 1e3, '--', 'Color', colNoDragCG, 'LineWidth', 2.0);
plot(cBase.traj_nodrag_vg.t, cBase.traj_nodrag_vg.h / 1e3, ':',  'Color', colNoDragVG, 'LineWidth', 1.8);
plot(cBase.traj_drag_cg.t,   cBase.traj_drag_cg.h / 1e3,   '-',  'Color', colDragCG,   'LineWidth', 2.4);
plot(cBase.traj_drag_vg.t,   cBase.traj_drag_vg.h / 1e3,   '-',  'Color', colDragVG,   'LineWidth', 2.0);

xline(tp0, '--', 'Color', [0.55, 0.55, 0.55], 'LineWidth', 1.2, 'HandleVisibility', 'off');
text(tp0 + 4, 288, 'Burnout (30 s)', 'FontAngle', 'italic', 'Color', [0.4, 0.4, 0.4], 'FontSize', 9);

plot(cBase.tapogee_analyt_nodrag, cBase.hapogee_analyt_nodrag/1e3, 'o', 'MarkerFaceColor', colNoDragCG, 'MarkerEdgeColor', colNoDragCG, 'MarkerSize', 6, 'HandleVisibility', 'off');
text(cBase.tapogee_analyt_nodrag - 68, cBase.hapogee_analyt_nodrag/1e3 - 16, ...
    sprintf('No drag (const g): %.1f km', cBase.hapogee_analyt_nodrag/1e3), ...
    'Color', colNoDragCG, 'FontWeight', 'bold', 'FontSize', 9.5);

plot(cBase.tapogee_num_drag_cg, cBase.hapogee_num_drag_cg/1e3, 'o', 'MarkerFaceColor', colDragCG, 'MarkerEdgeColor', colDragCG, 'MarkerSize', 6, 'HandleVisibility', 'off');
text(cBase.tapogee_num_drag_cg - 10, cBase.hapogee_num_drag_cg/1e3 - 14, ...
    sprintf('With drag (const g): %.1f km', cBase.hapogee_num_drag_cg/1e3), ...
    'Color', colDragCG, 'FontWeight', 'bold', 'FontSize', 9.5);

plot(cBase.tapogee_num_drag_vg, cBase.hapogee_num_drag_vg/1e3, 'o', 'MarkerFaceColor', colDragVG, 'MarkerEdgeColor', colDragVG, 'MarkerSize', 6, 'HandleVisibility', 'off');
text(cBase.tapogee_num_drag_vg - 10, cBase.hapogee_num_drag_vg/1e3 + 10, ...
    sprintf('With drag (var g): %.1f km', cBase.hapogee_num_drag_vg/1e3), ...
    'Color', colDragVG, 'FontWeight', 'bold', 'FontSize', 9.5);

xlim([0, tMax]); ylim([0, 300]);
xlabel('Time, t (s)', 'FontWeight', 'bold');
ylabel('Altitude, h (km)', 'FontWeight', 'bold');
title('(b) Altitude vs. Time', 'FontWeight', 'bold');

lgd1 = legend([p1, p2, p3, p4], ...
    {'No Drag, Const g_0 (Ch. 4 Analytical)', ...
     'No Drag, Variable g(h)', ...
     'With Drag, Const g_0', ...
     'With Drag, Variable g(h) (High-Fidelity)'}, ...
    'Orientation', 'horizontal', 'Box', 'off');
lgd1.Position = [0.15, 0.01, 0.70, 0.05];

if exist('sgtitle', 'file')
    sgtitle(sprintf('Phase 1 Sounding Rocket Trajectory (F = 5.0 kN, I_s = %.0f s, t_p = %.0f s, m_0 = %.2f kg, C_D = %.2f, A = %.4f m^2)', ...
        Isp0, tp0, cBase.m0, Cd, Aref), 'FontWeight', 'bold', 'FontSize', 12);
end

save_figure(fig1, 'velocity_altitude_vs_time.png');

%% 7. Figure 2: Sensitivity Study Grouped Bar Chart
fig2 = figure('Color', 'w', 'Position', [100, 100, 1200, 580]);
hold on; grid on; box on;

nCases = numel(cases);
barData = zeros(nCases, 3);
for i = 1:nCases
    barData(i, 1) = cases(i).hapogee_analyt_nodrag / 1e3;
    barData(i, 2) = cases(i).hapogee_num_drag_cg / 1e3;
    barData(i, 3) = cases(i).hapogee_num_drag_vg / 1e3;
end

b = bar(1:nCases, barData, 'grouped');
b(1).FaceColor = [65, 130, 200] / 255;
b(2).FaceColor = [215, 75, 45] / 255;
b(3).FaceColor = [30, 150, 100] / 255;

% Karman line reference at 100 km
yline(100, '--', 'Color', [0.43, 0.43, 0.57], 'LineWidth', 1.4, 'HandleVisibility', 'off');
text(2.12, 136, 'Karman Line (100 km)', 'HorizontalAlignment', 'center', ...
    'FontAngle', 'italic', 'FontSize', 9, 'BackgroundColor', [0.96, 0.96, 0.98], ...
    'EdgeColor', [0.55, 0.55, 0.70], 'Color', [0.27, 0.27, 0.43]);
plot([2.12, 2.12], [100, 127], '-', 'Color', [0.47, 0.47, 0.61], 'LineWidth', 1.0, 'HandleVisibility', 'off');

% Value labels on top of each bar
offsets = [-0.222, 0.0, 0.222];
for j = 1:3
    if isprop(b(j), 'XEndPoints')
        xPos = b(j).XEndPoints;
    else
        xPos = (1:nCases) + offsets(j);
    end
    for i = 1:nCases
        val = barData(i, j);
        text(xPos(i), val + 5, sprintf('%.1f', val), ...
            'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 9);
    end
end

% Multi-line X-axis labels with percentage delta
baseDrag = barData(1, 2);
xLabels = cell(1, nCases);
for i = 1:nCases
    if i == 1
        deltaTxt = '(Baseline Reference)';
    else
        pct = (barData(i, 2) - baseDrag) / baseDrag * 100.0;
        deltaTxt = sprintf('(%+.1f%% vs. baseline w/ drag)', pct);
    end
    xLabels{i} = sprintf('%s\n%s\n%s', cases(i).label_lines{1}, cases(i).label_lines{2}, deltaTxt);
end

set(gca, 'XTick', 1:nCases, 'XTickLabel', xLabels, 'FontSize', 9.5);
ylim([0, 300]);
ylabel('Apogee Altitude (km)', 'FontWeight', 'bold');
title('Phase 1 Sensitivity Study: Apogee Altitude Impact (-5% I_s and +10% Structural Mass)', ...
    'FontWeight', 'bold', 'FontSize', 12);
legend({'No Drag, Const g_0 (Ch. 4 Analytical)', 'With Drag, Const g_0', 'With Drag, Variable g(h)'}, ...
    'Location', 'northeast');

save_figure(fig2, 'sensitivity_study.png');
fprintf('Saved Phase 1 figures: velocity_altitude_vs_time.png, sensitivity_study.png\n');

%% Helper: Save Figure Across MATLAB Versions
function save_figure(figHandle, filename)
    if exist('exportgraphics', 'file')
        exportgraphics(figHandle, filename, 'Resolution', 200);
    else
        print(figHandle, filename, '-dpng', '-r200');
    end
end
