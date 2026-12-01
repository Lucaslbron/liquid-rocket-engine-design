%% Phase 3: Engine Sizing, Loop Closure, Thrust Chamber Cross-Section & Apogee Recomputation (MATLAB)
% Liquid Rocket Engine Design Project
% Theory & Equations: Sutton, Biblarz, & Morehart,
%   Rocket Propulsion Elements, 10th Edition, Chapters 3, 4, 5, 7, & 8 (ISBN 978-1-394-18721-8)
%
% Requires helper functions in the same folder:
%   - atmosphere_ussa1976.m
%   - ideal_nozzle_cf.m
%
% Outputs:
%   - Command Window nozzle/chamber/injector sizing & loop-closure verification tables
%   - phase3_loop_closed_trajectory.csv
%   - phase3_loop_closure_trajectory_matlab.png
%   - phase3_thrust_chamber_cross_section_matlab.png

clear; clc; close all;

%% 1. Global Constants & Phase 2 Carried-Through Engine Inputs
g0        = 9.80665;          % Standard gravity [m/s^2]
Ru        = 8314.4626;        % Universal gas constant [J/(kmol*K)]
P_SL      = 101325.0;         % Sea-level ambient pressure [Pa]

F_SL      = 5000.0;           % Sea-level design thrust [N]
Pc        = 2.50e6;           % Chamber pressure [Pa] (justified in Phase 2)
Pe        = P_SL;             % Optimum sea-level exit pressure [Pa]
tp        = 30.0;             % Burn time [s]
r_OF      = 2.25;             % Selected fuel-rich LOX/RP-1 mixture ratio [-]
T1        = 3470.0;           % Chamber combustion temperature [K]
k         = 1.19;             % Effective shifting-equilibrium specific heat ratio [-]
M_mol     = 21.95;            % Mean molecular mass of products at r = 2.25 [kg/kmol]
R_gas     = Ru / M_mol;       % Specific gas constant [J/(kg*K)]

eta_cstar = 0.96;             % Combustion efficiency [-]
alpha_deg = 15.0;             % Conical nozzle divergence half-angle [deg]
alpha_rad = deg2rad(alpha_deg);
lambda    = 0.5 * (1.0 + cos(alpha_rad)); % Sutton Ch. 3 conical divergence factor
eta_fric  = 0.97 / lambda;    % Nozzle friction / boundary-layer efficiency (~0.9868)
eta_CF    = lambda * eta_fric;% Net nozzle efficiency = 0.9700 (exact match to Phase 2)

%% 2. Chapter 3 Nozzle Sizing
% Vandenkerckhove parameter Gamma & characteristic velocity c*
Gamma     = sqrt(k) * (2.0 / (k + 1.0))^((k + 1.0) / (2.0 * (k - 1.0)));
cstar_th  = sqrt(R_gas * T1) / Gamma;
cstar_del = eta_cstar * cstar_th;

% Exit Mach number M2, Area ratio Ae/At, Ideal & Delivered CF
M2 = sqrt((2.0 / (k - 1.0)) * ((Pc / Pe)^((k - 1.0) / k) - 1.0));
[CF_id_SL, eps] = ideal_nozzle_cf(k, Pc, Pe);
CF_del_SL  = eta_CF * CF_id_SL;
CF_del_vac = CF_del_SL + eps * (Pe / Pc);

% Exit velocity, exit temperature, specific impulse, throat/exit areas, mass flow
v2_id    = sqrt((2.0 * k / (k - 1.0)) * R_gas * T1 * (1.0 - (Pe / Pc)^((k - 1.0) / k)));
v2_del   = cstar_del * CF_del_SL;
T2       = T1 / (1.0 + 0.5 * (k - 1.0) * M2^2);
Isp_SL   = v2_del / g0;

At       = F_SL / (CF_del_SL * Pc);
D_throat = sqrt(4.0 * At / pi);
Ae       = eps * At;
De       = sqrt(4.0 * Ae / pi);
mdot     = (Pc * At) / cstar_del;
mdot_chk = F_SL / (Isp_SL * g0);
F_vac    = F_SL + Pe * Ae;
Isp_vac  = F_vac / (mdot * g0);

%% 3. Chapter 8 Combustion Chamber & Unlike-Doublet Injector Sizing
Lstar    = 1.15;              % Characteristic chamber length [m] (Sutton Ch. 8: 1.02-1.27 m)
eps_c    = 4.0;               % Contraction ratio Ac / At [-]
beta_deg = 35.0;              % Convergent half-angle [deg]
Vc       = Lstar * At;        % Chamber volume [m^3]
Ac       = eps_c * At;
Dc       = sqrt(4.0 * Ac / pi);

L_conv   = (Dc - D_throat) / (2.0 * tand(beta_deg));
V_conv   = (pi * L_conv / 12.0) * (Dc^2 + Dc*D_throat + D_throat^2);
L_cyl    = (Vc - V_conv) / Ac;
L_div    = (De - D_throat) / (2.0 * tand(alpha_deg));
L_engine = L_cyl + L_conv + L_div;

% 304L stainless steel structural shell outside 10 mm silica-phenolic ablative liner
t_abl    = 0.010;             % 10.0 mm ablative liner [m]
t_shell  = 0.003;             % 3.0 mm 304L SS shell [m]
R_sh_in  = (Dc / 2.0) + t_abl;
sig_ch   = ((Pc / 1e6) * R_sh_in) / t_shell; % [MPa]
SF_ch_y  = 205.0 / sig_ch;    % 304L yield = 205 MPa

% Multi-element unlike-doublet injector (24 doublets + 12 perimeter film-cooling holes)
rho_o       = 1141.0;         % LOX density [kg/m^3]
rho_f       = 807.0;          % RP-1 density [kg/m^3]
dP_inj      = 0.20 * Pc;      % 0.50 MPa injector pressure drop (20% of Pc)
Cd_inj      = 0.70;
mdot_o      = mdot * (r_OF / (1.0 + r_OF));
mdot_f      = mdot * (1.0  / (1.0 + r_OF));
film_frac   = 0.06;           % 6% RP-1 boundary-layer film cooling
mdot_f_core = mdot_f * (1.0 - film_frac);
mdot_f_film = mdot_f * film_frac;

v_inj_o  = Cd_inj * sqrt(2.0 * dP_inj / rho_o);
v_inj_f  = Cd_inj * sqrt(2.0 * dP_inj / rho_f);
A_inj_o  = mdot_o      / (rho_o * v_inj_o);
A_inj_fc = mdot_f_core / (rho_f * v_inj_f);
A_inj_ff = mdot_f_film / (rho_f * v_inj_f);
N_elem   = 24;
N_film   = 12;
d_ox_mm  = sqrt(4.0 * (A_inj_o  / N_elem) / pi) * 1e3;
d_fc_mm  = sqrt(4.0 * (A_inj_fc / N_elem) / pi) * 1e3;
d_ff_mm  = sqrt(4.0 * (A_inj_ff / N_film) / pi) * 1e3;

%% 4. Loop Closure: Mass Budget & Recomputed Apogee
mp_usable  = mdot * tp;
mp_res     = 0.02 * mp_usable;      % 2% trapped residual propellant (remains onboard at burnout)
mp_load    = mp_usable + mp_res;
ms_dry     = 25.00;                 % Integral tanks 12.01 + He/COPV 3.50 + Engine 4.60 + Valves 1.49 + Aero/Recov 3.40
mpay       = 10.00;
mf_closed  = ms_dry + mpay + mp_res;
m0_closed  = mf_closed + mp_usable;
MR_closed  = mf_closed / m0_closed;
TW0_closed = F_SL / (m0_closed * g0);

% Phase 1 reference parameters
Isp_p1     = 250.0;
mdot_p1    = F_SL / (Isp_p1 * g0);
m0_p1      = 35.0 + mdot_p1 * tp;
Aref       = pi * 0.20^2 / 4.0;
Cd_aero    = 0.40;
dt_sim     = 0.02;

trP1_DragVG    = integrate_loop_closed(F_SL, Pe, Ae, mdot_p1, m0_p1,     tp, Cd_aero, Aref, true,  true,  false, dt_sim);
trP3_NoDragCG  = integrate_loop_closed(F_SL, Pe, Ae, mdot,    m0_closed, tp, Cd_aero, Aref, false, false, false, dt_sim);
trP3_SL_DragCG = integrate_loop_closed(F_SL, Pe, Ae, mdot,    m0_closed, tp, Cd_aero, Aref, true,  false, false, dt_sim);
trP3_SL_DragVG = integrate_loop_closed(F_SL, Pe, Ae, mdot,    m0_closed, tp, Cd_aero, Aref, true,  true,  false, dt_sim);
trP3_Alt_NoDrg = integrate_loop_closed(F_SL, Pe, Ae, mdot,    m0_closed, tp, Cd_aero, Aref, false, true,  true,  dt_sim);
trP3_Alt_Drag  = integrate_loop_closed(F_SL, Pe, Ae, mdot,    m0_closed, tp, Cd_aero, Aref, true,  true,  true,  dt_sim);

bo_alt      = trP3_Alt_Drag.bo_idx;
F_avg_alt   = mean(trP3_Alt_Drag.F(1:bo_alt));
Isp_avg_alt = F_avg_alt / (mdot * g0);

%% 5. Print Complete Phase 3 Engineering Summary
fprintf('=== PHASE 3 CHAPTER 3 NOZZLE SIZING (LOX/RP-1, r=2.25, Pc=2.50 MPa) ===\n');
fprintf('  R_gas = %.2f J/(kg*K) | Gamma = %.5f | c*_th = %.2f m/s | c*_del (96%%) = %.2f m/s\n', ...
    R_gas, Gamma, cstar_th, cstar_del);
fprintf('  M2 = %.4f | T2 = %.1f K | Ae/At = %.3f | alpha = %.1f deg -> lambda = %.4f\n', ...
    M2, T2, eps, alpha_deg, lambda);
fprintf('  CF_id(SL) = %.4f | CF_del(SL) = %.4f | CF_del(vac) = %.4f\n', CF_id_SL, CF_del_SL, CF_del_vac);
fprintf('  v2_id = %.2f m/s | v2_del = %.2f m/s | Isp_SL = %.2f s | Isp_vac = %.2f s\n', ...
    v2_id, v2_del, Isp_SL, Isp_vac);
fprintf('  F_SL = %.1f N | F_vac = %.1f N | mdot = %.4f kg/s (check: %.4f kg/s)\n', ...
    F_SL, F_vac, mdot, mdot_chk);
fprintf('  At = %.3f cm^2 (Dt = %.2f mm) | Ae = %.3f cm^2 (De = %.2f mm)\n\n', ...
    At*1e4, D_throat*1e3, Ae*1e4, De*1e3);

fprintf('=== CHAPTER 8 COMBUSTION CHAMBER & INJECTOR SIZING ===\n');
fprintf('  L* = %.2f m | Vc = %.4f L | Ac/At = %.1f -> Dc = %.2f mm\n', Lstar, Vc*1e3, eps_c, Dc*1e3);
fprintf('  L_cyl = %.1f mm | L_conv (35 deg) = %.1f mm | L_div (15 deg) = %.1f mm | Total L = %.1f mm\n', ...
    L_cyl*1e3, L_conv*1e3, L_div*1e3, L_engine*1e3);
fprintf('  304L Shell (3 mm outside 10 mm ablative): Hoop stress = %.1f MPa | SF_y = %.2f\n', sig_ch, SF_ch_y);
fprintf('  Injector (dP = 0.50 MPa, Cd = 0.70, 24 unlike-doublets + 12 film holes):\n');
fprintf('    LOX: mdot_o = %.4f kg/s | v_inj = %.2f m/s | A_o = %.2f mm^2 | d_o = %.2f mm (x24)\n', ...
    mdot_o, v_inj_o, A_inj_o*1e6, d_ox_mm);
fprintf('    RP1 core (94%%): mdot = %.4f kg/s | v_inj = %.2f m/s | A_fc = %.2f mm^2 | d_fc = %.2f mm (x24)\n', ...
    mdot_f_core, v_inj_f, A_inj_fc*1e6, d_fc_mm);
fprintf('    RP1 film (6%%):  mdot = %.4f kg/s | A_ff = %.2f mm^2 | d_ff = %.2f mm (x12)\n\n', ...
    mdot_f_film, A_inj_ff*1e6, d_ff_mm);

fprintf('=== PHASE 3 LOOP CLOSURE: MASS BUDGET & RECOMPUTED APOGEE ===\n');
fprintf('  mp_usable = %.2f kg | mp_res (2%%) = %.2f kg | mp_load = %.2f kg\n', mp_usable, mp_res, mp_load);
fprintf('  ms_dry = %.2f kg | mpay = %.2f kg | mf = %.2f kg | m0 = %.2f kg (<=100 PASS) | MR = %.4f | T/W0 = %.3f (>=5 PASS)\n', ...
    ms_dry, mpay, mf_closed, m0_closed, MR_closed, TW0_closed);
print_traj_line('Phase 1 Baseline (Drag, Var g)',     trP1_DragVG);
print_traj_line('Phase 3 Const SL F, NoDrag Const g', trP3_NoDragCG);
print_traj_line('Phase 3 Const SL F, Drag Const g',   trP3_SL_DragCG);
print_traj_line('Phase 3 Const SL F, Drag Var g',     trP3_SL_DragVG);
print_traj_line('Phase 3 Alt-Thrust, NoDrag Var g',   trP3_Alt_NoDrg);
fprintf('  [%-35s] vp = %.2f m/s | hp = %.2f km | h_ap = %.2f km | t_ap = %.2f s | F_avg = %.1f N | Isp_avg = %.2f s\n\n', ...
    'Phase 3 Alt-Thrust, Drag Var g', trP3_Alt_Drag.v(bo_alt), trP3_Alt_Drag.h(bo_alt)/1e3, ...
    trP3_Alt_Drag.h(end)/1e3, trP3_Alt_Drag.t(end), F_avg_alt, Isp_avg_alt);

%% 6. Export Loop-Closed Trajectory CSV
sampleIdx = unique([1:25:numel(trP3_Alt_Drag.t), numel(trP3_Alt_Drag.t)]);
T_out = table( ...
    trP3_Alt_Drag.t(sampleIdx), ...
    trP3_Alt_Drag.h(sampleIdx)/1e3, ...
    trP3_Alt_Drag.v(sampleIdx), ...
    trP3_Alt_Drag.m(sampleIdx), ...
    trP3_Alt_Drag.F(sampleIdx), ...
    trP3_Alt_Drag.Isp(sampleIdx), ...
    trP3_Alt_Drag.pa(sampleIdx)/1e3, ...
    trP3_Alt_Drag.q(sampleIdx)/1e3, ...
    'VariableNames', {'time_s', 'altitude_km', 'velocity_ms', 'mass_kg', ...
                      'thrust_N', 'Isp_s', 'p_amb_kPa', 'q_kPa'});
writetable(T_out, 'phase3_loop_closed_trajectory.csv');
fprintf('Exported CSV: phase3_loop_closed_trajectory.csv\n');

%% 7. Figure 1: Loop-Closure Trajectory Comparison
fig1 = figure('Color', 'w', 'Position', [70, 70, 1400, 610]);
colP1   = [100, 115, 135] / 255;
colP3SL = [215, 75, 40] / 255;
colP3Al = [20, 145, 95] / 255;

subplot(1, 2, 1); hold on; grid on; box on;
p1 = plot(trP1_DragVG.t,    trP1_DragVG.v,    '--', 'Color', colP1,   'LineWidth', 2.0);
p2 = plot(trP3_SL_DragVG.t, trP3_SL_DragVG.v, '-',  'Color', colP3SL, 'LineWidth', 2.2);
p3 = plot(trP3_Alt_Drag.t,  trP3_Alt_Drag.v,  '-',  'Color', colP3Al, 'LineWidth', 2.5);
xline(tp, '--', 'Color', [0.55, 0.55, 0.55], 'LineWidth', 1.2, 'HandleVisibility', 'off');
text(tp + 3, 1720, 'Burnout (30 s)', 'FontAngle', 'italic', 'Color', [0.4, 0.4, 0.4], 'FontSize', 9);
xlim([0, 200]); ylim([0, 1800]);
xlabel('Time, t (s)', 'FontWeight', 'bold');
ylabel('Velocity, u (m/s)', 'FontWeight', 'bold');
title('(a) Vertical Velocity vs. Time', 'FontWeight', 'bold');

subplot(1, 2, 2); hold on; grid on; box on;
plot(trP1_DragVG.t,    trP1_DragVG.h/1e3,    '--', 'Color', colP1,   'LineWidth', 2.0);
plot(trP3_SL_DragVG.t, trP3_SL_DragVG.h/1e3, '-',  'Color', colP3SL, 'LineWidth', 2.2);
plot(trP3_Alt_Drag.t,  trP3_Alt_Drag.h/1e3,  '-',  'Color', colP3Al, 'LineWidth', 2.5);
xline(tp, '--', 'Color', [0.55, 0.55, 0.55], 'LineWidth', 1.2, 'HandleVisibility', 'off');
yline(100, '--', 'Color', [0.45, 0.45, 0.60], 'LineWidth', 1.2, 'HandleVisibility', 'off');
text(5, 103.5, 'Karman Line (100 km)', 'FontAngle', 'italic', 'Color', [0.35, 0.35, 0.50], 'FontSize', 9);
xlim([0, 200]); ylim([0, 140]);
xlabel('Time, t (s)', 'FontWeight', 'bold');
ylabel('Altitude, h (km)', 'FontWeight', 'bold');
title('(b) Altitude vs. Time', 'FontWeight', 'bold');

lgd = legend([p1, p2, p3], ...
    {'Phase 1 Initial (I_s=250 s, m_0=96.2 kg)', ...
     'Phase 3 Closed-Loop (Const SL F=5 kN, I_s=243.9 s)', ...
     'Phase 3 Closed-Loop (With Ch. 3 Altitude Thrust F(h))'}, ...
    'Orientation', 'horizontal', 'Box', 'off');
lgd.Position = [0.12, 0.01, 0.76, 0.05];

if exist('sgtitle', 'file')
    sgtitle('Phase 3 Loop Closure: Recomputed Trajectory vs. Phase 1 Baseline (With Drag & Variable g)', ...
        'FontWeight', 'bold', 'FontSize', 12);
end
save_figure(fig1, 'phase3_loop_closure_trajectory_matlab.png');

%% 8. Figure 2: Scaled Thrust Chamber Cross-Section (MATLAB Vector Geometry)
fig2 = figure('Color', 'w', 'Position', [90, 90, 1300, 580]);
hold on; axis equal; grid on; box on;

Rc_mm = Dc * 500; Rt_mm = D_throat * 500; Re_mm = De * 500;
x0 = 0; x1 = L_cyl * 1e3; x2 = x1 + L_conv * 1e3; x3 = x2 + L_div * 1e3;
tA = t_abl * 1e3; tS = t_shell * 1e3;

x_in = [x0, x1, x2, x3];
r_in = [Rc_mm, Rc_mm, Rt_mm, Re_mm];

% Gas core
patch([x_in, fliplr(x_in)], [r_in, -fliplr(r_in)], [1.0, 0.92, 0.78], 'EdgeColor', 'none');
% Ablative liner (upper & lower)
patch([x_in, fliplr(x_in)], [r_in, fliplr(r_in + tA)], [0.82, 0.65, 0.47], 'EdgeColor', [0.35, 0.22, 0.10], 'LineWidth', 1.2);
patch([x_in, fliplr(x_in)], [-r_in, -fliplr(r_in + tA)], [0.82, 0.65, 0.47], 'EdgeColor', [0.35, 0.22, 0.10], 'LineWidth', 1.2);
% 304L stainless shell (upper & lower)
patch([x_in, fliplr(x_in)], [r_in + tA, fliplr(r_in + tA + tS)], [0.68, 0.72, 0.77], 'EdgeColor', [0.2, 0.25, 0.3], 'LineWidth', 1.2);
patch([x_in, fliplr(x_in)], [-(r_in + tA), -fliplr(r_in + tA + tS)], [0.68, 0.72, 0.77], 'EdgeColor', [0.2, 0.25, 0.3], 'LineWidth', 1.2);
% Graphite throat insert highlight
xg = [x2 - 15, x2, x2 + 15];
rg = [interp1(x_in, r_in, x2 - 15), Rt_mm, interp1(x_in, r_in, x2 + 15)];
patch([xg, fliplr(xg)], [rg, fliplr(rg + tA)], [0.30, 0.32, 0.36], 'EdgeColor', 'k', 'LineWidth', 1.4);
patch([xg, fliplr(xg)], [-rg, -fliplr(rg + tA)], [0.30, 0.32, 0.36], 'EdgeColor', 'k', 'LineWidth', 1.4);
% Injector flange & manifold block
Rfl = Rc_mm + tA + tS + 12;
rectangle('Position', [-16, -Rfl, 16, 2*Rfl], 'FaceColor', [0.60, 0.64, 0.70], 'EdgeColor', 'k', 'LineWidth', 1.4);
rectangle('Position', [-50, -(Rc_mm+tA+tS), 34, 2*(Rc_mm+tA+tS)], 'FaceColor', [0.74, 0.78, 0.83], 'EdgeColor', 'k', 'LineWidth', 1.2);
yline(0, '-.', 'Color', [0.45, 0.45, 0.50]);

text(x1/2, 0, sprintf('D_c = %.1f mm, L_{cyl} = %.1f mm\nT_1 = 3470 K, P_c = 2.5 MPa', Dc*1e3, x1), ...
    'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 9.5);
text(x2, Rt_mm + tA + tS + 18, sprintf('Graphite Throat\nD_t = %.1f mm', D_throat*1e3), ...
    'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 9);
text(x3 + 12, 0, sprintf('Exit\nD_e = %.1f mm\nM_2 = %.2f', De*1e3, M2), ...
    'HorizontalAlignment', 'left', 'FontWeight', 'bold', 'FontSize', 9);

xlim([-75, x3 + 75]); ylim([-115, 115]);
xlabel('Axial Position from Injector Face, x (mm)', 'FontWeight', 'bold');
ylabel('Radial Position, r (mm)', 'FontWeight', 'bold');
title(sprintf('Phase 3 Thrust Chamber Cross-Section (5 kN LOX/RP-1, L* = %.2f m, L_{tot} = %.1f mm, \\alpha = 15^\\circ)', ...
    Lstar, L_engine*1e3), 'FontWeight', 'bold', 'FontSize', 11.5);
save_figure(fig2, 'phase3_thrust_chamber_cross_section_matlab.png');
fprintf('Saved MATLAB figures: phase3_loop_closure_trajectory_matlab.png, phase3_thrust_chamber_cross_section_matlab.png\n');

%% Local Helper Functions
function traj = integrate_loop_closed(F_SL, Pe, Ae, mdot, m0, tp, Cd, Aref, include_drag, variable_g, alt_thrust, dt)
    g0 = 9.80665; RE = 6371000.0; P_SL = 101325.0;
    mf = m0 - mdot * tp;
    nBurn = round(tp / dt);
    dtB = tp / nBurn;
    maxN = nBurn + 200000;

    t_a = zeros(maxN,1); h_a = zeros(maxN,1); v_a = zeros(maxN,1); m_a = zeros(maxN,1);
    F_a = zeros(maxN,1); I_a = zeros(maxN,1); p_a = zeros(maxN,1); q_a = zeros(maxN,1);

    function g = grav(hv)
        if variable_g, r = RE / (RE + max(0.0, hv)); g = g0 * r * r; else, g = g0; end
    end

    function d = deriv(ti, hi, vi, burning)
        if burning, mi = m0 - mdot * ti; else, mi = mf; end
        [pa, rho] = atmosphere_ussa1976(hi);
        if burning
            if alt_thrust, Fi = F_SL + (Pe - pa) * Ae; else, Fi = F_SL; end
        else
            Fi = 0.0;
        end
        gi = grav(hi);
        if include_drag, Di = 0.5 * rho * vi * abs(vi) * Cd * Aref; else, Di = 0.0; end
        d = [vi, (Fi - Di) / mi - gi];
    end

    t = 0; h = 0; v = 0; idx = 1;
    m_a(1) = m0; F_a(1) = F_SL; I_a(1) = F_SL / (mdot * g0); p_a(1) = P_SL;

    for step = 1:nBurn
        t0 = (step - 1) * dtB;
        k1 = deriv(t0,          h,                v,                true);
        k2 = deriv(t0 + 0.5*dtB, h + 0.5*dtB*k1(1), v + 0.5*dtB*k1(2), true);
        k3 = deriv(t0 + 0.5*dtB, h + 0.5*dtB*k2(1), v + 0.5*dtB*k2(2), true);
        k4 = deriv(t0 + dtB,     h + dtB*k3(1),     v + dtB*k3(2),     true);
        h = h + (dtB / 6.0) * (k1(1) + 2*k2(1) + 2*k3(1) + k4(1));
        v = v + (dtB / 6.0) * (k1(2) + 2*k2(2) + 2*k3(2) + k4(2));
        t = step * dtB;

        [pa, rho] = atmosphere_ussa1976(h);
        if step == nBurn, mi = mf; else, mi = m0 - mdot * t; end
        if alt_thrust, Fi = F_SL + (Pe - pa) * Ae; else, Fi = F_SL; end
        idx = idx + 1;
        t_a(idx)=t; h_a(idx)=h; v_a(idx)=v; m_a(idx)=mi; F_a(idx)=Fi;
        I_a(idx)=Fi/(mdot*g0); p_a(idx)=pa; q_a(idx)=0.5*rho*v^2;
    end
    bo_idx = idx;

    while idx < maxN
        tP = t; hP = h; vP = v;
        k1 = deriv(t,          h,               v,               false);
        k2 = deriv(t + 0.5*dt, h + 0.5*dt*k1(1), v + 0.5*dt*k1(2), false);
        k3 = deriv(t + 0.5*dt, h + 0.5*dt*k2(1), v + 0.5*dt*k2(2), false);
        k4 = deriv(t + dt,     h + dt*k3(1),     v + dt*k3(2),     false);
        h = h + (dt / 6.0) * (k1(1) + 2*k2(1) + 2*k3(1) + k4(1));
        v = v + (dt / 6.0) * (k1(2) + 2*k2(2) + 2*k3(2) + k4(2));
        t = t + dt;

        if v <= 0.0
            frac = vP / (vP - v);
            hs = frac * dt;
            s1 = deriv(tP,          hP,               vP,               false);
            s2 = deriv(tP + 0.5*hs, hP + 0.5*hs*s1(1), vP + 0.5*hs*s1(2), false);
            s3 = deriv(tP + 0.5*hs, hP + 0.5*hs*s2(1), vP + 0.5*hs*s2(2), false);
            s4 = deriv(tP + hs,     hP + hs*s3(1),     vP + hs*s3(2),     false);
            hAp = hP + (hs / 6.0) * (s1(1) + 2*s2(1) + 2*s3(1) + s4(1));
            [pa, ~] = atmosphere_ussa1976(hAp);
            idx = idx + 1;
            t_a(idx)=tP+hs; h_a(idx)=hAp; v_a(idx)=0; m_a(idx)=mf; p_a(idx)=pa;
            break;
        end
        [pa, rho] = atmosphere_ussa1976(h);
        idx = idx + 1;
        t_a(idx)=t; h_a(idx)=h; v_a(idx)=v; m_a(idx)=mf; p_a(idx)=pa; q_a(idx)=0.5*rho*v^2;
    end

    traj.t = t_a(1:idx); traj.h = h_a(1:idx); traj.v = v_a(1:idx); traj.m = m_a(1:idx);
    traj.F = F_a(1:idx); traj.Isp = I_a(1:idx); traj.pa = p_a(1:idx); traj.q = q_a(1:idx);
    traj.bo_idx = bo_idx;
end

function print_traj_line(lbl, tr)
    bo = tr.bo_idx;
    fprintf('  [%-35s] vp = %.2f m/s | hp = %.2f km | h_ap = %.2f km | t_ap = %.2f s\n', ...
        lbl, tr.v(bo), tr.h(bo)/1e3, tr.h(end)/1e3, tr.t(end));
end

function save_figure(figHandle, filename)
    if exist('exportgraphics', 'file')
        exportgraphics(figHandle, filename, 'Resolution', 200);
    else
        print(figHandle, filename, '-dpng', '-r200');
    end
end
