function r = run_phase1_case(name, label_lines, F, Isp, tp, ms, mpay, Cd, Aref)
% RUN_PHASE1_CASE  Evaluate one Phase 1 rocket performance configuration.
%   Computes Sutton Ch. 4 analytical drag-free results and all four RK4
%   numerical trajectory variants:
%     1) No Drag, Constant g0 (analytical verification)
%     2) No Drag, Variable g(h)
%     3) With Drag, Constant g0
%     4) With Drag, Variable g(h) (high-fidelity reference)

    g0 = 9.80665;  % Standard sea-level gravity [m/s^2]

    r.name        = name;
    r.label_lines = label_lines;
    r.F           = F;
    r.Isp         = Isp;
    r.c           = Isp * g0;
    r.mdot        = F / r.c;
    r.tp          = tp;
    r.mp          = r.mdot * tp;
    r.ms          = ms;
    r.mpay        = mpay;
    r.mf          = ms + mpay;
    r.m0          = r.mf + r.mp;
    r.MR          = r.mf / r.m0;          % Sutton mass ratio convention (mf / m0 < 1)
    r.zeta        = r.mp / r.m0;          % Propellant mass fraction
    r.TW0         = F / (r.m0 * g0);      % Liftoff thrust-to-weight ratio
    r.dv_ideal    = r.c * log(r.m0 / r.mf);

    % Analytical Ch. 4 (drag-free, constant g0, vertical ascent)
    r.dv_g_analyt           = g0 * tp;
    r.vp_analyt_nodrag      = r.dv_ideal - r.dv_g_analyt;
    r.hp_analyt_nodrag      = r.c * tp * (1.0 + (r.MR / (1.0 - r.MR)) * log(r.MR)) - 0.5 * g0 * tp^2;
    r.hcoast_analyt_nodrag  = r.vp_analyt_nodrag^2 / (2.0 * g0);
    r.hapogee_analyt_nodrag = r.hp_analyt_nodrag + r.hcoast_analyt_nodrag;
    r.tapogee_analyt_nodrag = tp + r.vp_analyt_nodrag / g0;

    dt = 0.02;

    % 1. Numerical: No Drag, Constant g0 (verification check)
    r.traj_nodrag_cg = integrate_vertical_rk4(F, r.mdot, r.m0, tp, Cd, Aref, false, false, dt);

    % 2. Numerical: No Drag, Variable g(h)
    r.traj_nodrag_vg = integrate_vertical_rk4(F, r.mdot, r.m0, tp, Cd, Aref, false, true, dt);
    bo = r.traj_nodrag_vg.bo_idx;
    r.vp_num_nodrag      = r.traj_nodrag_vg.v(bo);
    r.hp_num_nodrag      = r.traj_nodrag_vg.h(bo);
    r.dv_g_num_nodrag    = r.traj_nodrag_vg.dv_g(bo);
    r.hapogee_num_nodrag = r.traj_nodrag_vg.h(end);
    r.tapogee_num_nodrag = r.traj_nodrag_vg.t(end);

    % 3. Numerical: With Drag, Constant g0
    r.traj_drag_cg = integrate_vertical_rk4(F, r.mdot, r.m0, tp, Cd, Aref, true, false, dt);
    bo = r.traj_drag_cg.bo_idx;
    r.vp_num_drag_cg      = r.traj_drag_cg.v(bo);
    r.hp_num_drag_cg      = r.traj_drag_cg.h(bo);
    r.dv_d_burn_cg        = r.traj_drag_cg.dv_d(bo);
    r.dv_d_coast_cg       = r.traj_drag_cg.dv_d(end) - r.traj_drag_cg.dv_d(bo);
    r.hapogee_num_drag_cg = r.traj_drag_cg.h(end);
    r.tapogee_num_drag_cg = r.traj_drag_cg.t(end);
    r.maxQ_cg             = r.traj_drag_cg.maxQ;
    r.t_maxQ_cg           = r.traj_drag_cg.t_maxQ;
    r.h_maxQ_cg           = r.traj_drag_cg.h_maxQ;

    % 4. Numerical: With Drag, Variable g(h) (high-fidelity)
    r.traj_drag_vg = integrate_vertical_rk4(F, r.mdot, r.m0, tp, Cd, Aref, true, true, dt);
    bo = r.traj_drag_vg.bo_idx;
    r.vp_num_drag_vg      = r.traj_drag_vg.v(bo);
    r.hp_num_drag_vg      = r.traj_drag_vg.h(bo);
    r.dv_g_vg             = r.traj_drag_vg.dv_g(bo);
    r.dv_d_burn_vg        = r.traj_drag_vg.dv_d(bo);
    r.dv_d_coast_vg       = r.traj_drag_vg.dv_d(end) - r.traj_drag_vg.dv_d(bo);
    r.hapogee_num_drag_vg = r.traj_drag_vg.h(end);
    r.tapogee_num_drag_vg = r.traj_drag_vg.t(end);
    r.maxQ_vg             = r.traj_drag_vg.maxQ;
    r.t_maxQ_vg           = r.traj_drag_vg.t_maxQ;
    r.h_maxQ_vg           = r.traj_drag_vg.h_maxQ;
end
