function traj = integrate_vertical_rk4(F_SL, mdot, m0, tp, Cd, Aref, include_drag, variable_g, dt, Pe, Ae, alt_thrust)
% INTEGRATE_VERTICAL_RK4  1D vertical rocket trajectory using 4th-order Runge-Kutta.
%   Shared trajectory engine for Phase 1 (constant thrust) and Phase 3 (loop-closed
%   altitude-compensated thrust). Integrates Sutton, Biblarz, & Morehart (10th Ed., Ch. 4):
%       m * (du/dt) = F(h) - D - m*g(h)
%   from launch (t = 0) through burnout (t = tp) and ballistic coast to apogee (u = 0).
%
%   Inputs:
%       F_SL         - Sea-level constant thrust during burn [N]
%       mdot         - Constant propellant mass flow rate [kg/s]
%       m0           - Vehicle liftoff mass [kg]
%       tp           - Propellant burning time [s]
%       Cd           - Effective drag coefficient [-]
%       Aref         - Aerodynamic reference cross-sectional area [m^2]
%       include_drag - Logical: true for USSA 1976 drag, false for drag-free
%       variable_g   - Logical: true for inverse-square g(h), false for constant g0
%       dt           - Integration time step [s] (default: 0.02 s)
%       Pe           - (Optional) Nozzle exit pressure [Pa] (default: 101325 Pa)
%       Ae           - (Optional) Nozzle exit area [m^2] (default: 0 m^2)
%       alt_thrust   - (Optional) Logical: true to add Sutton Ch. 3 pressure thrust
%                      (Pe - Pa(h))*Ae during burn (default: false)
%
%   Output:
%       traj         - Struct containing time histories (t, h, v, m, a, F, Isp, pa, q, D,
%                      dv_g, dv_d), burnout index (bo_idx), and Max-Q statistics.

    if nargin < 9  || isempty(dt),         dt = 0.02;         end
    if nargin < 10 || isempty(Pe),         Pe = 101325.0;     end
    if nargin < 11 || isempty(Ae),         Ae = 0.0;          end
    if nargin < 12 || isempty(alt_thrust), alt_thrust = false; end

    g0   = 9.80665;     % Standard sea-level gravity [m/s^2]
    RE   = 6371000.0;   % Mean Earth radius [m]
    P_SL = 101325.0;    % Sea-level pressure [Pa]
    mf   = m0 - mdot * tp;

    nBurn  = round(tp / dt);
    dtBurn = tp / nBurn;

    % Preallocate arrays (trimmed at apogee)
    maxSteps = nBurn + 200000;
    t_arr    = zeros(maxSteps, 1);
    h_arr    = zeros(maxSteps, 1);
    v_arr    = zeros(maxSteps, 1);
    m_arr    = zeros(maxSteps, 1);
    a_arr    = zeros(maxSteps, 1);
    F_arr    = zeros(maxSteps, 1);
    Isp_arr  = zeros(maxSteps, 1);
    pa_arr   = zeros(maxSteps, 1);
    q_arr    = zeros(maxSteps, 1);
    D_arr    = zeros(maxSteps, 1);
    dvg_arr  = zeros(maxSteps, 1);
    dvd_arr  = zeros(maxSteps, 1);

    function g = get_gravity(h_val)
        if variable_g
            ratio = RE / (RE + max(0.0, h_val));
            g = g0 * ratio * ratio;
        else
            g = g0;
        end
    end

    function d = deriv(ti, hi, vi, burning)
        if burning
            mi = m0 - mdot * ti;
        else
            mi = mf;
        end
        if include_drag || (burning && alt_thrust)
            [pa, rho] = atmosphere_ussa1976(hi);
        else
            pa = P_SL; rho = 0.0;
        end
        if burning
            if alt_thrust
                Fi = F_SL + (Pe - pa) * Ae;
            else
                Fi = F_SL;
            end
        else
            Fi = 0.0;
        end
        gi = get_gravity(hi);
        if include_drag
            Di = 0.5 * rho * vi * abs(vi) * Cd * Aref;
        else
            Di = 0.0;
        end
        ai = (Fi - Di) / mi - gi;
        d = [vi, ai, gi, Di / mi];
    end

    % Initial state (t = 0)
    t = 0.0; h = 0.0; v = 0.0; dv_g = 0.0; dv_d = 0.0;
    d0 = deriv(0.0, 0.0, 0.0, true);
    idx = 1;
    t_arr(1)   = 0.0;
    h_arr(1)   = 0.0;
    v_arr(1)   = 0.0;
    m_arr(1)   = m0;
    a_arr(1)   = d0(2);
    F_arr(1)   = F_SL;
    Isp_arr(1) = F_SL / (mdot * g0);
    pa_arr(1)  = P_SL;

    % Phase A: Powered flight strictly to t = tp (burning = true on all RK4 stages)
    for step = 1:nBurn
        t0 = (step - 1) * dtBurn;
        k1 = deriv(t0,               h,                    v,                    true);
        k2 = deriv(t0 + 0.5*dtBurn,  h + 0.5*dtBurn*k1(1), v + 0.5*dtBurn*k1(2), true);
        k3 = deriv(t0 + 0.5*dtBurn,  h + 0.5*dtBurn*k2(1), v + 0.5*dtBurn*k2(2), true);
        k4 = deriv(t0 + dtBurn,      h + dtBurn*k3(1),     v + dtBurn*k3(2),     true);

        h    = h    + (dtBurn / 6.0) * (k1(1) + 2.0*k2(1) + 2.0*k3(1) + k4(1));
        v    = v    + (dtBurn / 6.0) * (k1(2) + 2.0*k2(2) + 2.0*k3(2) + k4(2));
        dv_g = dv_g + (dtBurn / 6.0) * (k1(3) + 2.0*k2(3) + 2.0*k3(3) + k4(3));
        dv_d = dv_d + (dtBurn / 6.0) * (k1(4) + 2.0*k2(4) + 2.0*k3(4) + k4(4));
        t    = step * dtBurn;

        [pa, rho] = atmosphere_ussa1976(h);
        if step == nBurn
            mi = mf;
        else
            mi = m0 - mdot * t;
        end
        if alt_thrust
            Fi = F_SL + (Pe - pa) * Ae;
        else
            Fi = F_SL;
        end
        if include_drag
            qi = 0.5 * rho * v * v;
            Di = qi * Cd * Aref;
        else
            qi = 0.0; Di = 0.0;
        end
        gi = get_gravity(h);
        ai = ((step == nBurn) * 0.0 + (step < nBurn) * Fi - Di) / mi - gi;

        idx = idx + 1;
        t_arr(idx)   = t;
        h_arr(idx)   = h;
        v_arr(idx)   = v;
        m_arr(idx)   = mi;
        a_arr(idx)   = ai;
        F_arr(idx)   = Fi;
        Isp_arr(idx) = Fi / (mdot * g0);
        pa_arr(idx)  = pa;
        q_arr(idx)   = qi;
        D_arr(idx)   = Di;
        dvg_arr(idx) = dv_g;
        dvd_arr(idx) = dv_d;
    end

    bo_idx = idx;

    % Phase B: Ballistic coast until apogee (v crosses 0)
    dtCoast = dt;
    while idx < maxSteps
        tPrev = t; hPrev = h; vPrev = v; dvgPrev = dv_g; dvdPrev = dv_d;

        k1 = deriv(t,               h,                     v,                     false);
        k2 = deriv(t + 0.5*dtCoast, h + 0.5*dtCoast*k1(1), v + 0.5*dtCoast*k1(2), false);
        k3 = deriv(t + 0.5*dtCoast, h + 0.5*dtCoast*k2(1), v + 0.5*dtCoast*k2(2), false);
        k4 = deriv(t + dtCoast,     h + dtCoast*k3(1),     v + dtCoast*k3(2),     false);

        h    = h    + (dtCoast / 6.0) * (k1(1) + 2.0*k2(1) + 2.0*k3(1) + k4(1));
        v    = v    + (dtCoast / 6.0) * (k1(2) + 2.0*k2(2) + 2.0*k3(2) + k4(2));
        dv_g = dv_g + (dtCoast / 6.0) * (k1(3) + 2.0*k2(3) + 2.0*k3(3) + k4(3));
        dv_d = dv_d + (dtCoast / 6.0) * (k1(4) + 2.0*k2(4) + 2.0*k3(4) + k4(4));
        t    = t    + dtCoast;

        if v <= 0.0
            frac = vPrev / (vPrev - v);
            hSub = frac * dtCoast;
            s1 = deriv(tPrev,            hPrev,                  vPrev,                  false);
            s2 = deriv(tPrev + 0.5*hSub, hPrev + 0.5*hSub*s1(1), vPrev + 0.5*hSub*s1(2), false);
            s3 = deriv(tPrev + 0.5*hSub, hPrev + 0.5*hSub*s2(1), vPrev + 0.5*hSub*s2(2), false);
            s4 = deriv(tPrev + hSub,     hPrev + hSub*s3(1),     vPrev + hSub*s3(2),     false);

            tAp   = tPrev + hSub;
            hAp   = hPrev   + (hSub / 6.0) * (s1(1) + 2.0*s2(1) + 2.0*s3(1) + s4(1));
            vAp   = max(0.0, vPrev + (hSub / 6.0) * (s1(2) + 2.0*s2(2) + 2.0*s3(2) + s4(2)));
            dvgAp = dvgPrev + (hSub / 6.0) * (s1(3) + 2.0*s2(3) + 2.0*s3(3) + s4(3));
            dvdAp = dvdPrev + (hSub / 6.0) * (s1(4) + 2.0*s2(4) + 2.0*s3(4) + s4(4));
            [paAp, ~] = atmosphere_ussa1976(hAp);

            idx = idx + 1;
            t_arr(idx)   = tAp;
            h_arr(idx)   = hAp;
            v_arr(idx)   = vAp;
            m_arr(idx)   = mf;
            a_arr(idx)   = -get_gravity(hAp);
            pa_arr(idx)  = paAp;
            dvg_arr(idx) = dvgAp;
            dvd_arr(idx) = dvdAp;
            break;
        end

        [pa, rho] = atmosphere_ussa1976(h);
        if include_drag
            qi = 0.5 * rho * v * v;
            Di = qi * Cd * Aref;
        else
            qi = 0.0; Di = 0.0;
        end
        gi = get_gravity(h);
        ai = -Di / mf - gi;

        idx = idx + 1;
        t_arr(idx)   = t;
        h_arr(idx)   = h;
        v_arr(idx)   = v;
        m_arr(idx)   = mf;
        a_arr(idx)   = ai;
        pa_arr(idx)  = pa;
        q_arr(idx)   = qi;
        D_arr(idx)   = Di;
        dvg_arr(idx) = dv_g;
        dvd_arr(idx) = dv_d;
    end

    % Trim preallocated arrays
    traj.t      = t_arr(1:idx);
    traj.h      = h_arr(1:idx);
    traj.v      = v_arr(1:idx);
    traj.m      = m_arr(1:idx);
    traj.a      = a_arr(1:idx);
    traj.F      = F_arr(1:idx);
    traj.Isp    = Isp_arr(1:idx);
    traj.pa     = pa_arr(1:idx);
    traj.q      = q_arr(1:idx);
    traj.D      = D_arr(1:idx);
    traj.dv_g   = dvg_arr(1:idx);
    traj.dv_d   = dvd_arr(1:idx);
    traj.bo_idx = bo_idx;

    [traj.maxQ, q_idx] = max(traj.q);
    traj.t_maxQ = traj.t(q_idx);
    traj.h_maxQ = traj.h(q_idx);
end
