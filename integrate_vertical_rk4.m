function traj = integrate_vertical_rk4(F, mdot, m0, tp, Cd, Aref, include_drag, variable_g, dt)
% INTEGRATE_VERTICAL_RK4  1D vertical rocket trajectory using 4th-order Runge-Kutta.
%   Integrates Sutton, Biblarz, & Morehart (10th Ed., Ch. 4) equation of motion:
%       m * (du/dt) = F - D - m*g
%   from launch (t = 0) through burnout (t = tp) and ballistic coast to apogee (u = 0).
%
%   Inputs:
%       F            - Constant thrust during burn [N]
%       mdot         - Constant propellant mass flow rate [kg/s]
%       m0           - Vehicle liftoff mass [kg]
%       tp           - Propellant burning time [s]
%       Cd           - Effective drag coefficient [-]
%       Aref         - Aerodynamic reference cross-sectional area [m^2]
%       include_drag - Logical flag: true to include USSA 1976 drag, false for drag-free
%       variable_g   - Logical flag: true for inverse-square g(h), false for constant g0
%       dt           - Integration time step [s] (default: 0.02 s)
%
%   Output:
%       traj         - Struct with time histories (t, h, v, m, a, q, D, dv_g, dv_d),
%                      burnout index (bo_idx), and peak dynamic pressure stats.

    if nargin < 9
        dt = 0.02;
    end

    g0 = 9.80665;     % Standard sea-level gravity [m/s^2]
    RE = 6371000.0;   % Mean Earth radius [m]
    mf = m0 - mdot * tp;

    nBurn = round(tp / dt);
    dtBurn = tp / nBurn;

    % Preallocate arrays with generous capacity (trimmed at apogee)
    maxSteps = nBurn + 200000;
    t_arr    = zeros(maxSteps, 1);
    h_arr    = zeros(maxSteps, 1);
    v_arr    = zeros(maxSteps, 1);
    m_arr    = zeros(maxSteps, 1);
    a_arr    = zeros(maxSteps, 1);
    q_arr    = zeros(maxSteps, 1);
    D_arr    = zeros(maxSteps, 1);
    dvg_arr  = zeros(maxSteps, 1);
    dvd_arr  = zeros(maxSteps, 1);

    % Local gravity helper
    function g = get_gravity(h_val)
        if variable_g
            ratio = RE / (RE + max(0.0, h_val));
            g = g0 * ratio * ratio;
        else
            g = g0;
        end
    end

    % State derivative: [dh/dt, dv/dt, d(dv_g)/dt, d(dv_d)/dt]
    function d = deriv(ti, hi, vi, burning)
        if burning
            mi = m0 - mdot * ti;
            Fi = F;
        else
            mi = mf;
            Fi = 0.0;
        end
        gi = get_gravity(hi);
        if include_drag
            rho = air_density_ussa1976(hi);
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
    t_arr(idx)   = 0.0;
    h_arr(idx)   = 0.0;
    v_arr(idx)   = 0.0;
    m_arr(idx)   = m0;
    a_arr(idx)   = d0(2);
    q_arr(idx)   = 0.0;
    D_arr(idx)   = 0.0;
    dvg_arr(idx) = 0.0;
    dvd_arr(idx) = 0.0;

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

        if step == nBurn
            mi = mf;
            Fi = 0.0;
        else
            mi = m0 - mdot * t;
            Fi = F;
        end
        if include_drag
            rho = air_density_ussa1976(h);
            qi  = 0.5 * rho * v * v;
            Di  = qi * Cd * Aref;
        else
            qi = 0.0;
            Di = 0.0;
        end
        gi = get_gravity(h);
        ai = (Fi - Di) / mi - gi;

        idx = idx + 1;
        t_arr(idx)   = t;
        h_arr(idx)   = h;
        v_arr(idx)   = v;
        m_arr(idx)   = mi;
        a_arr(idx)   = ai;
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
            % Exact fractional RK4 substep to v = 0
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

            idx = idx + 1;
            t_arr(idx)   = tAp;
            h_arr(idx)   = hAp;
            v_arr(idx)   = vAp;
            m_arr(idx)   = mf;
            a_arr(idx)   = -get_gravity(hAp);
            q_arr(idx)   = 0.0;
            D_arr(idx)   = 0.0;
            dvg_arr(idx) = dvgAp;
            dvd_arr(idx) = dvdAp;
            break;
        end

        if include_drag
            rho = air_density_ussa1976(h);
            qi  = 0.5 * rho * v * v;
            Di  = qi * Cd * Aref;
        else
            qi = 0.0;
            Di = 0.0;
        end
        gi = get_gravity(h);
        ai = -Di / mf - gi;

        idx = idx + 1;
        t_arr(idx)   = t;
        h_arr(idx)   = h;
        v_arr(idx)   = v;
        m_arr(idx)   = mf;
        a_arr(idx)   = ai;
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
    traj.q      = q_arr(1:idx);
    traj.D      = D_arr(1:idx);
    traj.dv_g   = dvg_arr(1:idx);
    traj.dv_d   = dvd_arr(1:idx);
    traj.bo_idx = bo_idx;

    [traj.maxQ, q_idx] = max(traj.q);
    traj.t_maxQ = traj.t(q_idx);
    traj.h_maxQ = traj.h(q_idx);
end
