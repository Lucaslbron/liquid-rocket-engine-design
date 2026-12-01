"""
Phase 1: Mission and Performance Budget
Liquid Rocket Engine Design Project
Theory & Equations: Sutton, Biblarz, & Morehart, Rocket Propulsion Elements, 10th Ed. (Ch. 4)

Computes:
  1. Ideal rocket equation (mass ratio MR = mf/m0, effective exhaust velocity c, ideal dV)
  2. Propellant flow rate, propellant mass, liftoff mass, and liftoff T/W check
  3. Analytical drag-free burnout velocity/altitude and coast apogee (constant g0)
  4. Numerical 1D RK4 vertical ascent with US Standard Atmosphere 1976 drag & inverse-square g(h)
  5. Sensitivity study: -5% Isp (both fixed-mp and fixed-tp conventions) and +10% structural mass

Update Isp, F, tp, and ms in Phase 3 to close the design loop.
"""

import math
from dataclasses import dataclass

G0 = 9.80665        # Standard sea-level gravity (m/s^2)
RE = 6_371_000.0    # Mean Earth radius (m)
R_AIR = 287.05287   # Specific gas constant for dry air (J/(kg*K))


def air_density_ussa1976(h: float) -> float:
    """1976 U.S. Standard Atmosphere air density rho(h) in kg/m^3."""
    h = max(0.0, h)
    H = (RE * h) / (RE + h)  # Geopotential altitude (m)
    if H > 86_000.0:
        return 6.95788e-6 * math.exp(-(H - 86_000.0) / 5800.0)

    hb = [0.0, 11_000.0, 20_000.0, 32_000.0, 47_000.0, 51_000.0, 71_000.0, 86_000.0]
    Lb = [-0.0065, 0.0, 0.0010, 0.0028, 0.0, -0.0028, -0.0020]
    Tb = [288.15, 216.65, 216.65, 228.65, 270.65, 270.65, 214.65]
    Pb = [101325.0, 22632.06, 5474.889, 868.0187, 110.9063, 66.93887, 3.956420]

    idx = 0
    for k in range(7):
        if hb[k] <= H <= hb[k + 1]:
            idx = k
            break
    dH = H - hb[idx]
    T = Tb[idx] + Lb[idx] * dH
    if abs(Lb[idx]) < 1e-12:
        P = Pb[idx] * math.exp(-G0 * dH / (R_AIR * Tb[idx]))
    else:
        P = Pb[idx] * (T / Tb[idx]) ** (-G0 / (R_AIR * Lb[idx]))
    return P / (R_AIR * T)


def gravity(h: float, variable_g: bool = True) -> float:
    if not variable_g:
        return G0
    return G0 * (RE / (RE + max(0.0, h))) ** 2


def integrate_vertical(F: float, mdot: float, m0: float, tp: float,
                       Cd: float, Aref: float, include_drag: bool,
                       variable_g: bool, dt: float = 0.02):
    """4th-order Runge-Kutta vertical trajectory integration through burnout and coast to apogee."""
    mf = m0 - mdot * tp

    def deriv(t, h, v, burning):
        m = (m0 - mdot * t) if burning else mf
        thrust = F if burning else 0.0
        g = gravity(h, variable_g)
        rho = air_density_ussa1976(h) if include_drag else 0.0
        D = 0.5 * rho * v * abs(v) * Cd * Aref if include_drag else 0.0
        a = (thrust - D) / m - g
        return v, a, g, D / m

    t = h = v = dv_g = dv_d = 0.0
    max_q = 0.0

    # Powered flight
    n_burn = round(tp / dt)
    dt_b = tp / n_burn
    for step in range(n_burn):
        t0 = step * dt_b
        k1 = deriv(t0, h, v, True)
        k2 = deriv(t0 + 0.5 * dt_b, h + 0.5 * dt_b * k1[0], v + 0.5 * dt_b * k1[1], True)
        k3 = deriv(t0 + 0.5 * dt_b, h + 0.5 * dt_b * k2[0], v + 0.5 * dt_b * k2[1], True)
        k4 = deriv(t0 + dt_b, h + dt_b * k3[0], v + dt_b * k3[1], True)
        h += (dt_b / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        v += (dt_b / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        dv_g += (dt_b / 6.0) * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        dv_d += (dt_b / 6.0) * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
        t = (step + 1) * dt_b
        if include_drag:
            q = 0.5 * air_density_ussa1976(h) * v * v
            max_q = max(max_q, q)

    burnout = {"t": t, "h": h, "v": v, "dv_g": dv_g, "dv_d": dv_d}

    # Coast to apogee
    while v > 0.0:
        t_prev, h_prev, v_prev, dvg_prev, dvd_prev = t, h, v, dv_g, dv_d
        k1 = deriv(t, h, v, False)
        k2 = deriv(t + 0.5 * dt, h + 0.5 * dt * k1[0], v + 0.5 * dt * k1[1], False)
        k3 = deriv(t + 0.5 * dt, h + 0.5 * dt * k2[0], v + 0.5 * dt * k2[1], False)
        k4 = deriv(t + dt, h + dt * k3[0], v + dt * k3[1], False)
        h += (dt / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        v += (dt / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        dv_g += (dt / 6.0) * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        dv_d += (dt / 6.0) * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
        t += dt
        if v <= 0.0:
            frac = v_prev / (v_prev - v)
            h_sub = frac * dt
            s1 = deriv(t_prev, h_prev, v_prev, False)
            s2 = deriv(t_prev + 0.5 * h_sub, h_prev + 0.5 * h_sub * s1[0], v_prev + 0.5 * h_sub * s1[1], False)
            s3 = deriv(t_prev + 0.5 * h_sub, h_prev + 0.5 * h_sub * s2[0], v_prev + 0.5 * h_sub * s2[1], False)
            s4 = deriv(t_prev + h_sub, h_prev + h_sub * s3[0], v_prev + h_sub * s3[1], False)
            h = h_prev + (h_sub / 6.0) * (s1[0] + 2 * s2[0] + 2 * s3[0] + s4[0])
            dv_d = dvd_prev + (h_sub / 6.0) * (s1[3] + 2 * s2[3] + 2 * s3[3] + s4[3])
            t = t_prev + h_sub
            break

    apogee = {"t": t, "h": h, "dv_d_coast": dv_d - burnout["dv_d"], "max_q": max_q}
    return burnout, apogee


def run_case(name: str, F: float, Isp: float, tp: float, ms: float, mpay: float, Cd: float, Aref: float):
    c = Isp * G0
    mdot = F / c
    mp = mdot * tp
    mf = ms + mpay
    m0 = mf + mp
    MR = mf / m0
    dv_ideal = c * math.log(m0 / mf)
    tw0 = F / (m0 * G0)

    # Analytical Ch. 4 (drag-free, constant g0)
    dv_g = G0 * tp
    vp_nd = dv_ideal - dv_g
    hp_nd = c * tp * (1.0 + (MR / (1.0 - MR)) * math.log(MR)) - 0.5 * G0 * tp**2
    h_coast_nd = vp_nd**2 / (2.0 * G0)
    h_ap_nd = hp_nd + h_coast_nd

    bo_dc, ap_dc = integrate_vertical(F, mdot, m0, tp, Cd, Aref, include_drag=True, variable_g=False)
    bo_dv, ap_dv = integrate_vertical(F, mdot, m0, tp, Cd, Aref, include_drag=True, variable_g=True)

    print(f"\n=== {name} ===")
    print(f"  m0={m0:.3f} kg, mp={mp:.3f} kg, mf={mf:.2f} kg, MR={MR:.4f}, T/W0={tw0:.3f}")
    print(f"  Ideal dV={dv_ideal:.2f} m/s | No-Drag (const g0): vp={vp_nd:.2f} m/s, hp={hp_nd/1e3:.2f} km, h_ap={h_ap_nd/1e3:.2f} km")
    print(f"  With Drag (const g0): vp={bo_dc['v']:.2f} m/s, hp={bo_dc['h']/1e3:.2f} km, dv_d_burn={bo_dc['dv_d']:.2f} m/s, dv_d_coast={ap_dc['dv_d_coast']:.2f} m/s, h_ap={ap_dc['h']/1e3:.2f} km")
    print(f"  With Drag (var g(h)): vp={bo_dv['v']:.2f} m/s, hp={bo_dv['h']/1e3:.2f} km, h_ap={ap_dv['h']/1e3:.2f} km, MaxQ={ap_dv['max_q']/1e3:.2f} kPa")


if __name__ == "__main__":
    F = 5000.0
    Isp0 = 250.0
    tp0 = 30.0
    ms0 = 25.0
    mpay = 10.0
    d_body = 0.20
    Aref = math.pi * d_body**2 / 4.0
    Cd = 0.40

    run_case("Baseline (Isp=250s, ms=25kg)", F, Isp0, tp0, ms0, mpay, Cd, Aref)
    run_case("-5% Isp (Fixed mp, tp=28.5s)", F, Isp0 * 0.95, tp0 * 0.95, ms0, mpay, Cd, Aref)
    run_case("-5% Isp (Fixed tp=30s, mp=64.4kg)", F, Isp0 * 0.95, tp0, ms0, mpay, Cd, Aref)
    run_case("+10% Structural Mass (ms=27.5kg)", F, Isp0, tp0, ms0 * 1.10, mpay, Cd, Aref)
