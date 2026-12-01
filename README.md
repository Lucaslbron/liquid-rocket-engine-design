# Liquid Rocket Engine Design Project (5 kN Sounding Rocket)

Engineering calculation scripts, MATLAB models, CSV data tables, and plots for a pressure-fed, single-stage `5 kN` liquid-propellant sounding rocket engine (**LOX / RP-1**, $r = 2.25$, $p_c = 2.50\text{ MPa}$), anchored to Sutton, Biblarz, & Morehart (*Rocket Propulsion Elements*, 10th Edition).

## Final Closed-Loop Summary
- **Propellants & Operating Point:** LOX / RP-1, $r = 2.25$, $p_c = 2.50\text{ MPa}$, $t_p = 30.0\text{ s}$
- **Thrust & Specific Impulse:** $F_{\text{SL}} = 5.00\text{ kN}$ ($I_{s,\text{SL}} = 243.9\text{ s}$), $F_{\text{vac}} = 5.62\text{ kN}$ ($I_{s,\text{vac}} = 273.9\text{ s}$), flight-averaged $I_s = 257.5\text{ s}$
- **Nozzle & Chamber:** $D_t = 42.6\text{ mm}$, $D_e = 88.0\text{ mm}$ ($\epsilon = 4.27$, $15^\circ$ cone, $\lambda = 0.983$), $D_c = 85.1\text{ mm}$, $L^* = 1.15\text{ m}$, total engine length `384.9 mm`, silica-phenolic ablative + graphite throat + `6%` RP-1 film cooling
- **Vehicle Mass & Apogee:** $m_0 = 98.98\text{ kg}$ ($\le 100\text{ kg}$ PASS), $T/W_0 = 5.151$ ($\ge 5.0$ PASS), predicted apogee w/ drag = **`101.9 km`** (const SL $F$) / **`121.2 km`** (altitude-compensated $F(h)$)

## Repository Files

### Phase 1 — Mission & Performance Budget (Chapter 4)
- `phase1_performance_budget.m` — Main MATLAB driver (analytical Ch. 4 equations, 1D RK4 ascent with U.S. Standard Atmosphere 1976 drag & inverse-square gravity, sensitivity study, CSV export, and plots)
- `run_phase1_case.m`, `integrate_vertical_rk4.m`, `air_density_ussa1976.m` — Reusable MATLAB functions
- `phase1_performance_budget.py`, `run_phase1.ps1` — Python & PowerShell/.NET verification scripts
- `phase1_baseline_trajectory.csv`, `velocity_altitude_vs_time.png`, `sensitivity_study.png`

### Phase 2 — Propellant Selection & Tank Sizing (Chapters 5 & 7)
- `phase2_propellant_selection.m`, `ideal_nozzle_cf.m` — MATLAB trade study, `2.0` vs. `2.5 MPa` check, and LOX/RP-1 tank sizing
- `run_phase2.ps1` — PowerShell/.NET verification & plot script
- `phase2_trade_study.csv`, `phase2_propellant_trade_study.png`, `phase2_tank_sizing_layout.png`

### Phase 3 — Integration, Engine Sizing & Loop Closure (Chapters 3, 4, 7, & 8)
- `phase3_integration_and_sizing.m`, `atmosphere_ussa1976.m` — MATLAB nozzle/chamber/injector sizing, loop-closed RK4 trajectory recomputation (const SL & altitude-varying pressure thrust), CSV export, and plots
- `run_phase3.ps1` — PowerShell/.NET verification, labeled cross-section drawing, and plot script
- `phase3_loop_closed_trajectory.csv` — Loop-closed high-fidelity trajectory data
- `phase3_thrust_chamber_cross_section.png` — Labeled cross-section drawing of the `5 kN` thrust chamber
- `phase3_loop_closure_trajectory.png` — Phase 1 vs. Phase 3 closed-loop velocity and altitude comparison
