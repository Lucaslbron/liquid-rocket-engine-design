# Liquid Rocket Engine Design Project (5 kN Sounding Rocket)

Engineering calculation scripts, MATLAB models, CSV data tables, and plots for a pressure-fed, single-stage `5 kN` liquid-propellant sounding rocket engine, anchored to Sutton, Biblarz, & Morehart (*Rocket Propulsion Elements*, 10th Edition).

## Project Structure

### Phase 1 — Mission & Performance Budget (Chapter 4)
- `phase1_performance_budget.m` — Main MATLAB driver (analytical Ch. 4 equations, 1D RK4 ascent with U.S. Standard Atmosphere 1976 drag and inverse-square gravity, sensitivity study, CSV export, and plots)
- `run_phase1_case.m` — Reusable case evaluator for Phase 3 loop closure
- `integrate_vertical_rk4.m` — 4th-order Runge–Kutta vertical trajectory integrator
- `air_density_ussa1976.m` — Standalone 1976 U.S. Standard Atmosphere model
- `phase1_performance_budget.py` / `run_phase1.ps1` — Python & PowerShell/.NET verification scripts
- `phase1_baseline_trajectory.csv` — Time-series trajectory output
- `velocity_altitude_vs_time.png` & `sensitivity_study.png` — Phase 1 trajectory & sensitivity figures

### Phase 2 — Propellant Selection & Tank Sizing (Chapters 5 & 7)
- `phase2_propellant_selection.m` — Main MATLAB driver (4-candidate trade study, weighted decision matrix, `2.0 MPa` vs. `2.5 MPa` chamber-pressure check, LOX/RP-1 flow & tank sizing, CSV export, and plots)
- `ideal_nozzle_cf.m` — Reusable Sutton Ch. 3 ideal thrust coefficient (`CF`) and optimum expansion ratio (`Ae/At`) helper
- `run_phase2.ps1` — Executed PowerShell/.NET verification & plot script
- `phase2_trade_study.csv` — Exported trade-study comparison table
- `phase2_propellant_trade_study.png` & `phase2_tank_sizing_layout.png` — Phase 2 trade study & tank geometry figures

### Phase 3 — Integration, Engine Sizing & Loop Closure *(Upcoming)*
- Nozzle, combustion chamber, and injector sizing (`Pc = 2.5 MPa`, `LOX/RP-1`, `r = 2.25`)
- Loop-closed apogee recomputation, engine data sheet, and thrust-chamber cross-section
