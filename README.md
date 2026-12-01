# Liquid Rocket Engine Design Project (`5 kN` Sounding Rocket)

100% MATLAB engineering modeling suite, CSV data tables, and publication-ready figures for a pressure-fed, single-stage `5 kN` liquid-propellant sounding rocket engine (**LOX / RP-1**, $r = 2.25$, $p_c = 2.50\text{ MPa}$). All governing equations and tabulated propellant data follow **Sutton, Biblarz, & Morehart, *Rocket Propulsion Elements*, 10th Edition** (ISBN `978-1-394-18721-8`, Chapters 3, 4, 5, 7, & 8).

---

## 1. Quick Start (How to Run in MATLAB)

No extra MATLAB toolboxes are required.

1. Open **MATLAB**.
2. Set MATLAB's **Current Folder** to this repository folder (`liquid-rocket-engine-design`).
3. To run the **entire project (Phases 1 → 2 → 3)** in one step, type the following in the Command Window and press Enter:
   ```matlab
   run_all_phases
   ```
4. Or run any phase on its own:
   - `phase1_performance_budget` — Mission & Performance Budget (Chapter 4)
   - `phase2_propellant_selection` — Propellant Trade Study & Tank Sizing (Chapters 5 & 7)
   - `phase3_integration_and_sizing` — Nozzle/Chamber/Injector Sizing & Loop Closure (Chapters 3, 4, 7, & 8)

Each driver prints formatted engineering tables to the Command Window and regenerates its `.csv` data tables and `.png` plots directly in this folder.

---

## 2. How the Code Fits Together (Architecture)

All three phases share **three single-source-of-truth physics functions** so that there is zero duplicated code and zero parameter drift between phases:

```mermaid
flowchart TD
    subgraph Shared["Shared Physics Functions (Single Source of Truth)"]
        ATM["atmosphere_ussa1976.m<br/>1976 U.S. Std. Atmosphere P(h), rho(h)"]
        RK4["integrate_vertical_rk4.m<br/>1D RK4 Ascent & Coast Solver"]
        CF["ideal_nozzle_cf.m<br/>Sutton Ch. 3 Ideal CF & Ae/At"]
        ATM --> RK4
    end

    MASTER["run_all_phases.m<br/>Master Pipeline Runner"] --> P1
    MASTER --> P2
    MASTER --> P3

    subgraph Phase1["Phase 1: Mission & Performance Budget (Ch. 4)"]
        P1["phase1_performance_budget.m"]
        P1C["run_phase1_case.m"]
        P1 --> P1C
        RK4 --> P1C
    end

    subgraph Phase2["Phase 2: Propellant Selection & Tank Sizing (Ch. 5 & 7)"]
        P2["phase2_propellant_selection.m"]
        CF --> P2
    end

    subgraph Phase3["Phase 3: Integration, Engine Sizing & Loop Closure (Ch. 3, 4, 7, 8)"]
        P3["phase3_integration_and_sizing.m"]
        CF --> P3
        RK4 --> P3
    end

    P1 -. "Assumed Isp = 250 s, d = 0.20 m, ms = 25 kg" .-> P2
    P2 -. "Selected LOX/RP-1, r = 2.25, Pc = 2.5 MPa, Tank OD = 195 mm" .-> P3
    P3 -. "Closed-loop Isp, mdot, mf (incl. 2% residuals) -> Recomputed Apogee" .-> P1
```

---

## 3. Complete File & Function Reference

### A. Master Runner & Phase Driver Scripts (Scripts You Run)

| File | Role | What It Computes & Outputs |
| :--- | :--- | :--- |
| **`run_all_phases.m`** | Master script | Clears the Command Window once and runs Phases 1, 2, and 3 in sequence so every table, CSV, and plot is refreshed in one click. |
| **`phase1_performance_budget.m`** | Phase 1 driver (Ch. 4) | Sets baseline requirements (`F = 5 kN`, `tp = 30 s`, `mpay = 10 kg`) and initial assumptions (`Isp = 250 s`, `ms = 25 kg`, `d = 0.20 m`, `Cd = 0.40`). Calls `run_phase1_case.m` for the baseline and 3 sensitivity cases (`-5% Isp` fixed-`mp`, `-5% Isp` fixed-`tp`, and `+10% ms`), prints analytical-vs.-RK4 verification errors (`< 1e-7 m`), exports `phase1_baseline_trajectory.csv`, and saves `velocity_altitude_vs_time.png` and `sensitivity_study.png`. |
| **`phase2_propellant_selection.m`** | Phase 2 driver (Ch. 5 & 7) | Evaluates all 4 candidate propellants (`LOX/RP-1`, `LOX/Ethanol`, `N2O4/MMH`, `90% H2O2/RP-1`) at `6.895 MPa` (Sutton Table 5-5 reference), `2.0 MPa` (nominal), and `2.5 MPa` (justified design point). Computes bulk density, density-`Isp`, an 8-criterion weighted decision matrix (+ performance-weighted sensitivity check), oxidizer/fuel flow rates, usable & residual masses, tank volumes with ullage (`10%` LOX, `7%` RP-1), `6061-T6` tank dimensions & hoop stress, and `30 MPa` He COPV sizing. Exports `phase2_trade_study.csv` and saves `phase2_propellant_trade_study.png` and `phase2_tank_sizing_layout.png`. |
| **`phase3_integration_and_sizing.m`** | Phase 3 driver (Ch. 3, 4, 7, 8) | Carries Phase 2's winning propellant (`LOX/RP-1`, `r = 2.25`, `Pc = 2.50 MPa`) into Chapter 3 nozzle sizing (`c*`, `CF`, `At`, `Ae`, `M2`, `v2`, `15°` conical divergence factor `λ = 0.983`, vacuum pressure thrust) and Chapter 8 chamber/injector sizing (`L* = 1.15 m`, `Dc`, `L_cyl`, `L_conv`, `L_div`, `304L` shell hoop stress, `24` unlike-doublets + `12` RP-1 film-cooling holes). Re-runs `integrate_vertical_rk4.m` with closed-loop mass (`m0 = 98.98 kg`, including `1.25 kg` residuals in `mf`) under both constant SL thrust and altitude-varying thrust `F(h)`. Exports `phase3_loop_closed_trajectory.csv` and saves `phase3_loop_closure_trajectory.png` and `phase3_thrust_chamber_cross_section.png`. |

### B. Reusable Helper Functions (Called Automatically by the Drivers)

| Function File | Signature | Purpose & Theory |
| :--- | :--- | :--- |
| **`atmosphere_ussa1976.m`** | `[P, rho] = atmosphere_ussa1976(h)` | Computes 1976 U.S. Standard Atmosphere ambient pressure `P` (`Pa`) and air density `rho` (`kg/m³`) at geometric altitude `h` (`m`) using exact piecewise geopotential layers from `0–86 km` and exponential decay above `86 km`. Used by `integrate_vertical_rk4.m` for both aerodynamic drag and altitude pressure thrust. |
| **`integrate_vertical_rk4.m`** | `traj = integrate_vertical_rk4(F_SL, mdot, m0, tp, Cd, Aref, include_drag, variable_g, dt, Pe, Ae, alt_thrust)` | 4th-order Runge–Kutta (`dt = 0.02 s`) solver for Sutton Ch. 4 vertical ascent $m \frac{du}{dt} = F(h) - D - m g(h)$ through exact burnout ($t = t_p$) and fractional-step ballistic coast to apogee ($u = 0$). Handles constant thrust (Phase 1) or altitude pressure thrust $F(h) = F_{\text{SL}} + (p_e - p_a(h))A_e$ (Phase 3), drag on/off, and constant $g_0$ or inverse-square $g(h)$. Returns full time histories, burnout index `bo_idx`, and Max-$Q$ stats. |
| **`run_phase1_case.m`** | `r = run_phase1_case(name, label_lines, F, Isp, tp, ms, mpay, Cd, Aref)` | Evaluates one vehicle configuration in Phase 1: computes Sutton's mass ratio (`MR = mf/m0`), ideal $\Delta u$, closed-form drag-free burnout velocity/altitude and coast apogee (constant $g_0$), and calls `integrate_vertical_rk4.m` for all four drag/gravity model combinations. |
| **`ideal_nozzle_cf.m`** | `[CF, eps] = ideal_nozzle_cf(k, Pc, Pe)` | Computes Sutton Ch. 3 ideal optimum-expansion thrust coefficient $C_F$ and nozzle expansion area ratio $\epsilon = A_e / A_t$ from specific heat ratio $k$, chamber pressure $P_c$, and exit pressure $P_e$. Shared by Phase 2 (scaling Table 5-5 data to `2.0` / `2.5 MPa`) and Phase 3 (sizing the actual nozzle). |

### C. Generated Data Tables (`.csv`) & Figures (`.png`)

| Phase | Files | Use in Report / Design Review |
| :--- | :--- | :--- |
| **Phase 1** | `phase1_baseline_trajectory.csv`, `velocity_altitude_vs_time.png`, `sensitivity_study.png` | Phase 1 performance budget memo plots, trajectory table checkpoints, and `-5% Isp` / `+10% ms` sensitivity chart. |
| **Phase 2** | `phase2_trade_study.csv`, `phase2_propellant_trade_study.png`, `phase2_tank_sizing_layout.png` | Phase 2 propellant comparison table, weighted decision matrix visual, and scaled LOX/RP-1 tank geometry & volume breakdown. |
| **Phase 3** | `phase3_loop_closed_trajectory.csv`, `phase3_thrust_chamber_cross_section.png`, `phase3_loop_closure_trajectory.png` | Phase 3 labeled thrust-chamber cross-section drawing, loop-closed apogee comparison chart, and final report / data sheet numbers. |

### D. Repository Configuration Files
- **`.gitattributes`** — Tells GitHub Linguist to classify all `.m` files as **MATLAB** (100% MATLAB repository).
- **`.gitignore`** — Keeps MATLAB autosave files (`*.asv`, `*.m~`) and OS junk out of version control.

---

## 4. How It All Comes Together for Each Project Deliverable

This project is designed as a **coupled loop** where choices in each phase propagate into the next (20/100 rubric points are dedicated specifically to *Integration and Consistency*):

### Phase 1 — Mission & Performance Budget (25 pts | Deliverable: Performance Budget Memo)
- **What the prompt requires:** Apply the ideal rocket equation, estimate gravity and drag losses with stated assumptions, compute burnout velocity/altitude and coast apogee (without drag and with a drag correction), compute propellant flow rate and mass, verify liftoff `T/W >= 5`, run a sensitivity study (`-5% Isp`, `+10% ms`), and plot velocity & altitude vs. time.
- **How our MATLAB code fulfills it:** Run `phase1_performance_budget.m`.
  - Assumes initial delivered `Isp = 250 s`, dry mass `ms = 25.0 kg`, payload `10.0 kg`, airframe diameter `d = 0.20 m` (`A = 0.0314 m²`), and `Cd = 0.40` → `mdot = 2.039 kg/s`, `mp = 61.18 kg`, `m0 = 96.18 kg <= 100 kg`, `T/W0 = 5.30 >= 5.0`.
  - Analytical drag-free apogee (`269.8 km`, verified to `< 1e-7 m` against RK4) drops to **`106.5 km`** (const `g0`) / **`108.3 km`** (var `g(h)`) with U.S. Standard Atmosphere 1976 drag—clearing the `100 km` Kármán line.
  - Sensitivity study tests both conventions of `-5% Isp` (`-16.4%` apogee when tank-limited vs. `-4.5%` when burn-time-limited) and `+10% ms` (`-7.1%` apogee with drag), showing all cases stay within `m0 <= 100 kg` and `T/W0 >= 5.0`.

### Phase 2 — Propellant Selection (25 pts | Deliverable: Trade Study Matrix & Tank Sizing Table)
- **What the prompt requires:** Compare at least 3 propellant combinations on `Isp`, bulk density, density-`Isp`, storability, toxicity, cryogenic handling, ignition, and cooling; justify mixture ratio (and why it differs from peak `Isp`); compute oxidizer/fuel flows, masses, and tank volumes with ullage; discuss Chapter 7 material compatibility and safety.
- **How our MATLAB code fulfills it:** Run `phase2_propellant_selection.m`.
  - Compares **all four** candidate pairs (`LOX/RP-1`, `LOX/Ethanol`, `N2O4/MMH`, `90% H2O2/RP-1`); **LOX / RP-1** wins (`3.93 / 5.00`, and `4.05 / 5.00` under a performance-heavy weight check).
  - Selects fuel-rich **`r = 2.25`** (vs. peak `2.60`) to drop combustion temperature by `~200 K` (`3670 → 3470 K`), protect the throat from oxidation, and add RP-1 flow for film cooling.
  - **Key cross-phase finding:** At nominal `Pc = 2.0 MPa`, delivered sea-level `Isp = 236.4 s` pushes loaded vehicle mass (`+2%` residuals) to `101.0 kg` (violating the `100 kg` limit). Justifying **`Pc = 2.50 MPa`** (inside the allowed `1.5–3.0 MPa` band) raises delivered sea-level `Isp` to `243.8 s`, bringing loaded liftoff mass down to **`99.00 kg <= 100 kg`** (`T/W0 = 5.15 >= 5.0`).
  - Sizes `6061-T6` aluminum integral tanks (`42.71 L` LOX w/ `10%` ullage, `26.11 L` RP-1 w/ `7%` ullage, `Do = 195 mm`, `SF_y = 2.20`) that fit cleanly inside Phase 1's `200 mm` aerodynamic OD (`+2.5 mm` LOX foam = `200 mm`).

### Phase 3 — Integration, Final Report & Design Review (50 pts total | Deliverables: Report, Data Sheet, Cross-Section, Risks, Presentation)
- **What the prompt requires:** Size the nozzle, combustion chamber, and injector (Ch. 3 & Ch. 8); **close the loop** back to Phase 1 and recompute apogee with updated `Isp`, `mdot`, and propellant mass; produce a single-page engine data sheet, labeled thrust-chamber cross-section, and top three design risks + mitigations.
- **How our MATLAB code fulfills it:** Run `phase3_integration_and_sizing.m`.
  - Sizes the exact Ch. 3 nozzle (`c*_del = 1702.2 m/s`, `CF_del,SL = 1.4050`, `At = 14.235 cm²`, `Dt = 42.57 mm`, `De = 87.96 mm`, `Ae/At = 4.269`, `M2 = 2.65`, `15°` cone `λ = 0.983`, `F_vac = 5.62 kN`) and Ch. 8 chamber/injector (`L* = 1.15 m`, `Dc = 85.15 mm`, total length `384.9 mm`, `10 mm` silica-phenolic ablative + graphite throat + `6%` RP-1 film cooling, `24` unlike-doublets + `12` film holes).
  - Closes the mass and trajectory loop (`m0 = 98.98 kg`, `mf = 36.25 kg` including `1.25 kg` residuals, `mdot = 2.091 kg/s`, `T/W0 = 5.151`):
    - **Constant sea-level thrust (`5.00 kN`, `Isp = 243.9 s`):** apogee w/ drag = **`101.9 km`** (`100.3 km` const `g0`).
    - **Altitude-compensated pressure thrust (`F(h) = F_SL + (p2 - p3(h))*A2`, `F_avg = 5.28 kN`, `Isp_avg = 257.5 s`):** apogee w/ drag = **`121.2 km`** (`+11.9%` above Phase 1's initial `108.3 km` estimate).

---

## 5. How to Modify Design Parameters (If Your Instructor Changes Requirements)

To test a new baseline requirement (e.g., different thrust, burn time, or chamber pressure):
1. Update the top input block in `phase1_performance_budget.m` (`F`, `tp0`, `mpay`, `Isp0`, `ms0`, `d_body`, `Cd`).
2. Update matching values in `phase2_propellant_selection.m` (`F`, `tp`, `Pc_25`, `ms_p1`, `mpay`) and `phase3_integration_and_sizing.m` (`F_SL`, `Pc`, `tp`, `r_OF`, `ms_dry`, `mpay`).
3. Run `run_all_phases` in MATLAB to regenerate every table, CSV, and figure automatically.

> **Academic Integrity Note:** Use the MATLAB outputs, tables, and plots as verified engineering data and figures for your team's report and slides; write all report prose in your own words and include an AI disclosure per course policy.
