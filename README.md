# Liquid Rocket Engine Motor Design Project

MATLAB scripts, reference tables, and plots for designing a pressure-fed, single-stage 5 kN liquid-propellant sounding rocket engine. Equations and propellant data are based on *Rocket Propulsion Elements* (10th Edition) by Sutton, Biblarz, and Morehart, along with the 1976 U.S. Standard Atmosphere.

## Final Design Summary

- **Propellants:** LOX / RP-1 (`O/F = 2.25`)
- **Chamber Pressure:** `2.50 MPa` (increased from `2.0 MPa` nominal to stay under the `100 kg` liftoff mass limit)
- **Thrust & Burn Time:** `5.00 kN` sea-level (`5.62 kN` vacuum), `30 s` constant burn
- **Specific Impulse:** `243.9 s` sea-level, `273.9 s` vacuum (`257.5 s` flight-averaged)
- **Nozzle & Chamber:** `42.6 mm` throat, `88.0 mm` exit (`Ae/At = 4.27`, `15°` cone), `85.1 mm` chamber ID, `L* = 1.15 m`, `384.9 mm` total length
- **Cooling:** `10 mm` silica-phenolic ablative liner, isostatic graphite throat insert, `6%` RP-1 film cooling, `3.0 mm` 304L stainless shell
- **Vehicle Mass & Apogee:** `98.98 kg` liftoff mass (`T/W = 5.15`), `101.9 km` apogee with constant sea-level thrust and drag (`121.2 km` with altitude pressure thrust)

## Repository Layout

```text
.
├── Phase_1/
│   ├── phase1.m                     # Performance budget, RK4 ascent, and sensitivity study
│   ├── Phase_1_Dependencies/        # USSA 1976 atmosphere, RK4 solver, case wrapper, atmosphere CSV
│   └── Phase_1_Outputs/             # Baseline trajectory CSV, velocity/altitude and sensitivity plots
├── Phase_2/
│   ├── phase_2.m                    # Propellant trade study, weighted matrix, and tank sizing
│   ├── material_comparison.m        # Tank alloy mass/strength/cost comparison (RP-1 & LOX)
│   ├── ideal_nozzle_cf.m            # Ideal thrust coefficient (CF) and area ratio (Ae/At)
│   ├── Phase_2_Dependencies/        # Sutton Tables 5-5 & 7-1 CSVs, alloy property CSV
│   └── Phase_2_Outputs/             # Trade study CSVs, propellant, tank, and material plots
├── Phase_3/
│   ├── phase_3.m                    # Nozzle/chamber/injector sizing and loop-closed apogee
│   ├── Phase_3_Dependencies/        # USSA 1976, RK4 solver, Ch. 8 reference CSV, atmosphere CSV
│   └── Phase_3_Outputs/             # Loop-closed trajectory CSV, cross-section and trajectory plots
└── run_all_phases.m                 # Runs Phases 1, 2, and 3 in sequence
```

## Running the Code

No extra MATLAB toolboxes are needed.

- To run an individual phase, open its folder in MATLAB (`Phase_1`, `Phase_2`, or `Phase_3`), add its `Dependencies` subfolder to the MATLAB path (right-click folder -> **Add to Path**), and run `phase1`, `phase_2`, `material_comparison`, or `phase_3`.
- Outputs (`.csv` tables and `.png` plots) are saved inside each phase's `Outputs` folder.

## Phase Breakdown

### Phase 1: Mission & Performance Budget (Ch. 4)
- `phase1.m` sets the initial baseline (`Isp = 250 s`, `ms = 25 kg`, `d = 0.20 m`, `Cd = 0.40`) and checks analytical drag-free results against the RK4 numerical solver (`integrate_vertical_rk4.m`).
- Runs the `-5% Isp` (both fixed propellant mass and fixed `30 s` burn) and `+10%` structural mass sensitivity cases.

### Phase 2: Propellant Selection & Tank Sizing (Ch. 5 & 7)
- `phase_2.m` compares LOX/RP-1, LOX/Ethanol, N2O4/MMH, and 90% H2O2/RP-1 using Sutton Tables 5-5 and 7-1 scaled to `2.0 MPa` and `2.5 MPa`.
- Sizes the `6061-T6` aluminum LOX (`42.7 L`, `10%` ullage) and RP-1 (`26.1 L`, `7%` ullage) tanks at `3.30 MPa` MEOP and estimates the regulated `30 MPa` helium COPV.
- `material_comparison.m` compares 6061-T6, 2219-T87, 7075-T6, 304L stainless, and Ti-6Al-4V on tank mass, yield strength, cost, and propellant compatibility.

### Phase 3: Engine Sizing & Loop Closure (Ch. 3 & 8)
- `phase_3.m` sizes the nozzle (`c*`, `CF`, `At`, `Ae`, `M2`, `v2`, conical divergence factor `lambda`), combustion chamber (`L*`, `Dc`, lengths, 304L shell stress), and 24-element unlike-doublet injector with 12 film-cooling holes.
- Feeds the final mass breakdown (`62.72 kg` usable propellant, `1.25 kg` trapped residuals, `25.0 kg` dry mass, `10.0 kg` payload) back into the RK4 trajectory solver to recompute apogee.

## References

- G. P. Sutton, O. Biblarz, and J. H. Morehart, *Rocket Propulsion Elements*, 10th ed., Wiley, ISBN 978-1-394-18721-8.
- NOAA, NASA, and USAF, *U.S. Standard Atmosphere, 1976* (NASA-TM-X-74335).
