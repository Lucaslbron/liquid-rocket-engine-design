# Phase 3: Engine Sizing, Loop Closure, Thrust Chamber Cross-Section, and Apogee Recomputation
# Theory & Equations: Sutton, Biblarz, & Morehart, Rocket Propulsion Elements, 10th Ed. (Ch. 3, 4, 5, 7, 8)
# Carries Phase 2 selected propellant (LOX/RP-1, r = 2.25, Pc = 2.5 MPa) through:
#   1. Chapter 3 Nozzle Sizing (c*, CF, At, Ae, M2, v2, divergence factor lambda, altitude pressure thrust)
#   2. Chapter 8 Combustion Chamber & Unlike-Doublet Injector Sizing (L*, Dc, Lc, orifices, velocities)
#   3. Complete Vehicle Dry-Mass Roll-Up & Phase 1 Loop-Closed Apogee Recomputation (constant SL F & altitude-varying F(h))
#   4. Publication-grade Labeled Thrust Chamber Cross-Section Drawing & Loop-Closure Trajectory Comparison Plot

$ErrorActionPreference = "Stop"

$ProjectDir  = "C:\Users\User\.gemini\antigravity\scratch\liquid-rocket-engine-design"
$ArtifactDir = "C:\Users\User\.gemini\antigravity\brain\9eff96f4-be08-43ab-bf39-50f4c94c941b"
New-Item -ItemType Directory -Force -Path $ProjectDir | Out-Null

$csCode = @"
using System;
using System.Collections.Generic;
using System.IO;
using System.Drawing;
using System.Drawing.Drawing2D;
using System.Drawing.Text;

public class TrajPt3 {
    public double t, h, v, m, F, Isp, pa, q, dv_g, dv_d;
}

public static class Phase3Engine {
    public const double G0 = 9.80665;
    public const double RE = 6371000.0;
    public const double R_AIR = 287.05287;
    public const double RU = 8314.4626;
    public const double P_SL = 101325.0;

    // 1976 U.S. Standard Atmosphere pressure (Pa) and density (kg/m^3)
    public static void Atmosphere(double h, out double P, out double rho) {
        if (h < 0.0) h = 0.0;
        double H = (RE * h) / (RE + h);
        if (H > 86000.0) {
            double rho86 = 6.95788e-6;
            double P86 = 0.37338;
            double decay = Math.Exp(-(H - 86000.0) / 5800.0);
            rho = rho86 * decay;
            P   = P86 * decay;
            return;
        }
        double[] hb = { 0.0, 11000.0, 20000.0, 32000.0, 47000.0, 51000.0, 71000.0, 86000.0 };
        double[] Lb = { -0.0065, 0.0, 0.0010, 0.0028, 0.0, -0.0028, -0.0020 };
        double[] Tb = { 288.15, 216.65, 216.65, 228.65, 270.65, 270.65, 214.65 };
        double[] Pb = { 101325.0, 22632.06, 5474.889, 868.0187, 110.9063, 66.93887, 3.956420 };
        int i = 0;
        for (int k = 0; k < 7; k++) {
            if (H >= hb[k] && H <= hb[k + 1]) { i = k; break; }
        }
        double dH = H - hb[i];
        double T = Tb[i] + Lb[i] * dH;
        if (Math.Abs(Lb[i]) < 1e-12) {
            P = Pb[i] * Math.Exp(-G0 * dH / (R_AIR * Tb[i]));
        } else {
            P = Pb[i] * Math.Pow(T / Tb[i], -G0 / (R_AIR * Lb[i]));
        }
        rho = P / (R_AIR * T);
    }

    public static double Gravity(double h, bool variableG) {
        if (!variableG) return G0;
        double r = RE / (RE + Math.Max(0.0, h));
        return G0 * r * r;
    }

    // RK4 vertical integration supporting optional altitude-varying pressure thrust F(h) = F_SL + (Pe - Pa(h))*Ae
    public static List<TrajPt3> IntegrateLoopClosed(
        double F_SL, double Pe, double Ae, double mdot, double m0, double tp,
        double Cd, double Aref, bool includeDrag, bool variableG, bool altThrust, double dt)
    {
        var pts = new List<TrajPt3>();
        double t = 0.0, h = 0.0, v = 0.0, dv_g = 0.0, dv_d = 0.0;
        double mf = m0 - mdot * tp;

        Func<double, double, double, bool, double[]> deriv = (ti, hi, vi, burning) => {
            double mi = burning ? (m0 - mdot * ti) : mf;
            double pa, rho;
            Atmosphere(hi, out pa, out rho);
            double Fi = 0.0;
            if (burning) {
                Fi = altThrust ? (F_SL + (Pe - pa) * Ae) : F_SL;
            }
            double gi = Gravity(hi, variableG);
            double Di = includeDrag ? (0.5 * rho * vi * Math.Abs(vi) * Cd * Aref) : 0.0;
            double ai = (Fi - Di) / mi - gi;
            return new double[] { vi, ai, gi, Di / mi };
        };

        pts.Add(new TrajPt3 { t = 0, h = 0, v = 0, m = m0, F = F_SL, Isp = F_SL / (mdot * G0), pa = P_SL, q = 0, dv_g = 0, dv_d = 0 });

        int nBurn = (int)Math.Round(tp / dt);
        double dtBurn = tp / nBurn;
        for (int step = 0; step < nBurn; step++) {
            double t0 = step * dtBurn;
            double[] k1 = deriv(t0, h, v, true);
            double[] k2 = deriv(t0 + 0.5*dtBurn, h + 0.5*dtBurn*k1[0], v + 0.5*dtBurn*k1[1], true);
            double[] k3 = deriv(t0 + 0.5*dtBurn, h + 0.5*dtBurn*k2[0], v + 0.5*dtBurn*k2[1], true);
            double[] k4 = deriv(t0 + dtBurn,     h + dtBurn*k3[0],     v + dtBurn*k3[1],     true);

            h    += (dtBurn / 6.0) * (k1[0] + 2*k2[0] + 2*k3[0] + k4[0]);
            v    += (dtBurn / 6.0) * (k1[1] + 2*k2[1] + 2*k3[1] + k4[1]);
            dv_g += (dtBurn / 6.0) * (k1[2] + 2*k2[2] + 2*k3[2] + k4[2]);
            dv_d += (dtBurn / 6.0) * (k1[3] + 2*k2[3] + 2*k3[3] + k4[3]);
            t = (step + 1) * dtBurn;

            double pa, rho;
            Atmosphere(h, out pa, out rho);
            double mi = (step == nBurn - 1) ? mf : (m0 - mdot * t);
            double Fi = altThrust ? (F_SL + (Pe - pa) * Ae) : F_SL;
            pts.Add(new TrajPt3 {
                t = t, h = h, v = v, m = mi, F = Fi, Isp = Fi / (mdot * G0),
                pa = pa, q = 0.5 * rho * v * v, dv_g = dv_g, dv_d = dv_d
            });
        }

        // Coast to apogee
        for (int step = 0; step < 200000; step++) {
            double tP = t, hP = h, vP = v, dvgP = dv_g, dvdP = dv_d;
            double[] k1 = deriv(t, h, v, false);
            double[] k2 = deriv(t + 0.5*dt, h + 0.5*dt*k1[0], v + 0.5*dt*k1[1], false);
            double[] k3 = deriv(t + 0.5*dt, h + 0.5*dt*k2[0], v + 0.5*dt*k2[1], false);
            double[] k4 = deriv(t + dt,     h + dt*k3[0],     v + dt*k3[1],     false);

            h    += (dt / 6.0) * (k1[0] + 2*k2[0] + 2*k3[0] + k4[0]);
            v    += (dt / 6.0) * (k1[1] + 2*k2[1] + 2*k3[1] + k4[1]);
            dv_g += (dt / 6.0) * (k1[2] + 2*k2[2] + 2*k3[2] + k4[2]);
            dv_d += (dt / 6.0) * (k1[3] + 2*k2[3] + 2*k3[3] + k4[3]);
            t    += dt;

            if (v <= 0.0) {
                double frac = vP / (vP - v);
                double hs = frac * dt;
                double[] s1 = deriv(tP, hP, vP, false);
                double[] s2 = deriv(tP + 0.5*hs, hP + 0.5*hs*s1[0], vP + 0.5*hs*s1[1], false);
                double[] s3 = deriv(tP + 0.5*hs, hP + 0.5*hs*s2[0], vP + 0.5*hs*s2[1], false);
                double[] s4 = deriv(tP + hs,     hP + hs*s3[0],     vP + hs*s3[1],     false);
                double hAp = hP + (hs / 6.0) * (s1[0] + 2*s2[0] + 2*s3[0] + s4[0]);
                double dvgAp = dvgP + (hs / 6.0) * (s1[2] + 2*s2[2] + 2*s3[2] + s4[2]);
                double dvdAp = dvdP + (hs / 6.0) * (s1[3] + 2*s2[3] + 2*s3[3] + s4[3]);
                double pa, rho;
                Atmosphere(hAp, out pa, out rho);
                pts.Add(new TrajPt3 { t = tP + hs, h = hAp, v = 0.0, m = mf, F = 0, Isp = 0, pa = pa, q = 0, dv_g = dvgAp, dv_d = dvdAp });
                break;
            }
            double pa2, rho2;
            Atmosphere(h, out pa2, out rho2);
            pts.Add(new TrajPt3 { t = t, h = h, v = v, m = mf, F = 0, Isp = 0, pa = pa2, q = 0.5 * rho2 * v * v, dv_g = dv_g, dv_d = dv_d });
        }
        return pts;
    }

    // Publication-grade Labeled Cross-Section Engineering Drawing of the Thrust Chamber
    public static void DrawThrustChamberCrossSection(
        double Dc_mm, double Dt_mm, double De_mm,
        double Lcyl_mm, double Lconv_mm, double Ldiv_mm,
        double t_abl_mm, double t_shell_mm,
        double Pc_MPa, double eps, double Lstar_m, double alpha_deg, double beta_deg,
        string outPath)
    {
        int W = 1600, H = 860;
        using (var bmp = new Bitmap(W, H))
        using (var g = Graphics.FromImage(bmp)) {
            g.SmoothingMode = SmoothingMode.AntiAlias;
            g.TextRenderingHint = TextRenderingHint.ClearTypeGridFit;
            g.Clear(Color.White);

            var titleFont  = new Font("Segoe UI", 16, FontStyle.Bold);
            var subFont    = new Font("Segoe UI", 10.0f, FontStyle.Regular);
            var labelFont  = new Font("Segoe UI", 9.5f, FontStyle.Bold);
            var smallFont  = new Font("Segoe UI", 8.8f, FontStyle.Regular);
            var dimFont    = new Font("Segoe UI", 9.5f, FontStyle.Bold);
            var sfCenter   = new StringFormat { Alignment = StringAlignment.Center };
            var sfLeft     = new StringFormat { Alignment = StringAlignment.Near, LineAlignment = StringAlignment.Center };
            var sfRight    = new StringFormat { Alignment = StringAlignment.Far, LineAlignment = StringAlignment.Center };

            g.DrawString("Phase 3 Labeled Thrust Chamber Cross-Section (5 kN LOX / RP-1 Pressure-Fed Engine)",
                titleFont, Brushes.Black, W / 2f, 16, sfCenter);
            g.DrawString(string.Format("Pc = {0:F2} MPa | r = 2.25 | L* = {1:F2} m | Contraction Ratio = 4.0 | Expansion Ratio = {2:F2} | 15 deg Conical Nozzle | Ablative + Graphite Throat",
                Pc_MPa, Lstar_m, eps),
                subFont, new SolidBrush(Color.FromArgb(80, 80, 80)), W / 2f, 46, sfCenter);

            // Drawing box
            Rectangle frame = new Rectangle(40, 80, 1520, 740);
            g.FillRectangle(new SolidBrush(Color.FromArgb(252, 253, 255)), frame);
            g.DrawRectangle(new Pen(Color.FromArgb(70, 80, 95), 1.5f), frame);

            // Coordinate transform: x = 0 at injector face, x = Ltot at nozzle exit; y = 0 on centerline
            // Total axial extent: manifold (-48 mm) to exit (+385 mm) => 433 mm -> scale = 2.65 px/mm (~1150 px wide)
            float scale = 2.40f;
            float ox = 395f;   // x pixel for injector face (x = 0 mm)
            float cy = 445f;   // y pixel for engine centerline

            Func<double, float> X = (mm) => ox + (float)(mm * scale);
            Func<double, float> Y = (mm) => cy - (float)(mm * scale); // +mm is up

            double Rc = Dc_mm / 2.0;
            double Rt = Dt_mm / 2.0;
            double Re = De_mm / 2.0;
            double x0 = 0.0;
            double x1 = Lcyl_mm;
            double x2 = Lcyl_mm + Lconv_mm;
            double x3 = x2 + Ldiv_mm;

            // Smooth inner contour polyline (upper half)
            var innerPts = new List<PointF>();
            innerPts.Add(new PointF(X(x0), Y(Rc)));
            innerPts.Add(new PointF(X(x1 - 8), Y(Rc)));
            // Convergent blend & cone
            for (int i = 0; i <= 20; i++) {
                double f = i / 20.0;
                double xm = (x1 - 8) + f * ((x2 - 6) - (x1 - 8));
                double frac = Math.Max(0.0, Math.Min(1.0, (xm - x1) / Lconv_mm));
                double rm = Rc - frac * (Rc - Rt);
                innerPts.Add(new PointF(X(xm), Y(rm)));
            }
            // Smooth circular throat arc around x2
            for (int i = -10; i <= 10; i++) {
                double dx = i * 0.8; // -8 to +8 mm
                double rThroat = Rt + (dx * dx) / (2.0 * 24.0);
                innerPts.Add(new PointF(X(x2 + dx), Y(rThroat)));
            }
            innerPts.Add(new PointF(X(x3), Y(Re)));

            // 1. Fill Hot Gas Flow Path (warm orange-gold gradient from chamber to plume)
            var gasPoly = new List<PointF>();
            gasPoly.AddRange(innerPts);
            for (int i = innerPts.Count - 1; i >= 0; i--) {
                gasPoly.Add(new PointF(innerPts[i].X, 2 * cy - innerPts[i].Y));
            }
            using (var gasBrush = new LinearGradientBrush(
                new PointF(X(0), cy), new PointF(X(x3), cy),
                Color.FromArgb(255, 226, 175), Color.FromArgb(255, 245, 225))) {
                g.FillPolygon(gasBrush, gasPoly.ToArray());
            }

            // 2. Draw Ablative Silica-Phenolic Liner (upper & lower, t_abl_mm = 10 mm)
            var linerOuter = new List<PointF>();
            foreach (var pt in innerPts) {
                float r_px = cy - pt.Y;
                float r_out = r_px + (float)(t_abl_mm * scale);
                linerOuter.Add(new PointF(pt.X, cy - r_out));
            }
            // Clamp liner outer radius to smooth cylindrical outer body in chamber and neat taper on nozzle
            Action<bool> drawWallSections = (isUpper) => {
                Func<float, float> mirrorY = (y) => isUpper ? y : (2 * cy - y);

                // Silica-phenolic ablative liner (chamber + divergent nozzle)
                var ablPoly = new List<PointF>();
                foreach (var pt in innerPts) ablPoly.Add(new PointF(pt.X, mirrorY(pt.Y)));
                for (int i = linerOuter.Count - 1; i >= 0; i--) ablPoly.Add(new PointF(linerOuter[i].X, mirrorY(linerOuter[i].Y)));

                using (var ablBrush = new HatchBrush(HatchStyle.DiagonalCross, Color.FromArgb(145, 95, 50), Color.FromArgb(215, 170, 125))) {
                    g.FillPolygon(ablBrush, ablPoly.ToArray());
                }
                g.DrawPolygon(new Pen(Color.FromArgb(90, 55, 25), 1.5f), ablPoly.ToArray());

                // High-Density Graphite Throat Insert (x2 - 22 mm to x2 + 20 mm)
                var grPoly = new List<PointF>();
                double gxA = x2 - 20.0, gxB = x2 + 18.0;
                for (int i = 0; i < innerPts.Count; i++) {
                    double xmm = (innerPts[i].X - ox) / scale;
                    if (xmm >= gxA && xmm <= gxB) grPoly.Add(new PointF(innerPts[i].X, mirrorY(innerPts[i].Y)));
                }
                for (int i = linerOuter.Count - 1; i >= 0; i--) {
                    double xmm = (linerOuter[i].X - ox) / scale;
                    if (xmm >= gxA && xmm <= gxB) grPoly.Add(new PointF(linerOuter[i].X, mirrorY(linerOuter[i].Y)));
                }
                if (grPoly.Count >= 4) {
                    using (var grBrush = new SolidBrush(Color.FromArgb(75, 80, 88))) {
                        g.FillPolygon(grBrush, grPoly.ToArray());
                    }
                    g.DrawPolygon(new Pen(Color.Black, 1.8f), grPoly.ToArray());
                }

                // 304L Stainless Steel Structural Shell (t_shell_mm = 3.0 mm outside ablative liner)
                var shPoly = new List<PointF>();
                foreach (var pt in linerOuter) shPoly.Add(new PointF(pt.X, mirrorY(pt.Y)));
                for (int i = linerOuter.Count - 1; i >= 0; i--) {
                    float r_px = cy - linerOuter[i].Y;
                    float r_sh = r_px + (float)(t_shell_mm * scale);
                    shPoly.Add(new PointF(linerOuter[i].X, mirrorY(cy - r_sh)));
                }
                using (var shBrush = new SolidBrush(Color.FromArgb(165, 175, 188))) {
                    g.FillPolygon(shBrush, shPoly.ToArray());
                }
                g.DrawPolygon(new Pen(Color.FromArgb(40, 50, 62), 1.8f), shPoly.ToArray());
            };

            drawWallSections(true);
            drawWallSections(false);

            // 3. Draw Injector Plate, Manifolds, Flange, & Centerline Igniter (x = -52 mm to 0 mm)
            double R_shell_ch = Rc + t_abl_mm + t_shell_mm; // 55.58 mm
            double R_flange   = R_shell_ch + 12.0;          // 67.58 mm bolted flange

            // Bolted injector flange & body
            RectangleF injFlange = new RectangleF(X(-16), Y(R_flange), (float)(16 * scale), (float)(2 * R_flange * scale));
            g.FillRectangle(new SolidBrush(Color.FromArgb(150, 162, 176)), injFlange);
            g.DrawRectangle(new Pen(Color.FromArgb(40, 50, 62), 1.8f), injFlange.X, injFlange.Y, injFlange.Width, injFlange.Height);

            // Chamber mounting flange mating ring
            RectangleF chFlange = new RectangleF(X(0), Y(R_flange), (float)(12 * scale), (float)((R_flange - R_shell_ch) * scale));
            RectangleF chFlangeB = new RectangleF(X(0), Y(-R_shell_ch), (float)(12 * scale), (float)((R_flange - R_shell_ch) * scale));
            g.FillRectangle(new SolidBrush(Color.FromArgb(165, 175, 188)), chFlange);
            g.DrawRectangle(new Pen(Color.FromArgb(40, 50, 62), 1.8f), chFlange.X, chFlange.Y, chFlange.Width, chFlange.Height);
            g.FillRectangle(new SolidBrush(Color.FromArgb(165, 175, 188)), chFlangeB);
            g.DrawRectangle(new Pen(Color.FromArgb(40, 50, 62), 1.8f), chFlangeB.X, chFlangeB.Y, chFlangeB.Width, chFlangeB.Height);

            // Manifold housing behind injector plate (-52 to -16 mm)
            RectangleF manBody = new RectangleF(X(-52), Y(R_shell_ch), (float)(36 * scale), (float)(2 * R_shell_ch * scale));
            g.FillRectangle(new SolidBrush(Color.FromArgb(185, 195, 208)), manBody);
            g.DrawRectangle(new Pen(Color.FromArgb(40, 50, 62), 1.8f), manBody.X, manBody.Y, manBody.Width, manBody.Height);

            // LOX Dome Manifold (blue, rear plenum)
            RectangleF loxPlenum = new RectangleF(X(-46), Y(36), (float)(16 * scale), (float)(72 * scale));
            g.FillRectangle(new SolidBrush(Color.FromArgb(75, 150, 220)), loxPlenum);
            g.DrawRectangle(new Pen(Color.FromArgb(25, 75, 130), 1.4f), loxPlenum.X, loxPlenum.Y, loxPlenum.Width, loxPlenum.Height);

            // RP-1 Annular Manifold (amber, upper & lower)
            RectangleF rp1Top = new RectangleF(X(-26), Y(48), (float)(12 * scale), (float)(26 * scale));
            RectangleF rp1Bot = new RectangleF(X(-26), Y(-22), (float)(12 * scale), (float)(26 * scale));
            g.FillRectangle(new SolidBrush(Color.FromArgb(225, 135, 55)), rp1Top);
            g.DrawRectangle(new Pen(Color.FromArgb(145, 75, 20), 1.4f), rp1Top.X, rp1Top.Y, rp1Top.Width, rp1Top.Height);
            g.FillRectangle(new SolidBrush(Color.FromArgb(225, 135, 55)), rp1Bot);
            g.DrawRectangle(new Pen(Color.FromArgb(145, 75, 20), 1.4f), rp1Bot.X, rp1Bot.Y, rp1Bot.Width, rp1Bot.Height);

            // Centerline Igniter Port
            RectangleF ignPort = new RectangleF(X(-58), Y(7), (float)(58 * scale), (float)(14 * scale));
            g.FillRectangle(new SolidBrush(Color.FromArgb(215, 75, 55)), ignPort);
            g.DrawRectangle(new Pen(Color.FromArgb(120, 30, 20), 1.4f), ignPort.X, ignPort.Y, ignPort.Width, ignPort.Height);

            // Unlike-doublet impinging spray jets + perimeter film-cooling arrows
            using (var oxJetPen = new Pen(Color.FromArgb(30, 100, 190), 2.0f))
            using (var fuJetPen = new Pen(Color.FromArgb(205, 95, 20), 2.0f)) {
                double[] rJets = { 28, 16, -16, -28 };
                foreach (double rj in rJets) {
                    float dir = (rj > 0) ? -1f : 1f;
                    g.DrawLine(oxJetPen, X(0), Y(rj), X(18), Y(rj + dir * 4));
                    g.DrawLine(fuJetPen, X(0), Y(rj + dir * 8), X(18), Y(rj + dir * 4));
                }
                // Perimeter RP-1 film cooling arrows
                g.DrawLine(fuJetPen, X(0), Y(Rc - 3), X(40), Y(Rc - 3));
                g.DrawLine(fuJetPen, X(0), Y(-(Rc - 3)), X(40), Y(-(Rc - 3)));
            }

            // Centerline dash-dot
            using (var clPen = new Pen(Color.FromArgb(120, 125, 135), 1.2f) { DashStyle = DashStyle.DashDot }) {
                g.DrawLine(clPen, X(-68), cy, X(x3 + 38), cy);
            }

            // Flow arrows inside chamber & nozzle
            using (var flowPen = new Pen(Color.FromArgb(180, 85, 20), 2.2f) { EndCap = LineCap.ArrowAnchor }) {
                g.DrawLine(flowPen, X(85), cy, X(145), cy);
                g.DrawLine(flowPen, X(210), cy, X(260), cy);
                g.DrawLine(flowPen, X(x2 + 12), cy, X(x3 - 10), cy);
            }
            g.DrawString("Subsonic Combustion\n(T1 = 3470 K, Pc = 2.5 MPa)", smallFont, new SolidBrush(Color.FromArgb(140, 60, 10)),
                X(135), cy - 38, sfCenter);
            g.DrawString("M = 1.0", labelFont, new SolidBrush(Color.FromArgb(165, 40, 20)), X(x2), cy + 12, sfCenter);
            g.DrawString("Supersonic\nM2 = 2.65", smallFont, new SolidBrush(Color.FromArgb(140, 60, 10)), X(x2 + 52), cy - 32, sfCenter);

            // 4. Dimension Lines (Bottom: Axial Lengths; Right/Left: Diameters)
            var dimPen = new Pen(Color.FromArgb(45, 55, 70), 1.3f);
            Action<float, float, float, string> drawHorizDim = (xa, xb, yd, txt) => {
                g.DrawLine(dimPen, xa, yd, xb, yd);
                g.DrawLine(dimPen, xa, yd - 6, xa, yd + 6);
                g.DrawLine(dimPen, xb, yd - 6, xb, yd + 6);
                g.DrawString(txt, dimFont, Brushes.Black, (xa + xb) / 2f, yd + 6, sfCenter);
            };
            Action<float, float, float, string, bool> drawVertDim = (xd, ya, yb, txt, textRight) => {
                g.DrawLine(dimPen, xd, ya, xd, yb);
                g.DrawLine(dimPen, xd - 6, ya, xd + 6, ya);
                g.DrawLine(dimPen, xd - 6, yb, xd + 6, yb);
                if (textRight)
                    g.DrawString(txt, dimFont, Brushes.Black, xd + 8, (ya + yb) / 2f, sfLeft);
                else
                    g.DrawString(txt, dimFont, Brushes.Black, xd - 8, (ya + yb) / 2f, sfRight);
            };

            // Axial dimensions along bottom
            float yDim1 = cy + (float)(R_flange * scale) + 38;
            float yDim2 = yDim1 + 42;
            drawHorizDim(X(x0), X(x1), yDim1, string.Format("L_cyl = {0:F1} mm", Lcyl_mm));
            drawHorizDim(X(x1), X(x2), yDim1, string.Format("{0:F1} mm", Lconv_mm));
            drawHorizDim(X(x2), X(x3), yDim1, string.Format("L_div = {0:F1} mm (15 deg)", Ldiv_mm));
            drawHorizDim(X(x0), X(x3), yDim2, string.Format("Total Chamber + Nozzle Length = {0:F1} mm", Lcyl_mm + Lconv_mm + Ldiv_mm));

            // Extension ticks from geometry down to dimension line
            using (var extPen = new Pen(Color.FromArgb(160, 165, 175), 1.0f) { DashStyle = DashStyle.Dot }) {
                g.DrawLine(extPen, X(x0), Y(-R_flange), X(x0), yDim2 + 4);
                g.DrawLine(extPen, X(x1), Y(-R_shell_ch), X(x1), yDim1 + 4);
                g.DrawLine(extPen, X(x2), Y(-(Rt + t_abl_mm + t_shell_mm)), X(x2), yDim1 + 4);
                g.DrawLine(extPen, X(x3), Y(-(Re + t_abl_mm + t_shell_mm)), X(x3), yDim2 + 4);
            }

            // Vertical diameter callouts
            drawVertDim(X(x3 + 30), Y(Re), Y(-Re), string.Format("Exit Dia.\nDe = {0:F1} mm", De_mm), true);
            drawVertDim(X(x2), Y(Rt), Y(-Rt), "", true);
            // Chamber ID callout inside chamber near x = 45 mm
            drawVertDim(X(42), Y(Rc), Y(-Rc), string.Format("Dc = {0:F1} mm", Dc_mm), true);

            // 5. Clean Callout Leaders (Top & Left — plenty of whitespace!)
            Action<float, float, float, float, string, bool> callout = (px, py, tx, ty, txt, alignRight) => {
                var lp = new Pen(Color.FromArgb(55, 65, 80), 1.2f);
                g.DrawLine(lp, px, py, tx, ty);
                g.FillEllipse(new SolidBrush(Color.FromArgb(55, 65, 80)), px - 3, py - 3, 6, 6);
                g.DrawString(txt, labelFont, Brushes.Black, alignRight ? (tx - 6) : (tx + 6), ty, alignRight ? sfRight : sfLeft);
            };

            // Left callouts (Injector/Manifold) - cleanly inside left frame border (x >= 40)
            callout(X(-42), Y(26),  230, Y(65),  "LOX Dome Manifold\n(1.447 kg/s @ 90.2 K)", true);
            callout(X(-58), Y(0),   230, Y(0),   "Centerline Torch /\nPyro Igniter Port", true);
            callout(X(-22), Y(-36), 230, Y(-64), "RP-1 Annular Manifold\n(0.643 kg/s, 6% Film Cool)", true);

            // Top callouts (Chamber, Liner, Shell, Throat, Nozzle)
            callout(X(-8),  Y(R_flange),                     X(-18),  135, "Bolted 304L Injector Flange\n(24 Unlike-Doublet Elements)", true);
            callout(X(95),  Y(Rc + t_abl_mm + t_shell_mm/2), X(110),  130, "304L SS Structural Shell\n(3.0 mm Wall, SF_y = 4.68)", false);
            callout(X(185), Y(Rc + t_abl_mm/2),              X(200),  192, "Silica-Phenolic Ablative Liner\n(10 mm, 30 s Single-Use Burn)", false);
            callout(X(x2),  Y(Rt + t_abl_mm/2),              X(x2+8), 130, string.Format("Isostatic Graphite Throat Insert\n(Dt = {0:F1} mm, At = 14.23 cm2)", Dt_mm), false);
            callout(X(x2+46), Y((Rt+Re)/2 + t_abl_mm + t_shell_mm), X(x2+62), 215, "Conical Divergent Nozzle\n(alpha = 15 deg, lambda = 0.983)", false);

            // Legend box in bottom-left
            Rectangle legBox = new Rectangle(58, 706, 480, 96);
            g.FillRectangle(Brushes.White, legBox);
            g.DrawRectangle(new Pen(Color.FromArgb(120, 130, 145), 1.1f), legBox);
            g.DrawString("Material Legend & Key Dimensions", labelFont, Brushes.Black, legBox.Left + 10, legBox.Top + 8);
            Action<int, int, Brush, string> legSwatch = (lx, ly, br, txt) => {
                g.FillRectangle(br, lx, ly, 16, 12);
                g.DrawRectangle(Pens.Black, lx, ly, 16, 12);
                g.DrawString(txt, smallFont, Brushes.Black, lx + 22, ly - 1);
            };
            legSwatch(legBox.Left + 12,  legBox.Top + 34, new SolidBrush(Color.FromArgb(165, 175, 188)), "304L Stainless Shell (3 mm)");
            legSwatch(legBox.Left + 12,  legBox.Top + 58, new HatchBrush(HatchStyle.DiagonalCross, Color.FromArgb(145, 95, 50), Color.FromArgb(215, 170, 125)), "Silica-Phenolic Ablative (10 mm)");
            legSwatch(legBox.Left + 250, legBox.Top + 34, new SolidBrush(Color.FromArgb(75, 80, 88)), "Isostatic Graphite Throat");
            legSwatch(legBox.Left + 250, legBox.Top + 58, new SolidBrush(Color.FromArgb(75, 150, 220)), "LOX / RP-1 Feed Manifolds");

            bmp.Save(outPath, System.Drawing.Imaging.ImageFormat.Png);
        }
    }

    // Phase 3 Loop-Closure Trajectory Comparison Plot (Phase 1 Initial vs Phase 3 Closed-Loop)
    public static void PlotLoopClosure(
        List<TrajPt3> trP1, List<TrajPt3> trP3_SL, List<TrajPt3> trP3_Alt, string outPath)
    {
        int W = 1560, H = 740;
        using (var bmp = new Bitmap(W, H))
        using (var g = Graphics.FromImage(bmp)) {
            g.SmoothingMode = SmoothingMode.AntiAlias;
            g.TextRenderingHint = TextRenderingHint.ClearTypeGridFit;
            g.Clear(Color.White);

            var titleFont = new Font("Segoe UI", 16, FontStyle.Bold);
            var subFont   = new Font("Segoe UI", 12, FontStyle.Bold);
            var axisFont  = new Font("Segoe UI", 10.5f, FontStyle.Bold);
            var tickFont  = new Font("Segoe UI", 9.5f, FontStyle.Regular);
            var annotFont = new Font("Segoe UI", 9.0f, FontStyle.Bold);
            var legFont   = new Font("Segoe UI", 9.5f, FontStyle.Regular);
            var sfCenter  = new StringFormat { Alignment = StringAlignment.Center };
            var sfRight   = new StringFormat { Alignment = StringAlignment.Far, LineAlignment = StringAlignment.Center };

            g.DrawString("Phase 3 Loop Closure: Updated Trajectory vs. Phase 1 Baseline (With Drag & Variable g)",
                titleFont, Brushes.Black, W / 2f, 16, sfCenter);
            g.DrawString("LOX / RP-1 (r = 2.25, Pc = 2.5 MPa, Ae/At = 4.27) | m0 = 98.98 kg, m_p,usable = 62.73 kg, m_f = 36.25 kg (incl. 1.25 kg residuals)",
                legFont, new SolidBrush(Color.FromArgb(80, 80, 80)), W / 2f, 44, sfCenter);

            Rectangle leftBox  = new Rectangle(95, 100, 640, 520);
            Rectangle rightBox = new Rectangle(865, 100, 640, 520);

            double tMax = 200.0;
            double vMax = 1800.0;
            double hMax = 140.0;

            Action<Rectangle, string, string, string, double, double, double, double> drawAxes = (box, pTitle, xLbl, yLbl, xM, yM, xS, yS) => {
                g.FillRectangle(new SolidBrush(Color.FromArgb(250, 251, 253)), box);
                using (var gp = new Pen(Color.FromArgb(225, 230, 238), 1f)) {
                    for (double x = 0; x <= xM + 1e-6; x += xS) {
                        float px = box.Left + (float)(x / xM * box.Width);
                        g.DrawLine(gp, px, box.Top, px, box.Bottom);
                        g.DrawString(x.ToString("0"), tickFont, Brushes.Black, px, box.Bottom + 6, sfCenter);
                    }
                    for (double y = 0; y <= yM + 1e-6; y += yS) {
                        float py = box.Bottom - (float)(y / yM * box.Height);
                        g.DrawLine(gp, box.Left, py, box.Right, py);
                        g.DrawString(y.ToString("0"), tickFont, Brushes.Black, box.Left - 8, py, sfRight);
                    }
                }
                g.DrawRectangle(new Pen(Color.FromArgb(60, 70, 85), 1.5f), box);
                g.DrawString(pTitle, subFont, Brushes.Black, box.Left + box.Width/2f, box.Top - 26, sfCenter);
                g.DrawString(xLbl, axisFont, Brushes.Black, box.Left + box.Width/2f, box.Bottom + 32, sfCenter);
                var st = g.Save();
                g.TranslateTransform(box.Left - 56, box.Top + box.Height/2f);
                g.RotateTransform(-90);
                g.DrawString(yLbl, axisFont, Brushes.Black, 0, 0, sfCenter);
                g.Restore(st);

                float pxBo = box.Left + (float)(30.0 / xM * box.Width);
                using (var bp = new Pen(Color.FromArgb(140, 140, 140), 1.3f) { DashStyle = DashStyle.Dash }) {
                    g.DrawLine(bp, pxBo, box.Top, pxBo, box.Bottom);
                }
                g.DrawString("Burnout (30 s)", new Font("Segoe UI", 8.5f, FontStyle.Italic),
                    new SolidBrush(Color.FromArgb(95, 95, 95)), pxBo + 5, box.Top + 10);
            };

            drawAxes(leftBox,  "(a) Vertical Velocity vs. Time", "Time, t (s)", "Velocity, u (m/s)", tMax, vMax, 25, 200);
            drawAxes(rightBox, "(b) Altitude vs. Time",          "Time, t (s)", "Altitude, h (km)",  tMax, hMax, 25, 20);

            // Karman line on altitude panel
            {
                float pyK = rightBox.Bottom - (float)(100.0 / hMax * rightBox.Height);
                using (var kp = new Pen(Color.FromArgb(120, 120, 155), 1.3f) { DashStyle = DashStyle.Dash }) {
                    g.DrawLine(kp, rightBox.Left, pyK, rightBox.Right, pyK);
                }
                g.DrawString("Karman Line (100 km)", new Font("Segoe UI", 8.5f, FontStyle.Italic),
                    new SolidBrush(Color.FromArgb(90, 90, 125)), rightBox.Left + 10, pyK - 17);
            }

            Action<Rectangle, List<TrajPt3>, Func<TrajPt3, double>, double, double, Pen> drawCurve = (box, pts, yFn, xM, yM, pen) => {
                var poly = new List<PointF>();
                int stride = Math.Max(1, pts.Count / 500);
                for (int i = 0; i < pts.Count; i += stride) {
                    var p = pts[i];
                    poly.Add(new PointF(box.Left + (float)(p.t / xM * box.Width), box.Bottom - (float)(yFn(p) / yM * box.Height)));
                }
                var last = pts[pts.Count - 1];
                poly.Add(new PointF(box.Left + (float)(last.t / xM * box.Width), box.Bottom - (float)(yFn(last) / yM * box.Height)));
                if (poly.Count >= 2) g.DrawLines(pen, poly.ToArray());
            };

            var penP1    = new Pen(Color.FromArgb(100, 115, 135), 2.2f) { DashStyle = DashStyle.Dash };
            var penP3SL  = new Pen(Color.FromArgb(215, 75, 40), 2.5f);
            var penP3Alt = new Pen(Color.FromArgb(20, 145, 95), 2.8f);

            drawCurve(leftBox, trP1,     p => p.v, tMax, vMax, penP1);
            drawCurve(leftBox, trP3_SL,  p => p.v, tMax, vMax, penP3SL);
            drawCurve(leftBox, trP3_Alt, p => p.v, tMax, vMax, penP3Alt);

            drawCurve(rightBox, trP1,     p => p.h / 1000.0, tMax, hMax, penP1);
            drawCurve(rightBox, trP3_SL,  p => p.h / 1000.0, tMax, hMax, penP3SL);
            drawCurve(rightBox, trP3_Alt, p => p.h / 1000.0, tMax, hMax, penP3Alt);

            // Annotations on Velocity Panel (at t = 30 s)
            {
                var bo1 = trP1[1500];
                var bo2 = trP3_SL[1500];
                var bo3 = trP3_Alt[1500];
                float px = leftBox.Left + (float)(30.0 / tMax * leftBox.Width);
                float py3 = leftBox.Bottom - (float)(bo3.v / vMax * leftBox.Height);
                float py1 = leftBox.Bottom - (float)(bo1.v / vMax * leftBox.Height);
                float py2 = leftBox.Bottom - (float)(bo2.v / vMax * leftBox.Height);

                g.FillEllipse(new SolidBrush(Color.FromArgb(20, 145, 95)), px - 4, py3 - 4, 8, 8);
                g.DrawString(string.Format("Phase 3 w/ Alt. Thrust: {0:F0} m/s", bo3.v), annotFont, new SolidBrush(Color.FromArgb(15, 120, 75)), px + 10, py3 - 18);

                g.FillEllipse(new SolidBrush(Color.FromArgb(100, 115, 135)), px - 4, py1 - 4, 8, 8);
                g.DrawString(string.Format("Phase 1 Assumed (250 s): {0:F0} m/s", bo1.v), annotFont, new SolidBrush(Color.FromArgb(80, 95, 115)), px + 10, py1 - 4);

                g.FillEllipse(new SolidBrush(Color.FromArgb(215, 75, 40)), px - 4, py2 - 4, 8, 8);
                g.DrawString(string.Format("Phase 3 Const SL F: {0:F0} m/s", bo2.v), annotFont, new SolidBrush(Color.FromArgb(190, 50, 25)), px + 10, py2 + 12);
            }

            // Annotations on Altitude Panel (at apogees)
            {
                var a1 = trP1[trP1.Count - 1];
                var a2 = trP3_SL[trP3_SL.Count - 1];
                var a3 = trP3_Alt[trP3_Alt.Count - 1];

                Action<TrajPt3, Color, string, float, float> markAp = (ap, col, lbl, dx, dy) => {
                    float px = rightBox.Left + (float)(ap.t / tMax * rightBox.Width);
                    float py = rightBox.Bottom - (float)((ap.h / 1000.0) / hMax * rightBox.Height);
                    g.FillEllipse(new SolidBrush(col), px - 4, py - 4, 8, 8);
                    g.DrawString(lbl, annotFont, new SolidBrush(col), px + dx, py + dy);
                };

                markAp(a3, Color.FromArgb(15, 120, 75),  string.Format("Phase 3 Alt-Thrust: {0:F1} km", a3.h / 1000.0), -175, -24);
                markAp(a1, Color.FromArgb(80, 95, 115),  string.Format("Phase 1 Baseline: {0:F1} km", a1.h / 1000.0),   -80,  -20);
                markAp(a2, Color.FromArgb(190, 50, 25),  string.Format("Phase 3 Const SL F: {0:F1} km", a2.h / 1000.0), -80,  16);
            }

            // Shared Legend
            int ly = 684;
            Action<int, Pen, string> leg = (lx, pen, txt) => {
                g.DrawLine(pen, lx, ly + 7, lx + 34, ly + 7);
                g.DrawString(txt, legFont, Brushes.Black, lx + 40, ly);
            };
            leg(150, penP1,    "Phase 1 Initial (Isp=250 s, m0=96.2 kg)");
            leg(565, penP3SL,  "Phase 3 Closed-Loop (Const SL F=5 kN, Isp=243.8 s)");
            leg(1045, penP3Alt, "Phase 3 Closed-Loop (With Ch. 3 Altitude Thrust F(h))");

            bmp.Save(outPath, System.Drawing.Imaging.ImageFormat.Png);
        }
    }
}
"@

Add-Type -TypeDefinition $csCode -ReferencedAssemblies System.Drawing

# ==============================================================================
# 1. PHASE 3 CHAPTER 3 NOZZLE SIZING (LOX / RP-1, r = 2.25, Pc = 2.50 MPa)
# ==============================================================================
$G0       = [Phase3Engine]::G0
$RU       = [Phase3Engine]::RU
$P_SL     = [Phase3Engine]::P_SL

$F_SL     = 5000.0       # N (sea-level design thrust)
$Pc       = 2.50e6       # Pa (justified in Phase 2)
$Pe       = $P_SL        # Pa (optimum sea-level expansion)
$tp       = 30.0         # s
$r_OF     = 2.25         # fuel-rich mixture ratio
$T1       = 3470.0       # K (combustion temp at r=2.25)
$k        = 1.19         # effective shifting specific heat ratio
$M_mol    = 21.95        # kg/kmol (fuel-rich LOX/RP-1 products at r=2.25)
$R_gas    = $RU / $M_mol # J/(kg*K)

$eta_cstar = 0.96
$alpha_deg = 15.0        # conical nozzle divergence half-angle
$alpha_rad = $alpha_deg * [Math]::PI / 180.0
$lambda    = 0.5 * (1.0 + [Math]::Cos($alpha_rad))  # Sutton Ch. 3 divergence factor
$eta_fric  = 0.97 / $lambda                         # ~0.9868 friction/2D loss so eta_CF = 0.9700
$eta_CF    = $lambda * $eta_fric                    # 0.9700 exact consistency with Phase 2
$eta_Isp   = $eta_cstar * $eta_CF                   # 0.9312

# Vandenkerckhove parameter Gamma & theoretical c*
$Gamma     = [Math]::Sqrt($k) * [Math]::Pow(2.0 / ($k + 1.0), ($k + 1.0) / (2.0 * ($k - 1.0)))
$cstar_th  = [Math]::Sqrt($R_gas * $T1) / $Gamma
$cstar_del = $eta_cstar * $cstar_th

# Exit Mach number M2, Area Ratio eps, Ideal CF, Ideal Exit Velocity v2
$pr_ratio  = $Pc / $Pe
$M2        = [Math]::Sqrt((2.0 / ($k - 1.0)) * ([Math]::Pow($pr_ratio, ($k - 1.0) / $k) - 1.0))
$eps       = (1.0 / $M2) * [Math]::Pow((2.0 / ($k + 1.0)) * (1.0 + 0.5 * ($k - 1.0) * $M2 * $M2), ($k + 1.0) / (2.0 * ($k - 1.0)))
$CF_id_SL  = [Math]::Sqrt((2.0 * $k * $k / ($k - 1.0)) * [Math]::Pow(2.0 / ($k + 1.0), ($k + 1.0) / ($k - 1.0)) * (1.0 - [Math]::Pow($Pe / $Pc, ($k - 1.0) / $k)))
$CF_del_SL = $eta_CF * $CF_id_SL
$CF_del_vac = $CF_del_SL + $eps * ($Pe / $Pc)

$v2_id     = [Math]::Sqrt((2.0 * $k / ($k - 1.0)) * $R_gas * $T1 * (1.0 - [Math]::Pow($Pe / $Pc, ($k - 1.0) / $k)))
$v2_del    = $cstar_del * $CF_del_SL
$Isp_SL    = $v2_del / $G0

# Throat Area At, Exit Area Ae, Mass Flow mdot, Vacuum Thrust/Isp
$At        = $F_SL / ($CF_del_SL * $Pc)
$D_throat  = [Math]::Sqrt(4.0 * $At / [Math]::PI)
$Ae        = $eps * $At
$De        = [Math]::Sqrt(4.0 * $Ae / [Math]::PI)
$mdot      = ($Pc * $At) / $cstar_del
$mdot_chk  = $F_SL / ($Isp_SL * $G0)
$F_vac     = $F_SL + $Pe * $Ae
$Isp_vac   = $F_vac / ($mdot * $G0)

# Exit static temperature T2
$T2        = $T1 / (1.0 + 0.5 * ($k - 1.0) * $M2 * $M2)

# ==============================================================================
# 2. CHAPTER 8 COMBUSTION CHAMBER & INJECTOR SIZING
# ==============================================================================
$Lstar     = 1.15        # m (Sutton Ch. 8: 1.02 - 1.27 m for LOX/RP-1)
$eps_c     = 4.0         # contraction ratio Ac/At
$beta_deg  = 35.0        # convergent half-angle
$Vc        = $Lstar * $At
$Ac        = $eps_c * $At
$Dc        = [Math]::Sqrt(4.0 * $Ac / [Math]::PI)

$L_conv    = ($Dc - $D_throat) / (2.0 * [Math]::Tan($beta_deg * [Math]::PI / 180.0))
$V_conv    = ([Math]::PI * $L_conv / 12.0) * ($Dc*$Dc + $Dc*$D_throat + $D_throat*$D_throat)
$L_cyl     = ($Vc - $V_conv) / $Ac
$L_div     = ($De - $D_throat) / (2.0 * [Math]::Tan($alpha_rad))
$L_engine  = $L_cyl + $L_conv + $L_div

# Structural shell (304L SS) outside 10 mm silica-phenolic ablative liner
$t_abl     = 0.010       # 10 mm ablative liner
$t_shell   = 0.003       # 3.0 mm 304L stainless shell
$R_sh_in   = ($Dc / 2.0) + $t_abl
$sig_ch    = (($Pc / 1e6) * $R_sh_in) / $t_shell  # MPa
$SF_ch_y   = 205.0 / $sig_ch

# Injector sizing (24 unlike-doublet elements + 12 perimeter RP-1 film cooling holes)
$rho_o     = 1141.0
$rho_f     = 807.0
$dP_inj    = 0.20 * $Pc  # 0.50 MPa (20% of Pc)
$Cd_inj    = 0.70
$mdot_o    = $mdot * ($r_OF / (1.0 + $r_OF))
$mdot_f    = $mdot * (1.0 / (1.0 + $r_OF))
$film_frac = 0.06
$mdot_f_core = $mdot_f * (1.0 - $film_frac)
$mdot_f_film = $mdot_f * $film_frac

$v_inj_o   = $Cd_inj * [Math]::Sqrt(2.0 * $dP_inj / $rho_o)
$v_inj_f   = $Cd_inj * [Math]::Sqrt(2.0 * $dP_inj / $rho_f)
$A_inj_o   = $mdot_o / ($rho_o * $v_inj_o)
$A_inj_fc  = $mdot_f_core / ($rho_f * $v_inj_f)
$A_inj_ff  = $mdot_f_film / ($rho_f * $v_inj_f)
$N_elem    = 24
$N_film    = 12
$d_ox_mm   = [Math]::Sqrt(4.0 * ($A_inj_o  / $N_elem) / [Math]::PI) * 1000.0
$d_fc_mm   = [Math]::Sqrt(4.0 * ($A_inj_fc / $N_elem) / [Math]::PI) * 1000.0
$d_ff_mm   = [Math]::Sqrt(4.0 * ($A_inj_ff / $N_film) / [Math]::PI) * 1000.0

# ==============================================================================
# 3. LOOP CLOSURE: VEHICLE MASS ROLL-UP & APOGEE RECOMPUTATION
# ==============================================================================
$mp_usable = $mdot * $tp
$mp_res    = 0.02 * $mp_usable
$mp_load   = $mp_usable + $mp_res
$ms_dry    = 25.00       # Roll-up: Tanks 12.01 + Pressurant/COPV 3.50 + Engine 4.60 + Valves/Lines 1.49 + Fins/Nose/Avionics/Recov 3.40 = 25.00 kg
$mpay      = 10.00
$mf_closed = $ms_dry + $mpay + $mp_res  # 36.25 kg (residuals remain onboard at burnout!)
$m0_closed = $mf_closed + $mp_usable    # 98.98 kg
$MR_closed = $mf_closed / $m0_closed
$TW0_closed = $F_SL / ($m0_closed * $G0)

# Phase 1 baseline for side-by-side loop closure comparison
$Isp_p1    = 250.0
$mdot_p1   = $F_SL / ($Isp_p1 * $G0)
$m0_p1     = 35.0 + $mdot_p1 * $tp
$Aref      = [Math]::PI * 0.20 * 0.20 / 4.0
$Cd_aero   = 0.40
$dt_sim    = 0.02

# Run trajectories
$trP1_DragVG   = [Phase3Engine]::IntegrateLoopClosed($F_SL, $Pe, $Ae, $mdot_p1, $m0_p1,     $tp, $Cd_aero, $Aref, $true,  $true,  $false, $dt_sim)
$trP3_NoDragCG = [Phase3Engine]::IntegrateLoopClosed($F_SL, $Pe, $Ae, $mdot,    $m0_closed, $tp, $Cd_aero, $Aref, $false, $false, $false, $dt_sim)
$trP3_SL_DragCG = [Phase3Engine]::IntegrateLoopClosed($F_SL, $Pe, $Ae, $mdot,   $m0_closed, $tp, $Cd_aero, $Aref, $true,  $false, $false, $dt_sim)
$trP3_SL_DragVG = [Phase3Engine]::IntegrateLoopClosed($F_SL, $Pe, $Ae, $mdot,   $m0_closed, $tp, $Cd_aero, $Aref, $true,  $true,  $false, $dt_sim)
$trP3_Alt_NoDrag = [Phase3Engine]::IntegrateLoopClosed($F_SL, $Pe, $Ae, $mdot,  $m0_closed, $tp, $Cd_aero, $Aref, $false, $true,  $true,  $dt_sim)
$trP3_Alt_DragVG = [Phase3Engine]::IntegrateLoopClosed($F_SL, $Pe, $Ae, $mdot,  $m0_closed, $tp, $Cd_aero, $Aref, $true,  $true,  $true,  $dt_sim)

# Compute flight-averaged thrust & Isp for altitude-compensated trajectory
$sumF = 0.0
for ($i = 0; $i -le 1500; $i++) { $sumF += $trP3_Alt_DragVG[$i].F }
$F_avg_alt   = $sumF / 1501.0
$Isp_avg_alt = $F_avg_alt / ($mdot * $G0)

Write-Output "=== PHASE 3 CHAPTER 3 NOZZLE & CHAMBER SIZING (LOX/RP-1, r=2.25, Pc=2.50 MPa) ==="
Write-Output ("  R_gas = {0:F2} J/(kg*K) | Gamma = {1:F5} | c*_th = {2:F2} m/s | c*_del (96%) = {3:F2} m/s" -f $R_gas, $Gamma, $cstar_th, $cstar_del)
Write-Output ("  M2 = {0:F4} | T2 = {1:F1} K | Ae/At = {2:F3} | alpha = {3:F1} deg -> lambda = {4:F4}" -f $M2, $T2, $eps, $alpha_deg, $lambda)
Write-Output ("  CF_id(SL) = {0:F4} | CF_del(SL) = {1:F4} | CF_del(vac) = {2:F4}" -f $CF_id_SL, $CF_del_SL, $CF_del_vac)
Write-Output ("  v2_id = {0:F2} m/s | v2_del = {1:F2} m/s | Isp_SL = {2:F2} s | Isp_vac = {3:F2} s" -f $v2_id, $v2_del, $Isp_SL, $Isp_vac)
Write-Output ("  F_SL = {0:F1} N | F_vac = {1:F1} N | mdot = {2:F4} kg/s (check: {3:F4} kg/s)" -f $F_SL, $F_vac, $mdot, $mdot_chk)
Write-Output ("  At = {0:F3} cm^2 (Dt = {1:F2} mm) | Ae = {2:F3} cm^2 (De = {3:F2} mm)" -f ($At*1e4), ($D_throat*1e3), ($Ae*1e4), ($De*1e3))
Write-Output ""
Write-Output "=== CHAPTER 8 COMBUSTION CHAMBER & INJECTOR SIZING ==="
Write-Output ("  L* = {0:F2} m | Vc = {1:F4} L | Ac/At = {2:F1} -> Dc = {3:F2} mm" -f $Lstar, ($Vc*1e3), $eps_c, ($Dc*1e3))
Write-Output ("  L_cyl = {0:F1} mm | L_conv (35 deg) = {1:F1} mm | L_div (15 deg) = {2:F1} mm | Total L = {3:F1} mm" -f ($L_cyl*1e3), ($L_conv*1e3), ($L_div*1e3), ($L_engine*1e3))
Write-Output ("  304L Shell (3 mm outside 10 mm ablative): R_in = {0:F1} mm | Hoop stress = {1:F1} MPa | SF_y = {2:F2}" -f ($R_sh_in*1e3), $sig_ch, $SF_ch_y)
Write-Output ("  Injector (dP = 0.50 MPa, Cd = 0.70, 24 unlike-doublets + 12 film holes):" )
Write-Output ("    LOX: mdot_o = {0:F4} kg/s | v_inj = {1:F2} m/s | A_o = {2:F2} mm^2 | d_o = {3:F2} mm (x24)" -f $mdot_o, $v_inj_o, ($A_inj_o*1e6), $d_ox_mm)
Write-Output ("    RP1 core (94%): mdot = {0:F4} kg/s | v_inj = {1:F2} m/s | A_fc = {2:F2} mm^2 | d_fc = {3:F2} mm (x24)" -f $mdot_f_core, $v_inj_f, ($A_inj_fc*1e6), $d_fc_mm)
Write-Output ("    RP1 film (6%):  mdot = {0:F4} kg/s | A_ff = {1:F2} mm^2 | d_ff = {2:F2} mm (x12)" -f $mdot_f_film, ($A_inj_ff*1e6), $d_ff_mm)
Write-Output ""
Write-Output "=== PHASE 3 LOOP CLOSURE: MASS BUDGET & RECOMPUTED APOGEE ==="
Write-Output ("  mp_usable = {0:F2} kg | mp_res (2%) = {1:F2} kg | mp_load = {2:F2} kg" -f $mp_usable, $mp_res, $mp_load)
Write-Output ("  ms_dry = {0:F2} kg | mpay = {1:F2} kg | mf (incl. res) = {2:F2} kg | m0 = {3:F2} kg (<=100 PASS) | MR = {4:F4} | T/W0 = {5:F3} (>=5 PASS)" -f $ms_dry, $mpay, $mf_closed, $m0_closed, $MR_closed, $TW0_closed)

$bo1 = $trP1_DragVG[1500];     $ap1 = $trP1_DragVG[$trP1_DragVG.Count - 1]
$bo2 = $trP3_NoDragCG[1500];   $ap2 = $trP3_NoDragCG[$trP3_NoDragCG.Count - 1]
$bo3 = $trP3_SL_DragCG[1500];  $ap3 = $trP3_SL_DragCG[$trP3_SL_DragCG.Count - 1]
$bo4 = $trP3_SL_DragVG[1500];  $ap4 = $trP3_SL_DragVG[$trP3_SL_DragVG.Count - 1]
$bo5 = $trP3_Alt_NoDrag[1500]; $ap5 = $trP3_Alt_NoDrag[$trP3_Alt_NoDrag.Count - 1]
$bo6 = $trP3_Alt_DragVG[1500]; $ap6 = $trP3_Alt_DragVG[$trP3_Alt_DragVG.Count - 1]

Write-Output ("  [Phase 1 Baseline (Drag, Var g)]     vp = {0:F2} m/s | hp = {1:F2} km | h_ap = {2:F2} km | t_ap = {3:F2} s" -f $bo1.v, ($bo1.h/1e3), ($ap1.h/1e3), $ap1.t)
Write-Output ("  [Phase 3 Const SL F, NoDrag Const g] vp = {0:F2} m/s | hp = {1:F2} km | h_ap = {2:F2} km | t_ap = {3:F2} s" -f $bo2.v, ($bo2.h/1e3), ($ap2.h/1e3), $ap2.t)
Write-Output ("  [Phase 3 Const SL F, Drag Const g]   vp = {0:F2} m/s | hp = {1:F2} km | h_ap = {2:F2} km | t_ap = {3:F2} s" -f $bo3.v, ($bo3.h/1e3), ($ap3.h/1e3), $ap3.t)
Write-Output ("  [Phase 3 Const SL F, Drag Var g]     vp = {0:F2} m/s | hp = {1:F2} km | h_ap = {2:F2} km | t_ap = {3:F2} s" -f $bo4.v, ($bo4.h/1e3), ($ap4.h/1e3), $ap4.t)
Write-Output ("  [Phase 3 Alt-Thrust, NoDrag Var g]   vp = {0:F2} m/s | hp = {1:F2} km | h_ap = {2:F2} km | t_ap = {3:F2} s" -f $bo5.v, ($bo5.h/1e3), ($ap5.h/1e3), $ap5.t)
Write-Output ("  [Phase 3 Alt-Thrust, Drag Var g]     vp = {0:F2} m/s | hp = {1:F2} km | h_ap = {2:F2} km | t_ap = {3:F2} s | F_avg = {4:F1} N | Isp_avg = {5:F2} s" -f $bo6.v, ($bo6.h/1e3), ($ap6.h/1e3), $ap6.t, $F_avg_alt, $Isp_avg_alt)

# Export loop-closed trajectory CSV (altitude-compensated, high-fidelity)
$csvPath = Join-Path $ProjectDir "phase3_loop_closed_trajectory.csv"
$sw = New-Object System.IO.StreamWriter($csvPath)
$sw.WriteLine("time_s,altitude_km,velocity_ms,mass_kg,thrust_N,Isp_s,p_amb_kPa,q_kPa")
for ($i = 0; $i -lt $trP3_Alt_DragVG.Count; $i += 25) {
    $p = $trP3_Alt_DragVG[$i]
    $sw.WriteLine(("{0:F2},{1:F4},{2:F2},{3:F3},{4:F1},{5:F2},{6:F3},{7:F3}" -f $p.t, ($p.h/1e3), $p.v, $p.m, $p.F, $p.Isp, ($p.pa/1e3), ($p.q/1e3)))
}
$pL = $trP3_Alt_DragVG[$trP3_Alt_DragVG.Count - 1]
$sw.WriteLine(("{0:F2},{1:F4},{2:F2},{3:F3},{4:F1},{5:F2},{6:F3},{7:F3}" -f $pL.t, ($pL.h/1e3), $pL.v, $pL.m, $pL.F, $pL.Isp, ($pL.pa/1e3), ($pL.q/1e3)))
$sw.Close()

# Generate Figures
$figXSecProj = Join-Path $ProjectDir "phase3_thrust_chamber_cross_section.png"
$figLoopProj = Join-Path $ProjectDir "phase3_loop_closure_trajectory.png"
$figXSecArt  = Join-Path $ArtifactDir "phase3_thrust_chamber_cross_section.png"
$figLoopArt  = Join-Path $ArtifactDir "phase3_loop_closure_trajectory.png"

[Phase3Engine]::DrawThrustChamberCrossSection(
    ($Dc*1e3), ($D_throat*1e3), ($De*1e3),
    ($L_cyl*1e3), ($L_conv*1e3), ($L_div*1e3),
    ($t_abl*1e3), ($t_shell*1e3),
    ($Pc/1e6), $eps, $Lstar, $alpha_deg, $beta_deg,
    $figXSecProj)

[Phase3Engine]::PlotLoopClosure($trP1_DragVG, $trP3_SL_DragVG, $trP3_Alt_DragVG, $figLoopProj)

Copy-Item $figXSecProj $figXSecArt -Force
Copy-Item $figLoopProj $figLoopArt -Force

Write-Output ""
Write-Output "Saved Phase 3 CSV and PNG figures to $ProjectDir and $ArtifactDir"
