# Phase 1: Mission and Performance Budget Simulation (Sutton, Biblarz, & Morehart, 10th Ed., Ch. 4)
# Runs analytical closed-form equations and double-precision RK4 numerical integration,
# verifies exact agreement in the drag-free constant-g limit, runs sensitivity studies,
# exports CSV data, and generates publication-quality PNG plots.

$ErrorActionPreference = "Stop"

$ProjectDir = "C:\Users\User\.gemini\antigravity\scratch\liquid-rocket-engine-design"
$ArtifactDir = "C:\Users\User\.gemini\antigravity\brain\9eff96f4-be08-43ab-bf39-50f4c94c941b"
New-Item -ItemType Directory -Force -Path $ProjectDir | Out-Null

$csCode = @"
using System;
using System.Collections.Generic;
using System.IO;
using System.Drawing;
using System.Drawing.Drawing2D;
using System.Drawing.Text;
using System.Globalization;

public class TrajPoint {
    public double t;
    public double h;
    public double v;
    public double m;
    public double a;
    public double q;
    public double D;
    public double dv_g;
    public double dv_d;
}

public class CaseResult {
    public string Name;
    public double Isp;
    public double c;
    public double mdot;
    public double mp;
    public double ms;
    public double mpay;
    public double mf;
    public double m0;
    public double tp;
    public double MR;
    public double zeta;
    public double TW0;
    public double dv_ideal;

    // Analytical (constant g0, zero drag)
    public double dv_g_analyt;
    public double vp_analyt_nodrag;
    public double hp_analyt_nodrag;
    public double hcoast_analyt_nodrag;
    public double hapogee_analyt_nodrag;
    public double tapogee_analyt_nodrag;

    // Numerical (variable g(h), zero drag)
    public double vp_num_nodrag;
    public double hp_num_nodrag;
    public double hapogee_num_nodrag;
    public double tapogee_num_nodrag;
    public double dv_g_num_nodrag;

    // Numerical (constant g0, with drag - for direct comparison with Ch 4)
    public double vp_num_drag_constg;
    public double hp_num_drag_constg;
    public double hapogee_num_drag_constg;
    public double tapogee_num_drag_constg;
    public double dv_d_powered_constg;
    public double dv_d_coast_constg;
    public double maxQ_constg;
    public double t_maxQ_constg;
    public double h_maxQ_constg;

    // Numerical (variable g(h), with drag - high-fidelity reference)
    public double vp_num_drag_varg;
    public double hp_num_drag_varg;
    public double hapogee_num_drag_varg;
    public double tapogee_num_drag_varg;
    public double dv_g_varg;
    public double dv_d_powered_varg;
    public double dv_d_coast_varg;
    public double maxQ_varg;
    public double t_maxQ_varg;
    public double h_maxQ_varg;

    public List<TrajPoint> TrajNoDragConstG;
    public List<TrajPoint> TrajDragConstG;
    public List<TrajPoint> TrajNoDragVarG;
    public List<TrajPoint> TrajDragVarG;
}

public static class Phase1Sim {
    public const double G0 = 9.80665;        // m/s^2
    public const double RE = 6371000.0;      // m (mean Earth radius)
    public const double R_AIR = 287.05287;   // J/(kg*K)

    // US Standard Atmosphere 1976 density (kg/m^3)
    public static double AirDensity(double h) {
        if (h < 0.0) h = 0.0;
        // Geopotential altitude
        double H = (RE * h) / (RE + h);
        if (H > 86000.0) {
            // Above 86 km, density is negligible (~6.96e-6 kg/m^3 at 86 km), exponential decay
            double rho86 = 6.95788e-6;
            return rho86 * Math.Exp(-(H - 86000.0) / 5800.0);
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
        double P;
        if (Math.Abs(Lb[i]) < 1e-12) {
            P = Pb[i] * Math.Exp(-G0 * dH / (R_AIR * Tb[i]));
        } else {
            P = Pb[i] * Math.Pow(T / Tb[i], -G0 / (R_AIR * Lb[i]));
        }
        return P / (R_AIR * T);
    }

    public static double Gravity(double h, bool variableG) {
        if (!variableG) return G0;
        double ratio = RE / (RE + Math.Max(0.0, h));
        return G0 * ratio * ratio;
    }

    public static List<TrajPoint> Integrate(
        double F, double mdot, double m0, double tp,
        double Cd, double Aref, bool includeDrag, bool variableG, double dt)
    {
        var pts = new List<TrajPoint>();
        double t = 0.0, h = 0.0, v = 0.0;
        double dv_g = 0.0, dv_d = 0.0;
        double mf = m0 - mdot * tp;

        Func<double, double, double, bool, double[]> deriv = (ti, hi, vi, burning) => {
            double mi = burning ? (m0 - mdot * ti) : mf;
            double Fi = burning ? F : 0.0;
            double gi = Gravity(hi, variableG);
            double rho = includeDrag ? AirDensity(hi) : 0.0;
            double Di = includeDrag ? (0.5 * rho * vi * Math.Abs(vi) * Cd * Aref) : 0.0;
            double ai = (Fi - Di) / mi - gi;
            double d_dvg = gi;
            double d_dvd = Di / mi;
            return new double[] { vi, ai, d_dvg, d_dvd };
        };

        // Record t=0
        {
            double[] d0 = deriv(0.0, 0.0, 0.0, true);
            pts.Add(new TrajPoint { t = 0, h = 0, v = 0, m = m0, a = d0[1], q = 0, D = 0, dv_g = 0, dv_d = 0 });
        }

        // Phase A: Powered flight exactly to t = tp (burning = true for all RK4 stages)
        int nBurn = (int)Math.Round(tp / dt);
        double dtBurn = tp / nBurn;
        for (int step = 0; step < nBurn; step++) {
            double t0 = step * dtBurn;
            double[] k1 = deriv(t0, h, v, true);
            double[] k2 = deriv(t0 + 0.5 * dtBurn, h + 0.5 * dtBurn * k1[0], v + 0.5 * dtBurn * k1[1], true);
            double[] k3 = deriv(t0 + 0.5 * dtBurn, h + 0.5 * dtBurn * k2[0], v + 0.5 * dtBurn * k2[1], true);
            double[] k4 = deriv(t0 + dtBurn, h + dtBurn * k3[0], v + dtBurn * k3[1], true);

            h += (dtBurn / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]);
            v += (dtBurn / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]);
            dv_g += (dtBurn / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]);
            dv_d += (dtBurn / 6.0) * (k1[3] + 2.0 * k2[3] + 2.0 * k3[3] + k4[3]);
            t = (step + 1) * dtBurn;

            double mi = (step == nBurn - 1) ? mf : (m0 - mdot * t);
            double rho = includeDrag ? AirDensity(h) : 0.0;
            double qi = 0.5 * rho * v * v;
            double Di = includeDrag ? (qi * Cd * Aref) : 0.0;
            double gi = Gravity(h, variableG);
            double Fi = (step == nBurn - 1) ? 0.0 : F;
            double ai = (Fi - Di) / mi - gi;

            pts.Add(new TrajPoint { t = t, h = h, v = v, m = mi, a = ai, q = qi, D = Di, dv_g = dv_g, dv_d = dv_d });
        }

        // Phase B: Coast to apogee (v crosses 0, burning = false)
        double dtCoast = dt;
        int maxSteps = 200000;
        for (int step = 0; step < maxSteps; step++) {
            double hPrev = h, vPrev = v, tPrev = t, dvgPrev = dv_g, dvdPrev = dv_d;
            double[] k1 = deriv(t, h, v, false);
            double[] k2 = deriv(t + 0.5 * dtCoast, h + 0.5 * dtCoast * k1[0], v + 0.5 * dtCoast * k1[1], false);
            double[] k3 = deriv(t + 0.5 * dtCoast, h + 0.5 * dtCoast * k2[0], v + 0.5 * dtCoast * k2[1], false);
            double[] k4 = deriv(t + dtCoast, h + dtCoast * k3[0], v + dtCoast * k3[1], false);

            h += (dtCoast / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]);
            v += (dtCoast / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]);
            dv_g += (dtCoast / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]);
            dv_d += (dtCoast / 6.0) * (k1[3] + 2.0 * k2[3] + 2.0 * k3[3] + k4[3]);
            t += dtCoast;

            if (v <= 0.0) {
                double frac = vPrev / (vPrev - v);
                double tAp = tPrev + frac * dtCoast;
                double hSub = frac * dtCoast;
                double[] s1 = deriv(tPrev, hPrev, vPrev, false);
                double[] s2 = deriv(tPrev + 0.5 * hSub, hPrev + 0.5 * hSub * s1[0], vPrev + 0.5 * hSub * s1[1], false);
                double[] s3 = deriv(tPrev + 0.5 * hSub, hPrev + 0.5 * hSub * s2[0], vPrev + 0.5 * hSub * s2[1], false);
                double[] s4 = deriv(tPrev + hSub, hPrev + hSub * s3[0], vPrev + hSub * s3[1], false);
                double hAp = hPrev + (hSub / 6.0) * (s1[0] + 2.0 * s2[0] + 2.0 * s3[0] + s4[0]);
                double vAp = vPrev + (hSub / 6.0) * (s1[1] + 2.0 * s2[1] + 2.0 * s3[1] + s4[1]);
                double dvgAp = dvgPrev + (hSub / 6.0) * (s1[2] + 2.0 * s2[2] + 2.0 * s3[2] + s4[2]);
                double dvdAp = dvdPrev + (hSub / 6.0) * (s1[3] + 2.0 * s2[3] + 2.0 * s3[3] + s4[3]);

                pts.Add(new TrajPoint { t = tAp, h = hAp, v = Math.Max(0.0, vAp), m = mf, a = -Gravity(hAp, variableG), q = 0, D = 0, dv_g = dvgAp, dv_d = dvdAp });
                break;
            }

            double rho = includeDrag ? AirDensity(h) : 0.0;
            double qi = 0.5 * rho * v * v;
            double Di = includeDrag ? (qi * Cd * Aref) : 0.0;
            double gi = Gravity(h, variableG);
            double ai = -Di / mf - gi;
            pts.Add(new TrajPoint { t = t, h = h, v = v, m = mf, a = ai, q = qi, D = Di, dv_g = dv_g, dv_d = dv_d });
        }

        return pts;
    }

    public static CaseResult RunCase(string name, double F, double Isp, double tp, double ms, double mpay, double Cd, double Aref) {
        var r = new CaseResult();
        r.Name = name;
        r.Isp = Isp;
        r.c = Isp * G0;
        r.mdot = F / r.c;
        r.tp = tp;
        r.mp = r.mdot * tp;
        r.ms = ms;
        r.mpay = mpay;
        r.mf = ms + mpay;
        r.m0 = r.mf + r.mp;
        r.MR = r.mf / r.m0;
        r.zeta = r.mp / r.m0;
        r.TW0 = F / (r.m0 * G0);
        r.dv_ideal = r.c * Math.Log(r.m0 / r.mf);

        // Analytical Ch. 4 (constant g0, zero drag)
        r.dv_g_analyt = G0 * tp;
        r.vp_analyt_nodrag = r.dv_ideal - r.dv_g_analyt;
        r.hp_analyt_nodrag = r.c * tp * (1.0 + (r.MR / (1.0 - r.MR)) * Math.Log(r.MR)) - 0.5 * G0 * tp * tp;
        r.hcoast_analyt_nodrag = (r.vp_analyt_nodrag * r.vp_analyt_nodrag) / (2.0 * G0);
        r.hapogee_analyt_nodrag = r.hp_analyt_nodrag + r.hcoast_analyt_nodrag;
        r.tapogee_analyt_nodrag = tp + r.vp_analyt_nodrag / G0;

        double dt = 0.02;
        int nBurn = (int)Math.Round(tp / dt);

        // 1. Constant g0, no drag (verification against analytical)
        r.TrajNoDragConstG = Integrate(F, r.mdot, r.m0, tp, Cd, Aref, false, false, dt);

        // 2. Variable g(h), no drag
        r.TrajNoDragVarG = Integrate(F, r.mdot, r.m0, tp, Cd, Aref, false, true, dt);
        var bo_nd_vg = r.TrajNoDragVarG[nBurn];
        var ap_nd_vg = r.TrajNoDragVarG[r.TrajNoDragVarG.Count - 1];
        r.vp_num_nodrag = bo_nd_vg.v;
        r.hp_num_nodrag = bo_nd_vg.h;
        r.dv_g_num_nodrag = bo_nd_vg.dv_g;
        r.hapogee_num_nodrag = ap_nd_vg.h;
        r.tapogee_num_nodrag = ap_nd_vg.t;

        // 3. Constant g0, with drag
        r.TrajDragConstG = Integrate(F, r.mdot, r.m0, tp, Cd, Aref, true, false, dt);
        var bo_d_cg = r.TrajDragConstG[nBurn];
        var ap_d_cg = r.TrajDragConstG[r.TrajDragConstG.Count - 1];
        r.vp_num_drag_constg = bo_d_cg.v;
        r.hp_num_drag_constg = bo_d_cg.h;
        r.dv_d_powered_constg = bo_d_cg.dv_d;
        r.dv_d_coast_constg = ap_d_cg.dv_d - bo_d_cg.dv_d;
        r.hapogee_num_drag_constg = ap_d_cg.h;
        r.tapogee_num_drag_constg = ap_d_cg.t;
        foreach (var p in r.TrajDragConstG) {
            if (p.q > r.maxQ_constg) { r.maxQ_constg = p.q; r.t_maxQ_constg = p.t; r.h_maxQ_constg = p.h; }
        }

        // 4. Variable g(h), with drag
        r.TrajDragVarG = Integrate(F, r.mdot, r.m0, tp, Cd, Aref, true, true, dt);
        var bo_d_vg = r.TrajDragVarG[nBurn];
        var ap_d_vg = r.TrajDragVarG[r.TrajDragVarG.Count - 1];
        r.vp_num_drag_varg = bo_d_vg.v;
        r.hp_num_drag_varg = bo_d_vg.h;
        r.dv_g_varg = bo_d_vg.dv_g;
        r.dv_d_powered_varg = bo_d_vg.dv_d;
        r.dv_d_coast_varg = ap_d_vg.dv_d - bo_d_vg.dv_d;
        r.hapogee_num_drag_varg = ap_d_vg.h;
        r.tapogee_num_drag_varg = ap_d_vg.t;
        foreach (var p in r.TrajDragVarG) {
            if (p.q > r.maxQ_varg) { r.maxQ_varg = p.q; r.t_maxQ_varg = p.t; r.h_maxQ_varg = p.h; }
        }

        return r;
    }

    public static void PlotTrajectory(CaseResult baseRes, string outPath) {
        int W = 1600, H = 760;
        using (var bmp = new Bitmap(W, H))
        using (var g = Graphics.FromImage(bmp)) {
            g.SmoothingMode = SmoothingMode.AntiAlias;
            g.TextRenderingHint = TextRenderingHint.ClearTypeGridFit;
            g.Clear(Color.White);

            var titleFont = new Font("Segoe UI", 16, FontStyle.Bold);
            var subFont = new Font("Segoe UI", 12, FontStyle.Bold);
            var axisFont = new Font("Segoe UI", 11, FontStyle.Bold);
            var tickFont = new Font("Segoe UI", 9.5f, FontStyle.Regular);
            var legendFont = new Font("Segoe UI", 9.5f, FontStyle.Regular);
            var annotFont = new Font("Segoe UI", 9f, FontStyle.Bold);

            // Overall Title
            var sfCenter = new StringFormat { Alignment = StringAlignment.Center };
            g.DrawString("Phase 1 Sounding Rocket Trajectory: Velocity and Altitude vs. Time",
                titleFont, Brushes.Black, W / 2f, 16, sfCenter);
            g.DrawString(string.Format("Baseline: F = 5.0 kN, Isp = {0:F0} s, tp = {1:F0} s, m0 = {2:F2} kg, Cd = 0.40, A = 0.0314 m2 (US Std. Atmosphere 1976)",
                baseRes.Isp, baseRes.tp, baseRes.m0),
                legendFont, new SolidBrush(Color.FromArgb(80, 80, 80)), W / 2f, 44, sfCenter);

            // Two panels side by side
            Rectangle leftBox = new Rectangle(95, 95, 650, 560);
            Rectangle rightBox = new Rectangle(885, 95, 650, 560);

            double tMax = Math.Ceiling(Math.Max(baseRes.tapogee_num_nodrag, baseRes.tapogee_analyt_nodrag) / 25.0) * 25.0;
            double vMax = 2500.0;
            double hMax = 300.0;

            Action<Rectangle, string, string, string, double, double, double, double, bool> drawAxes = (box, panelTitle, xLabel, yLabel, xMax, yMax, xStep, yStep, boLabelAtBottom) => {
                g.FillRectangle(new SolidBrush(Color.FromArgb(250, 251, 253)), box);
                using (var gridPen = new Pen(Color.FromArgb(225, 230, 238), 1f)) {
                    for (double x = 0; x <= xMax + 1e-6; x += xStep) {
                        float px = box.Left + (float)(x / xMax * box.Width);
                        g.DrawLine(gridPen, px, box.Top, px, box.Bottom);
                        g.DrawString(x.ToString("0"), tickFont, Brushes.Black, px, box.Bottom + 6, sfCenter);
                    }
                    var sfRight = new StringFormat { Alignment = StringAlignment.Far, LineAlignment = StringAlignment.Center };
                    for (double y = 0; y <= yMax + 1e-6; y += yStep) {
                        float py = box.Bottom - (float)(y / yMax * box.Height);
                        g.DrawLine(gridPen, box.Left, py, box.Right, py);
                        g.DrawString(y.ToString("0"), tickFont, Brushes.Black, box.Left - 8, py, sfRight);
                    }
                }
                using (var borderPen = new Pen(Color.FromArgb(60, 70, 85), 1.5f)) {
                    g.DrawRectangle(borderPen, box);
                }
                g.DrawString(panelTitle, subFont, Brushes.Black, box.Left + box.Width / 2f, box.Top - 26, sfCenter);
                g.DrawString(xLabel, axisFont, Brushes.Black, box.Left + box.Width / 2f, box.Bottom + 32, sfCenter);

                var state = g.Save();
                g.TranslateTransform(box.Left - 58, box.Top + box.Height / 2f);
                g.RotateTransform(-90);
                g.DrawString(yLabel, axisFont, Brushes.Black, 0, 0, sfCenter);
                g.Restore(state);

                // Burnout vertical line at t = 30 s
                float pxBo = box.Left + (float)(30.0 / xMax * box.Width);
                using (var boPen = new Pen(Color.FromArgb(140, 140, 140), 1.4f) { DashStyle = DashStyle.Dash }) {
                    g.DrawLine(boPen, pxBo, box.Top, pxBo, box.Bottom);
                }
                float boLabelY = boLabelAtBottom ? (box.Bottom - 26) : (box.Top + 10);
                g.DrawString("Burnout (30 s)", new Font("Segoe UI", 8.5f, FontStyle.Italic),
                    new SolidBrush(Color.FromArgb(100, 100, 100)), pxBo + 5, boLabelY);
            };

            drawAxes(leftBox, "(a) Vertical Velocity vs. Time", "Time, t (s)", "Velocity, u (m/s)", tMax, vMax, 50, 250, true);
            drawAxes(rightBox, "(b) Altitude vs. Time", "Time, t (s)", "Altitude, h (km)", tMax, hMax, 50, 25, false);

            Action<Rectangle, List<TrajPoint>, Func<TrajPoint, double>, double, double, Pen> drawCurve = (box, pts, yFn, xMax, yMax, pen) => {
                var poly = new List<PointF>();
                int stride = Math.Max(1, pts.Count / 600);
                for (int i = 0; i < pts.Count; i += stride) {
                    var p = pts[i];
                    float px = box.Left + (float)(p.t / xMax * box.Width);
                    float py = box.Bottom - (float)(yFn(p) / yMax * box.Height);
                    poly.Add(new PointF(px, py));
                }
                var last = pts[pts.Count - 1];
                poly.Add(new PointF(box.Left + (float)(last.t / xMax * box.Width), box.Bottom - (float)(yFn(last) / yMax * box.Height)));
                if (poly.Count >= 2) g.DrawLines(pen, poly.ToArray());
            };

            var penNoDragCG = new Pen(Color.FromArgb(30, 110, 190), 2.2f) { DashStyle = DashStyle.Dash };
            var penNoDragVG = new Pen(Color.FromArgb(120, 175, 225), 2.0f) { DashStyle = DashStyle.Dot };
            var penDragCG   = new Pen(Color.FromArgb(215, 70, 40), 2.8f);
            var penDragVG   = new Pen(Color.FromArgb(20, 145, 95), 2.5f);

            // Velocity panel
            drawCurve(leftBox, baseRes.TrajNoDragConstG, p => p.v, tMax, vMax, penNoDragCG);
            drawCurve(leftBox, baseRes.TrajDragConstG,   p => p.v, tMax, vMax, penDragCG);
            drawCurve(leftBox, baseRes.TrajDragVarG,     p => p.v, tMax, vMax, penDragVG);

            // Altitude panel
            drawCurve(rightBox, baseRes.TrajNoDragConstG, p => p.h / 1000.0, tMax, hMax, penNoDragCG);
            drawCurve(rightBox, baseRes.TrajNoDragVarG,   p => p.h / 1000.0, tMax, hMax, penNoDragVG);
            drawCurve(rightBox, baseRes.TrajDragConstG,   p => p.h / 1000.0, tMax, hMax, penDragCG);
            drawCurve(rightBox, baseRes.TrajDragVarG,     p => p.h / 1000.0, tMax, hMax, penDragVG);

            // Annotate key points on Velocity panel
            {
                float px1 = leftBox.Left + (float)(30.0 / tMax * leftBox.Width);
                float py1 = leftBox.Bottom - (float)(baseRes.vp_analyt_nodrag / vMax * leftBox.Height);
                g.FillEllipse(new SolidBrush(Color.FromArgb(30, 110, 190)), px1 - 4, py1 - 4, 8, 8);
                g.DrawString(string.Format("No drag: {0:F0} m/s", baseRes.vp_analyt_nodrag),
                    annotFont, new SolidBrush(Color.FromArgb(30, 110, 190)), px1 + 8, py1 - 16);

                float py2 = leftBox.Bottom - (float)(baseRes.vp_num_drag_constg / vMax * leftBox.Height);
                g.FillEllipse(new SolidBrush(Color.FromArgb(215, 70, 40)), px1 - 4, py2 - 4, 8, 8);
                g.DrawString(string.Format("With drag: {0:F0} m/s", baseRes.vp_num_drag_constg),
                    annotFont, new SolidBrush(Color.FromArgb(190, 50, 25)), px1 + 8, py2 + 4);
            }

            // Annotate apogees on Altitude panel
            {
                var apND = baseRes.TrajNoDragConstG[baseRes.TrajNoDragConstG.Count - 1];
                float px = rightBox.Left + (float)(apND.t / tMax * rightBox.Width);
                float py = rightBox.Bottom - (float)((apND.h / 1000.0) / hMax * rightBox.Height);
                g.FillEllipse(new SolidBrush(Color.FromArgb(30, 110, 190)), px - 4, py - 4, 8, 8);
                g.DrawString(string.Format("No drag (const g): {0:F1} km", apND.h / 1000.0),
                    annotFont, new SolidBrush(Color.FromArgb(30, 110, 190)), px - 150, py + 22);

                var apDC = baseRes.TrajDragConstG[baseRes.TrajDragConstG.Count - 1];
                float px2 = rightBox.Left + (float)(apDC.t / tMax * rightBox.Width);
                float py2 = rightBox.Bottom - (float)((apDC.h / 1000.0) / hMax * rightBox.Height);
                g.FillEllipse(new SolidBrush(Color.FromArgb(215, 70, 40)), px2 - 4, py2 - 4, 8, 8);
                g.DrawString(string.Format("With drag (const g): {0:F1} km", apDC.h / 1000.0),
                    annotFont, new SolidBrush(Color.FromArgb(190, 50, 25)), px2 - 30, py2 + 12);

                var apDV = baseRes.TrajDragVarG[baseRes.TrajDragVarG.Count - 1];
                float px3 = rightBox.Left + (float)(apDV.t / tMax * rightBox.Width);
                float py3 = rightBox.Bottom - (float)((apDV.h / 1000.0) / hMax * rightBox.Height);
                g.FillEllipse(new SolidBrush(Color.FromArgb(20, 145, 95)), px3 - 4, py3 - 4, 8, 8);
                g.DrawString(string.Format("With drag (var g): {0:F1} km", apDV.h / 1000.0),
                    annotFont, new SolidBrush(Color.FromArgb(15, 120, 75)), px3 - 20, py3 - 22);
            }

            // Shared Legend at bottom
            int ly = 716;
            Action<int, Pen, string> drawLegendItem = (lx, pen, label) => {
                g.DrawLine(pen, lx, ly + 7, lx + 32, ly + 7);
                g.DrawString(label, legendFont, Brushes.Black, lx + 38, ly);
            };
            drawLegendItem(150, penNoDragCG, "No Drag, Const g0 (Ch. 4 Analytical)");
            drawLegendItem(490, penNoDragVG, "No Drag, Variable g(h)");
            drawLegendItem(740, penDragCG,   "With Drag, Const g0");
            drawLegendItem(980, penDragVG,   "With Drag, Variable g(h) (High-Fidelity)");

            bmp.Save(outPath, System.Drawing.Imaging.ImageFormat.Png);
        }
    }

    public static void PlotSensitivity(List<CaseResult> cases, string outPath) {
        int W = 1320, H = 685;
        using (var bmp = new Bitmap(W, H))
        using (var g = Graphics.FromImage(bmp)) {
            g.SmoothingMode = SmoothingMode.AntiAlias;
            g.TextRenderingHint = TextRenderingHint.ClearTypeGridFit;
            g.Clear(Color.White);

            var titleFont = new Font("Segoe UI", 15, FontStyle.Bold);
            var axisFont = new Font("Segoe UI", 10.5f, FontStyle.Bold);
            var tickFont = new Font("Segoe UI", 9.5f, FontStyle.Regular);
            var valFont = new Font("Segoe UI", 9.5f, FontStyle.Bold);
            var sfCenter = new StringFormat { Alignment = StringAlignment.Center };

            g.DrawString("Phase 1 Sensitivity Study: Apogee Altitude Impact (-5% Isp and +10% Structural Mass)",
                titleFont, Brushes.Black, W / 2f, 18, sfCenter);

            Rectangle box = new Rectangle(110, 75, 1140, 445);
            g.FillRectangle(new SolidBrush(Color.FromArgb(250, 251, 253)), box);

            double yMax = 300.0;
            using (var gridPen = new Pen(Color.FromArgb(225, 230, 238), 1f)) {
                var sfRight = new StringFormat { Alignment = StringAlignment.Far, LineAlignment = StringAlignment.Center };
                for (double y = 0; y <= yMax + 1e-6; y += 50.0) {
                    float py = box.Bottom - (float)(y / yMax * box.Height);
                    g.DrawLine(gridPen, box.Left, py, box.Right, py);
                    g.DrawString(y.ToString("0"), tickFont, Brushes.Black, box.Left - 10, py, sfRight);
                }
            }
            // Reference line at 100 km (Karman line)
            float pyK = box.Bottom - (float)(100.0 / yMax * box.Height);
            using (var kPen = new Pen(Color.FromArgb(110, 110, 145), 1.5f) { DashStyle = DashStyle.Dash }) {
                g.DrawLine(kPen, box.Left, pyK, box.Right, pyK);
            }

            using (var borderPen = new Pen(Color.FromArgb(60, 70, 85), 1.5f)) {
                g.DrawRectangle(borderPen, box);
            }

            var state = g.Save();
            g.TranslateTransform(box.Left - 62, box.Top + box.Height / 2f);
            g.RotateTransform(-90);
            g.DrawString("Apogee Altitude (km)", axisFont, Brushes.Black, 0, 0, sfCenter);
            g.Restore(state);

            int n = cases.Count;
            float groupW = box.Width / (float)n;
            float barW = groupW * 0.23f;

            var bNoDrag = new SolidBrush(Color.FromArgb(65, 130, 200));
            var bDragCG = new SolidBrush(Color.FromArgb(215, 75, 45));
            var bDragVG = new SolidBrush(Color.FromArgb(30, 150, 100));

            double baseDragCG = cases[0].hapogee_num_drag_constg / 1000.0;

            for (int i = 0; i < n; i++) {
                var c = cases[i];
                float cx = box.Left + (i + 0.5f) * groupW;
                double v1 = c.hapogee_analyt_nodrag / 1000.0;
                double v2 = c.hapogee_num_drag_constg / 1000.0;
                double v3 = c.hapogee_num_drag_varg / 1000.0;

                Action<float, double, Brush> drawBar = (bx, val, brush) => {
                    float bh = (float)(val / yMax * box.Height);
                    float by = box.Bottom - bh;
                    g.FillRectangle(brush, bx, by, barW, bh);
                    g.DrawString(val.ToString("F1"), valFont, Brushes.Black, bx + barW / 2f, by - 19, sfCenter);
                };

                drawBar(cx - 1.55f * barW, v1, bNoDrag);
                drawBar(cx - 0.50f * barW, v2, bDragCG);
                drawBar(cx + 0.55f * barW, v3, bDragVG);

                string deltaStr = (i == 0) ? "(Baseline Reference)" : string.Format("({0:+0.0;-0.0}% vs. baseline w/ drag)", (v2 - baseDragCG) / baseDragCG * 100.0);
                g.DrawString(c.Name, axisFont, Brushes.Black, cx, box.Bottom + 10, sfCenter);
                g.DrawString(deltaStr, tickFont, new SolidBrush(Color.FromArgb(95, 95, 95)), cx, box.Bottom + 54, sfCenter);
            }

            // Place Karman Line label cleanly in open space above bar group 2 (around y = 135 km) with leader line
            {
                float lx = box.Left + 1.58f * groupW;
                float lyK = pyK - 55;
                g.FillRectangle(new SolidBrush(Color.FromArgb(245, 246, 250)), lx - 72, lyK - 12, 144, 22);
                g.DrawRectangle(new Pen(Color.FromArgb(140, 140, 175), 1f), lx - 72, lyK - 12, 144, 22);
                g.DrawString("Karman Line (100 km)", new Font("Segoe UI", 8.5f, FontStyle.Italic),
                    new SolidBrush(Color.FromArgb(70, 70, 110)), lx, lyK - 8, sfCenter);
                g.DrawLine(new Pen(Color.FromArgb(120, 120, 155), 1f), lx, lyK + 10, lx, pyK);
            }

            // Legend
            int ly = 632;
            Action<int, Brush, string> leg = (lx, b, txt) => {
                g.FillRectangle(b, lx, ly + 2, 18, 12);
                g.DrawString(txt, tickFont, Brushes.Black, lx + 24, ly);
            };
            leg(260, bNoDrag, "No Drag, Const g0 (Ch. 4 Analytical)");
            leg(585, bDragCG, "With Drag, Const g0");
            leg(805, bDragVG, "With Drag, Variable g(h)");

            bmp.Save(outPath, System.Drawing.Imaging.ImageFormat.Png);
        }
    }
}
"@

Add-Type -TypeDefinition $csCode -ReferencedAssemblies System.Drawing

# Baseline Parameters
$F    = 5000.0
$Isp0 = 250.0
$tp0  = 30.0
$ms0  = 25.0
$mpay = 10.0
$d_body = 0.20
$Aref = [Math]::PI * $d_body * $d_body / 4.0
$Cd   = 0.40

# Run Baseline + Sensitivity Cases
$cBase = [Phase1Sim]::RunCase("Baseline`n(Isp=250s, ms=25kg)", $F, $Isp0, $tp0, $ms0, $mpay, $Cd, $Aref)

# Case A1: -5% Isp, fixed F=5 kN and fixed mp (tank-limited -> shorter burn time tp = 28.5 s)
$IspLow = $Isp0 * 0.95
$tpShort = $tp0 * 0.95
$cIspFixedMp = [Phase1Sim]::RunCase("-5% Isp (Fixed mp)`n(Isp=237.5s, tp=28.5s)", $F, $IspLow, $tpShort, $ms0, $mpay, $Cd, $Aref)

# Case A2: -5% Isp, fixed F=5 kN and fixed tp=30 s (impulse-limited -> higher mp = 64.40 kg)
$cIspFixedTp = [Phase1Sim]::RunCase("-5% Isp (Fixed tp=30s)`n(Isp=237.5s, mp=64.4kg)", $F, $IspLow, $tp0, $ms0, $mpay, $Cd, $Aref)

# Case B: +10% structural mass (ms = 27.5 kg)
$msHigh = $ms0 * 1.10
$cMsHigh = [Phase1Sim]::RunCase("+10% Structural Mass`n(ms=27.5kg, m0=98.7kg)", $F, $Isp0, $tp0, $msHigh, $mpay, $Cd, $Aref)

$allCases = New-Object 'System.Collections.Generic.List[CaseResult]'
$allCases.Add($cBase)
$allCases.Add($cIspFixedMp)
$allCases.Add($cIspFixedTp)
$allCases.Add($cMsHigh)

# Verify Analytical vs Numerical (const g0, zero drag)
$boCheck = $cBase.TrajNoDragConstG[1500]
$apCheck = $cBase.TrajNoDragConstG[$cBase.TrajNoDragConstG.Count - 1]
Write-Output "=== VERIFICATION: Analytical vs RK4 Numerical (const g0, zero drag) ==="
Write-Output ("Burnout velocity err: {0:E4} m/s" -f [Math]::Abs($boCheck.v - $cBase.vp_analyt_nodrag))
Write-Output ("Burnout altitude err: {0:E4} m"   -f [Math]::Abs($boCheck.h - $cBase.hp_analyt_nodrag))
Write-Output ("Apogee altitude err:  {0:E4} m"   -f [Math]::Abs($apCheck.h - $cBase.hapogee_analyt_nodrag))
Write-Output ("Apogee time err:      {0:E4} s"   -f [Math]::Abs($apCheck.t - $cBase.tapogee_analyt_nodrag))
Write-Output ""

Write-Output ("Aref = {0:F6} m^2 (d = {1:F2} m), Cd = {2:F2}" -f $Aref, $d_body, $Cd)
Write-Output ""

foreach ($r in $allCases) {
    $cleanName = $r.Name -replace "`n", " "
    Write-Output "=================================================================="
    Write-Output "CASE: $cleanName"
    Write-Output ("  Isp = {0:F2} s | c = {1:F2} m/s | mdot = {2:F4} kg/s | tp = {3:F2} s" -f $r.Isp, $r.c, $r.mdot, $r.tp)
    Write-Output ("  mp = {0:F3} kg | ms = {1:F2} kg | mpay = {2:F2} kg | mf = {3:F2} kg | m0 = {4:F3} kg" -f $r.mp, $r.ms, $r.mpay, $r.mf, $r.m0)
    Write-Output ("  MR (mf/m0) = {0:F4} | m0/mf = {1:F4} | zeta (mp/m0) = {2:F4} | T/W0 = {3:F3}" -f $r.MR, (1.0/$r.MR), $r.zeta, $r.TW0)
    Write-Output ("  Ideal dV = {0:F2} m/s | Gravity loss (const g0) = {1:F2} m/s" -f $r.dv_ideal, $r.dv_g_analyt)
    Write-Output ("  [No Drag, Const g0]  vp = {0:F2} m/s | hp = {1:F2} km | h_coast = {2:F2} km | h_apogee = {3:F2} km | t_apogee = {4:F2} s" -f $r.vp_analyt_nodrag, ($r.hp_analyt_nodrag/1000), ($r.hcoast_analyt_nodrag/1000), ($r.hapogee_analyt_nodrag/1000), $r.tapogee_analyt_nodrag)
    Write-Output ("  [No Drag, Var g(h)]  vp = {0:F2} m/s | hp = {1:F2} km | dv_g = {2:F2} m/s | h_apogee = {3:F2} km | t_apogee = {4:F2} s" -f $r.vp_num_nodrag, ($r.hp_num_nodrag/1000), $r.dv_g_num_nodrag, ($r.hapogee_num_nodrag/1000), $r.tapogee_num_nodrag)
    Write-Output ("  [Drag, Const g0]     vp = {0:F2} m/s | hp = {1:F2} km | dv_d(burn) = {2:F2} m/s | dv_d(coast) = {3:F2} m/s | h_apogee = {4:F2} km | t_apogee = {5:F2} s | MaxQ = {6:F2} kPa @ t={7:F2}s, h={8:F2}km" -f $r.vp_num_drag_constg, ($r.hp_num_drag_constg/1000), $r.dv_d_powered_constg, $r.dv_d_coast_constg, ($r.hapogee_num_drag_constg/1000), $r.tapogee_num_drag_constg, ($r.maxQ_constg/1000), $r.t_maxQ_constg, ($r.h_maxQ_constg/1000))
    Write-Output ("  [Drag, Var g(h)]     vp = {0:F2} m/s | hp = {1:F2} km | dv_g = {2:F2} m/s | dv_d(burn) = {3:F2} m/s | dv_d(coast) = {4:F2} m/s | h_apogee = {5:F2} km | t_apogee = {6:F2} s | MaxQ = {7:F2} kPa @ t={8:F2}s, h={9:F2}km" -f $r.vp_num_drag_varg, ($r.hp_num_drag_varg/1000), $r.dv_g_varg, $r.dv_d_powered_varg, $r.dv_d_coast_varg, ($r.hapogee_num_drag_varg/1000), $r.tapogee_num_drag_varg, ($r.maxQ_varg/1000), $r.t_maxQ_varg, ($r.h_maxQ_varg/1000))
}

# Export CSV trajectory for Baseline (Drag + Var g and NoDrag + Const g)
$csvPath = Join-Path $ProjectDir "phase1_baseline_trajectory.csv"
$sw = New-Object System.IO.StreamWriter($csvPath)
$sw.WriteLine("time_s,altitude_km_drag_varg,velocity_ms_drag_varg,mass_kg,accel_ms2,q_kPa,drag_N")
for ($i = 0; $i -lt $cBase.TrajDragVarG.Count; $i += 25) {
    $p = $cBase.TrajDragVarG[$i]
    $sw.WriteLine(("{0:F2},{1:F4},{2:F2},{3:F3},{4:F2},{5:F3},{6:F2}" -f $p.t, ($p.h/1000), $p.v, $p.m, $p.a, ($p.q/1000), $p.D))
}
$pLast = $cBase.TrajDragVarG[$cBase.TrajDragVarG.Count - 1]
$sw.WriteLine(("{0:F2},{1:F4},{2:F2},{3:F3},{4:F2},{5:F3},{6:F2}" -f $pLast.t, ($pLast.h/1000), $pLast.v, $pLast.m, $pLast.a, ($pLast.q/1000), $pLast.D))
$sw.Close()

# Generate Plots in both ProjectDir and ArtifactDir (for embedding in artifact)
$plot1Proj = Join-Path $ProjectDir "velocity_altitude_vs_time.png"
$plot2Proj = Join-Path $ProjectDir "sensitivity_study.png"
$plot1Art  = Join-Path $ArtifactDir "velocity_altitude_vs_time.png"
$plot2Art  = Join-Path $ArtifactDir "sensitivity_study.png"

[Phase1Sim]::PlotTrajectory($cBase, $plot1Proj)
[Phase1Sim]::PlotSensitivity($allCases, $plot2Proj)
Copy-Item $plot1Proj $plot1Art -Force
Copy-Item $plot2Proj $plot2Art -Force

Write-Output ""
Write-Output "Plots saved to $ProjectDir and copied to $ArtifactDir"
