# Phase 2: Propellant Selection, Weighted Trade Study, and Tank Sizing
# Theory & Data: Sutton, Biblarz, & Morehart, Rocket Propulsion Elements, 10th Ed. (Ch. 3, 5, 7)
# Evaluates all four candidate propellants at nominal Pc = 2.0 MPa and justified Pc = 2.5 MPa,
# computes weighted decision matrix + weight-sensitivity check, sizes oxidizer/fuel flows,
# masses, tank volumes (with ullage & residuals), tank geometry/stress, and regulated He COPV,
# exports CSV tables, and generates publication-quality PNG figures.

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

public class PropellantCandidate {
    public string Name;
    public string ShortName;
    public string OxName;
    public string FuelName;

    // Sutton Table 7-1 physical properties
    public double rho_o;          // kg/m^3
    public double rho_f;          // kg/m^3
    public double Tboil_o;        // K
    public double Tfreeze_o;      // K
    public double Tboil_f;        // K
    public double Tfreeze_f;      // K

    // Sutton Table 5-5 thermodynamic properties (at Pc_ref = 6.895 MPa, SL shifting equilibrium)
    public double r_peak;         // Peak-Isp mixture ratio (O/F)
    public double r_design;       // Selected practical engine mixture ratio (O/F)
    public double cstar_ref;      // Theoretical c* at 6.895 MPa & r_design [m/s]
    public double T1_peak;        // Chamber temp at r_peak [K]
    public double T1_des;         // Chamber temp at r_design [K]
    public double k_eff;          // Effective shifting-equilibrium specific heat ratio k
    public double M_mol;          // Mean molecular mass of combustion products [kg/kmol]

    // Computed performance at 6.895 MPa, 2.0 MPa (nominal), and 2.5 MPa (justified design)
    public double CF_ideal_ref;
    public double CF_ideal_20;
    public double CF_ideal_25;
    public double eps_20;
    public double eps_25;

    public double Isp_th_ref;
    public double Isp_th_20;
    public double Isp_del_20;
    public double Isp_th_25;
    public double Isp_del_25;

    public double rho_bulk;       // kg/m^3 at r_design
    public double SG_bulk;        // specific gravity relative to water
    public double Id_del_20;      // Density specific impulse at 2.0 MPa [s]
    public double Id_del_25;      // Density specific impulse at 2.5 MPa [s]

    // Sizing for F = 5 kN, tp = 30 s at 2.5 MPa (and 2.0 MPa)
    public double mdot_20;
    public double mp_usable_20;
    public double mdot_25;
    public double mdot_o_25;
    public double mdot_f_25;
    public double mp_usable_25;
    public double Vol_liq_25_L;

    // Trade study scores (1 = poor, 5 = excellent) across 8 criteria
    public double[] Scores;
    public double WeightedScore;
    public double AltWeightedScore;
}

public static class Phase2Calc {
    public const double G0 = 9.80665;
    public const double P_ATM = 101325.0;       // Pa
    public const double PC_REF = 6894757.0;     // 1000 psia in Pa (Sutton Table 5-5 standard)
    public const double PC_20  = 2000000.0;     // 2.0 MPa nominal
    public const double PC_25  = 2500000.0;     // 2.5 MPa justified design point
    public const double ETA_CSTAR = 0.96;       // Combustion efficiency
    public const double ETA_CF = 0.97;          // Nozzle efficiency (divergence + friction)
    public const double ETA_ISP = ETA_CSTAR * ETA_CF; // 0.9312 overall delivered efficiency

    public static double IdealCF(double k, double Pc, double Pe) {
        double term1 = (2.0 * k * k) / (k - 1.0);
        double term2 = Math.Pow(2.0 / (k + 1.0), (k + 1.0) / (k - 1.0));
        double term3 = 1.0 - Math.Pow(Pe / Pc, (k - 1.0) / k);
        return Math.Sqrt(term1 * term2 * term3);
    }

    public static double IdealAreaRatio(double k, double Pc, double Pe) {
        double pr = Pe / Pc;
        double num = Math.Pow(2.0 / (k + 1.0), 1.0 / (k - 1.0));
        double den = Math.Pow(pr, 1.0 / k) * Math.Sqrt(((k + 1.0) / (k - 1.0)) * (1.0 - Math.Pow(pr, (k - 1.0) / k)));
        return num / den;
    }

    public static void EvaluateCandidate(PropellantCandidate p, double F, double tp, double[] wMain, double[] wAlt) {
        p.CF_ideal_ref = IdealCF(p.k_eff, PC_REF, P_ATM);
        p.CF_ideal_20  = IdealCF(p.k_eff, PC_20,  P_ATM);
        p.CF_ideal_25  = IdealCF(p.k_eff, PC_25,  P_ATM);
        p.eps_20       = IdealAreaRatio(p.k_eff, PC_20, P_ATM);
        p.eps_25       = IdealAreaRatio(p.k_eff, PC_25, P_ATM);

        // Mild dissociation adjustment to c* vs. 6.895 MPa reference (-1.0% at 2.0 MPa, -0.7% at 2.5 MPa)
        p.Isp_th_ref = (p.cstar_ref * p.CF_ideal_ref) / G0;
        p.Isp_th_20  = (p.cstar_ref * 0.990 * p.CF_ideal_20) / G0;
        p.Isp_del_20 = p.Isp_th_20 * ETA_ISP;
        p.Isp_th_25  = (p.cstar_ref * 0.993 * p.CF_ideal_25) / G0;
        p.Isp_del_25 = p.Isp_th_25 * ETA_ISP;

        // Bulk density (Sutton Ch. 7)
        p.rho_bulk  = (1.0 + p.r_design) / (p.r_design / p.rho_o + 1.0 / p.rho_f);
        p.SG_bulk   = p.rho_bulk / 1000.0;
        p.Id_del_20 = p.SG_bulk * p.Isp_del_20;
        p.Id_del_25 = p.SG_bulk * p.Isp_del_25;

        // Propellant flow & usable mass for F = 5 kN, tp = 30 s
        p.mdot_20      = F / (p.Isp_del_20 * G0);
        p.mp_usable_20 = p.mdot_20 * tp;

        p.mdot_25      = F / (p.Isp_del_25 * G0);
        p.mdot_o_25    = p.mdot_25 * (p.r_design / (1.0 + p.r_design));
        p.mdot_f_25    = p.mdot_25 * (1.0 / (1.0 + p.r_design));
        p.mp_usable_25 = p.mdot_25 * tp;
        p.Vol_liq_25_L = (p.mp_usable_25 / p.rho_bulk) * 1000.0;

        double sMain = 0.0, sAlt = 0.0;
        for (int i = 0; i < wMain.Length; i++) {
            sMain += wMain[i] * p.Scores[i];
            sAlt  += wAlt[i]  * p.Scores[i];
        }
        p.WeightedScore    = sMain;
        p.AltWeightedScore = sAlt;
    }

    public static void PlotTradeStudy(List<PropellantCandidate> cands, string[] critNames, double[] weights, string outPath) {
        int W = 1600, H = 760;
        using (var bmp = new Bitmap(W, H))
        using (var g = Graphics.FromImage(bmp)) {
            g.SmoothingMode = SmoothingMode.AntiAlias;
            g.TextRenderingHint = TextRenderingHint.ClearTypeGridFit;
            g.Clear(Color.White);

            var titleFont  = new Font("Segoe UI", 16, FontStyle.Bold);
            var subFont    = new Font("Segoe UI", 12, FontStyle.Bold);
            var axisFont   = new Font("Segoe UI", 10.5f, FontStyle.Bold);
            var tickFont   = new Font("Segoe UI", 9.5f, FontStyle.Regular);
            var valFont    = new Font("Segoe UI", 9.5f, FontStyle.Bold);
            var legFont    = new Font("Segoe UI", 9.0f, FontStyle.Regular);
            var sfCenter   = new StringFormat { Alignment = StringAlignment.Center };
            var sfRight    = new StringFormat { Alignment = StringAlignment.Far, LineAlignment = StringAlignment.Center };

            g.DrawString("Phase 2 Propellant Trade Study: Performance Metrics & Weighted Decision Matrix",
                titleFont, Brushes.Black, W / 2f, 16, sfCenter);
            g.DrawString("Evaluated at Justified Pc = 2.5 MPa (Sea-Level Optimum Expansion, Delivered Efficiency = 93.1%) | Sutton 10th Ed. Ch. 5 & 7",
                legFont, new SolidBrush(Color.FromArgb(85, 85, 85)), W / 2f, 44, sfCenter);

            Rectangle leftBox  = new Rectangle(95, 100, 660, 520);
            Rectangle rightBox = new Rectangle(875, 100, 660, 520);

            // --- Left Panel: Delivered Isp vs Density-Isp ---
            g.FillRectangle(new SolidBrush(Color.FromArgb(250, 251, 253)), leftBox);
            double yMaxL = 320.0;
            using (var gridPen = new Pen(Color.FromArgb(225, 230, 238), 1f)) {
                for (double y = 0; y <= yMaxL + 1e-6; y += 40.0) {
                    float py = leftBox.Bottom - (float)(y / yMaxL * leftBox.Height);
                    g.DrawLine(gridPen, leftBox.Left, py, leftBox.Right, py);
                    g.DrawString(y.ToString("0"), tickFont, Brushes.Black, leftBox.Left - 8, py, sfRight);
                }
            }
            {
                float py250 = leftBox.Bottom - (float)(250.0 / yMaxL * leftBox.Height);
                using (var pRef = new Pen(Color.FromArgb(110, 110, 145), 1.4f) { DashStyle = DashStyle.Dash }) {
                    g.DrawLine(pRef, leftBox.Left, py250, leftBox.Right, py250);
                }
                g.DrawString("Phase 1 Assumed Isp (250 s)", new Font("Segoe UI", 8.5f, FontStyle.Italic),
                    new SolidBrush(Color.FromArgb(80, 80, 115)), leftBox.Left + 8, py250 - 38);
            }
            g.DrawRectangle(new Pen(Color.FromArgb(60, 70, 85), 1.5f), leftBox);
            g.DrawString("(a) Delivered Sea-Level Isp vs. Density Specific Impulse (2.5 MPa)", subFont, Brushes.Black,
                leftBox.Left + leftBox.Width / 2f, leftBox.Top - 26, sfCenter);

            var stL = g.Save();
            g.TranslateTransform(leftBox.Left - 56, leftBox.Top + leftBox.Height / 2f);
            g.RotateTransform(-90);
            g.DrawString("Specific Impulse / Density-Isp (s)", axisFont, Brushes.Black, 0, 0, sfCenter);
            g.Restore(stL);

            var bIsp   = new SolidBrush(Color.FromArgb(40, 115, 190));
            var bId    = new SolidBrush(Color.FromArgb(225, 125, 40));
            float grpW = leftBox.Width / (float)cands.Count;
            float barW = grpW * 0.30f;

            for (int i = 0; i < cands.Count; i++) {
                var c = cands[i];
                float cx = leftBox.Left + (i + 0.5f) * grpW;

                float h1 = (float)(c.Isp_del_25 / yMaxL * leftBox.Height);
                float h2 = (float)(c.Id_del_25  / yMaxL * leftBox.Height);
                g.FillRectangle(bIsp, cx - barW - 4, leftBox.Bottom - h1, barW, h1);
                g.FillRectangle(bId,  cx + 4,        leftBox.Bottom - h2, barW, h2);

                g.DrawString(c.Isp_del_25.ToString("F1"), valFont, Brushes.Black, cx - barW/2f - 4, leftBox.Bottom - h1 - 19, sfCenter);
                g.DrawString(c.Id_del_25.ToString("F1"),  valFont, Brushes.Black, cx + barW/2f + 4, leftBox.Bottom - h2 - 19, sfCenter);

                g.DrawString(c.ShortName, axisFont, Brushes.Black, cx, leftBox.Bottom + 10, sfCenter);
                g.DrawString(string.Format("r={0:F2}, SG={1:F2}", c.r_design, c.SG_bulk), tickFont,
                    new SolidBrush(Color.FromArgb(90, 90, 90)), cx, leftBox.Bottom + 32, sfCenter);
            }

            g.FillRectangle(bIsp, 155, 682, 18, 12);
            g.DrawString("Delivered Sea-Level Isp (s)", legFont, Brushes.Black, 179, 680);
            g.FillRectangle(bId,  415, 682, 18, 12);
            g.DrawString("Density Specific Impulse, SG x Isp (s)", legFont, Brushes.Black, 439, 680);

            // --- Right Panel: Stacked Weighted Decision Matrix ---
            g.FillRectangle(new SolidBrush(Color.FromArgb(250, 251, 253)), rightBox);
            double yMaxR = 5.0;
            using (var gridPen = new Pen(Color.FromArgb(225, 230, 238), 1f)) {
                for (double y = 0; y <= yMaxR + 1e-6; y += 1.0) {
                    float py = rightBox.Bottom - (float)(y / yMaxR * rightBox.Height);
                    g.DrawLine(gridPen, rightBox.Left, py, rightBox.Right, py);
                    g.DrawString(y.ToString("0.0"), tickFont, Brushes.Black, rightBox.Left - 8, py, sfRight);
                }
            }
            g.DrawRectangle(new Pen(Color.FromArgb(60, 70, 85), 1.5f), rightBox);
            g.DrawString("(b) Weighted Decision Matrix Score Breakdown (Max = 5.00)", subFont, Brushes.Black,
                rightBox.Left + rightBox.Width / 2f, rightBox.Top - 26, sfCenter);

            var stR = g.Save();
            g.TranslateTransform(rightBox.Left - 52, rightBox.Top + rightBox.Height / 2f);
            g.RotateTransform(-90);
            g.DrawString("Weighted Score (1-5 Scale)", axisFont, Brushes.Black, 0, 0, sfCenter);
            g.Restore(stR);

            Color[] stackCols = {
                Color.FromArgb(35, 105, 180),
                Color.FromArgb(75, 155, 215),
                Color.FromArgb(45, 165, 120),
                Color.FromArgb(235, 145, 45),
                Color.FromArgb(145, 105, 195),
                Color.FromArgb(195, 85, 85),
                Color.FromArgb(100, 175, 175),
                Color.FromArgb(140, 145, 155)
            };

            float grpWR = rightBox.Width / (float)cands.Count;
            float barWR = grpWR * 0.48f;

            for (int i = 0; i < cands.Count; i++) {
                var c = cands[i];
                float cx = rightBox.Left + (i + 0.5f) * grpWR;
                double accum = 0.0;
                for (int k = 0; k < weights.Length; k++) {
                    double seg = weights[k] * c.Scores[k];
                    float yBot = rightBox.Bottom - (float)(accum / yMaxR * rightBox.Height);
                    float yTop = rightBox.Bottom - (float)((accum + seg) / yMaxR * rightBox.Height);
                    g.FillRectangle(new SolidBrush(stackCols[k]), cx - barWR / 2f, yTop, barWR, yBot - yTop);
                    g.DrawRectangle(new Pen(Color.White, 0.8f), cx - barWR / 2f, yTop, barWR, yBot - yTop);
                    accum += seg;
                }
                if (i == 0) {
                    float yTopAll = rightBox.Bottom - (float)(accum / yMaxR * rightBox.Height);
                    g.DrawRectangle(new Pen(Color.FromArgb(20, 40, 70), 2.2f), cx - barWR / 2f, yTopAll, barWR, rightBox.Bottom - yTopAll);
                }
                float yLabel = rightBox.Bottom - (float)(accum / yMaxR * rightBox.Height) - 22;
                string tag = (i == 0) ? string.Format("{0:F2} (Selected)", c.WeightedScore) : string.Format("{0:F2}", c.WeightedScore);
                g.DrawString(tag, valFont, (i == 0) ? new SolidBrush(Color.FromArgb(15, 75, 140)) : Brushes.Black, cx, yLabel, sfCenter);
                g.DrawString(c.ShortName, axisFont, Brushes.Black, cx, rightBox.Bottom + 10, sfCenter);
                g.DrawString(string.Format("Alt wt: {0:F2}", c.AltWeightedScore), tickFont,
                    new SolidBrush(Color.FromArgb(90, 90, 90)), cx, rightBox.Bottom + 32, sfCenter);
            }

            for (int k = 0; k < critNames.Length; k++) {
                int col = k % 4;
                int row = k / 4;
                int lx = 865 + col * 172;
                int ly = 678 + row * 24;
                g.FillRectangle(new SolidBrush(stackCols[k]), lx, ly + 2, 13, 12);
                g.DrawString(string.Format("{0} ({1:P0})", critNames[k], weights[k]),
                    new Font("Segoe UI", 8.2f, FontStyle.Regular), Brushes.Black, lx + 17, ly);
            }

            bmp.Save(outPath, System.Drawing.Imaging.ImageFormat.Png);
        }
    }

    public static void PlotTankSizing(
        double Di, double tw, double Do,
        double L_lox_tot, double L_lox_cyl, double V_lox_liq, double V_lox_ull, double m_lox_load,
        double L_rp1_tot, double L_rp1_cyl, double V_rp1_liq, double V_rp1_ull, double m_rp1_load,
        double p_tank_MPa, double sf_yield,
        string outPath)
    {
        int W = 1480, H = 700;
        using (var bmp = new Bitmap(W, H))
        using (var g = Graphics.FromImage(bmp)) {
            g.SmoothingMode = SmoothingMode.AntiAlias;
            g.TextRenderingHint = TextRenderingHint.ClearTypeGridFit;
            g.Clear(Color.White);

            var titleFont = new Font("Segoe UI", 16, FontStyle.Bold);
            var subFont   = new Font("Segoe UI", 11.5f, FontStyle.Bold);
            var bodyFont  = new Font("Segoe UI", 9.5f, FontStyle.Regular);
            var boldFont  = new Font("Segoe UI", 9.5f, FontStyle.Bold);
            var smallFont = new Font("Segoe UI", 8.5f, FontStyle.Regular);
            var sfCenter  = new StringFormat { Alignment = StringAlignment.Center };
            var sfRight   = new StringFormat { Alignment = StringAlignment.Far, LineAlignment = StringAlignment.Center };

            g.DrawString("Phase 2 Selected Propellant Tank Sizing: LOX / RP-1 (r = 2.25, Pc = 2.5 MPa)",
                titleFont, Brushes.Black, W / 2f, 16, sfCenter);
            g.DrawString(string.Format("6061-T6 Aluminum Cylindrical Tanks with Hemispherical Domes | Tank OD = {0:F1} mm (Airframe OD = 200 mm) | MEOP = {1:F2} MPa (SF_y = {2:F2})",
                Do * 1000.0, p_tank_MPa, sf_yield),
                bodyFont, new SolidBrush(Color.FromArgb(80, 80, 80)), W / 2f, 46, sfCenter);

            Rectangle leftBox  = new Rectangle(55, 95, 670, 550);
            Rectangle rightBox = new Rectangle(770, 95, 660, 550);

            g.FillRectangle(new SolidBrush(Color.FromArgb(250, 251, 253)), leftBox);
            g.DrawRectangle(new Pen(Color.FromArgb(60, 70, 85), 1.4f), leftBox);
            g.DrawString("(a) Scaled Propellant Tank Geometry (Internal Dia. = 190 mm, Wall = 2.5 mm)", subFont, Brushes.Black,
                leftBox.Left + leftBox.Width / 2f, leftBox.Top + 12, sfCenter);

            float scale = 245.0f;
            float tankW = (float)(Do * scale) * 2.1f;
            float domeH = (float)((Do / 2.0) * scale);
            float baseY = leftBox.Bottom - 62;

            Action<float, double, double, double, double, Color, Color, string, string> drawTank =
                (cx, Ltot, Vliq, Vull, massKg, liqCol, ullCol, title, ullPctStr) => {
                float hTot = (float)(Ltot * scale);
                float topY = baseY - hTot;
                float cylTop = topY + domeH;
                float cylBot = baseY - domeH;
                float xL = cx - tankW / 2f;

                double liqFrac = Vliq / (Vliq + Vull);
                float fillY = baseY - (float)(liqFrac * hTot);

                using (var path = new GraphicsPath()) {
                    path.AddArc(xL, topY, tankW, 2 * domeH, 180, 180);
                    path.AddLine(xL + tankW, cylTop, xL + tankW, cylBot);
                    path.AddArc(xL, baseY - 2 * domeH, tankW, 2 * domeH, 0, 180);
                    path.CloseFigure();

                    var st = g.Save();
                    g.SetClip(path);
                    g.FillRectangle(new SolidBrush(ullCol), xL, topY, tankW, fillY - topY);
                    g.FillRectangle(new SolidBrush(liqCol), xL, fillY, tankW, baseY - fillY);
                    g.DrawLine(new Pen(Color.FromArgb(50, 60, 75), 1.5f) { DashStyle = DashStyle.Dash }, xL, fillY, xL + tankW, fillY);
                    g.Restore(st);

                    g.DrawPath(new Pen(Color.FromArgb(40, 50, 65), 2.5f), path);
                }

                g.DrawString(string.Format("{0} ({1:F2} L)", ullPctStr, Vull), boldFont, new SolidBrush(Color.FromArgb(55, 55, 65)), cx, topY - 26, sfCenter);
                g.DrawLine(new Pen(Color.FromArgb(90, 95, 110), 1.1f), cx, topY - 8, cx, topY + 6);
                g.DrawString(string.Format("{0:F2} L\n({1:F2} kg)", Vliq, massKg), boldFont, Brushes.White,
                    cx, fillY + (baseY - fillY) / 2f - 16, sfCenter);

                float dx = xL + tankW + 22;
                var dimPen = new Pen(Color.FromArgb(70, 70, 80), 1.3f);
                g.DrawLine(dimPen, dx, topY, dx, baseY);
                g.DrawLine(dimPen, dx - 6, topY, dx + 6, topY);
                g.DrawLine(dimPen, dx - 6, baseY, dx + 6, baseY);
                g.DrawString(string.Format("L = {0:F3} m\n(Cyl: {1:F3} m)", Ltot, Ltot - Di),
                    boldFont, Brushes.Black, dx + 8, topY + hTot / 2f - 16);

                g.DrawString(title, subFont, Brushes.Black, cx, baseY + 12, sfCenter);
                g.DrawString(string.Format("Total Vol: {0:F2} L", Vliq + Vull), smallFont,
                    new SolidBrush(Color.FromArgb(80, 80, 80)), cx, baseY + 34, sfCenter);
            };

            drawTank(leftBox.Left + 150, L_lox_tot, V_lox_liq, V_lox_ull, m_lox_load,
                Color.FromArgb(45, 130, 205), Color.FromArgb(215, 232, 248), "LOX Tank (Oxidizer)", "10% Ullage");
            drawTank(leftBox.Left + 470, L_rp1_tot, V_rp1_liq, V_rp1_ull, m_rp1_load,
                Color.FromArgb(205, 115, 45), Color.FromArgb(248, 232, 212), "RP-1 Tank (Fuel)", "7% Ullage");

            g.DrawString("*Horizontal diameter magnified 2.1x for clarity; vertical lengths drawn to identical scale.",
                new Font("Segoe UI", 8.0f, FontStyle.Italic), new SolidBrush(Color.FromArgb(110, 110, 110)),
                leftBox.Left + 14, leftBox.Bottom - 16);

            // Right panel: Volume & Mass Breakdown
            g.FillRectangle(new SolidBrush(Color.FromArgb(250, 251, 253)), rightBox);
            g.DrawRectangle(new Pen(Color.FromArgb(60, 70, 85), 1.4f), rightBox);
            g.DrawString("(b) Propellant Volume & Mass Breakdown (30 s Burn + 2% Residuals)", subFont, Brushes.Black,
                rightBox.Left + rightBox.Width / 2f, rightBox.Top + 12, sfCenter);

            Rectangle chartBox = new Rectangle(rightBox.Left + 85, rightBox.Top + 55, 535, 380);
            g.FillRectangle(Brushes.White, chartBox);
            double yMaxV = 80.0;
            using (var gridPen = new Pen(Color.FromArgb(225, 230, 238), 1f)) {
                for (double y = 0; y <= yMaxV + 1e-6; y += 10.0) {
                    float py = chartBox.Bottom - (float)(y / yMaxV * chartBox.Height);
                    g.DrawLine(gridPen, chartBox.Left, py, chartBox.Right, py);
                    g.DrawString(y.ToString("0"), bodyFont, Brushes.Black, chartBox.Left - 8, py, sfRight);
                }
            }
            g.DrawRectangle(new Pen(Color.FromArgb(70, 80, 95), 1.3f), chartBox);

            var stY = g.Save();
            g.TranslateTransform(chartBox.Left - 48, chartBox.Top + chartBox.Height / 2f);
            g.RotateTransform(-90);
            g.DrawString("Volume (Liters) / Mass (kg)", boldFont, Brushes.Black, 0, 0, sfCenter);
            g.Restore(stY);

            string[] cats = { "LOX\nVolume (L)", "RP-1\nVolume (L)", "Total Tank\nVolume (L)", "Loaded Prop.\nMass (kg)" };
            double[] baseVals = { V_lox_liq, V_rp1_liq, V_lox_liq + V_rp1_liq, m_lox_load };
            double[] topVals  = { V_lox_ull, V_rp1_ull, V_lox_ull + V_rp1_ull, m_rp1_load };
            Color[] baseCols  = { Color.FromArgb(45, 130, 205), Color.FromArgb(205, 115, 45), Color.FromArgb(55, 145, 115), Color.FromArgb(45, 130, 205) };
            Color[] topCols   = { Color.FromArgb(180, 212, 240), Color.FromArgb(240, 208, 175), Color.FromArgb(175, 220, 200), Color.FromArgb(205, 115, 45) };

            float gw = chartBox.Width / 4.0f;
            float bw = gw * 0.50f;
            for (int i = 0; i < 4; i++) {
                float cx = chartBox.Left + (i + 0.5f) * gw;
                float hB = (float)(baseVals[i] / yMaxV * chartBox.Height);
                float hT = (float)(topVals[i]  / yMaxV * chartBox.Height);
                g.FillRectangle(new SolidBrush(baseCols[i]), cx - bw/2f, chartBox.Bottom - hB, bw, hB);
                g.FillRectangle(new SolidBrush(topCols[i]),  cx - bw/2f, chartBox.Bottom - hB - hT, bw, hT);
                g.DrawRectangle(new Pen(Color.FromArgb(60, 70, 80), 1f), cx - bw/2f, chartBox.Bottom - hB - hT, bw, hB + hT);

                double tot = baseVals[i] + topVals[i];
                g.DrawString(tot.ToString("F2"), boldFont, Brushes.Black, cx, chartBox.Bottom - hB - hT - 19, sfCenter);
                g.DrawString(cats[i], boldFont, Brushes.Black, cx, chartBox.Bottom + 8, sfCenter);
            }

            g.DrawString(string.Format("Usable Propellant: {0:F2} kg  |  2% Residuals: {1:F2} kg  |  Total Loaded: {2:F2} kg",
                (m_lox_load + m_rp1_load) / 1.02, (m_lox_load + m_rp1_load) - (m_lox_load + m_rp1_load) / 1.02, m_lox_load + m_rp1_load),
                smallFont, new SolidBrush(Color.FromArgb(55, 65, 80)), rightBox.Left + rightBox.Width / 2f, rightBox.Bottom - 44, sfCenter);
            g.DrawString("Stacked Bars: Solid = Liquid Propellant (or LOX Mass), Light = Ullage Allowance (or RP-1 Mass)",
                new Font("Segoe UI", 8.2f, FontStyle.Italic), new SolidBrush(Color.FromArgb(95, 95, 105)),
                rightBox.Left + rightBox.Width / 2f, rightBox.Bottom - 22, sfCenter);

            bmp.Save(outPath, System.Drawing.Imaging.ImageFormat.Png);
        }
    }
}
"@

Add-Type -TypeDefinition $csCode -ReferencedAssemblies System.Drawing

$critNames = @("Specific Impulse", "Density-Isp", "Safety/Toxicity", "Cooling", "Storability", "Non-Cryo Handling", "Ignition", "Cost/Heritage")
$wMain = [double[]]@(0.22, 0.13, 0.20, 0.15, 0.08, 0.07, 0.07, 0.08)
$wAlt  = [double[]]@(0.30, 0.18, 0.15, 0.12, 0.07, 0.06, 0.06, 0.06)

$cands = New-Object 'System.Collections.Generic.List[PropellantCandidate]'

# 1. LOX / RP-1 (Sutton Table 5-5 & 7-1 shifting-equilibrium calibrated)
$p1 = New-Object PropellantCandidate
$p1.Name = "LOX / RP-1"; $p1.ShortName = "LOX / RP-1"; $p1.OxName = "LOX"; $p1.FuelName = "RP-1"
$p1.rho_o = 1141.0; $p1.rho_f = 807.0
$p1.Tboil_o = 90.2; $p1.Tfreeze_o = 54.8; $p1.Tboil_f = 489.0; $p1.Tfreeze_f = 225.0
$p1.r_peak = 2.60; $p1.r_design = 2.25
$p1.cstar_ref = 1785.0; $p1.T1_peak = 3670.0; $p1.T1_des = 3470.0; $p1.k_eff = 1.19; $p1.M_mol = 22.8
$p1.Scores = [double[]]@(5.0, 4.0, 4.0, 3.5, 2.5, 2.5, 3.0, 5.0)
$cands.Add($p1)

# 2. LOX / Ethanol (anhydrous ethyl alcohol)
$p2 = New-Object PropellantCandidate
$p2.Name = "LOX / Ethanol"; $p2.ShortName = "LOX / Ethanol"; $p2.OxName = "LOX"; $p2.FuelName = "Ethanol"
$p2.rho_o = 1141.0; $p2.rho_f = 789.0
$p2.Tboil_o = 90.2; $p2.Tfreeze_o = 54.8; $p2.Tboil_f = 351.5; $p2.Tfreeze_f = 159.0
$p2.r_peak = 1.75; $p2.r_design = 1.50
$p2.cstar_ref = 1715.0; $p2.T1_peak = 3410.0; $p2.T1_des = 3250.0; $p2.k_eff = 1.19; $p2.M_mol = 22.1
$p2.Scores = [double[]]@(3.5, 3.0, 4.5, 5.0, 2.5, 2.5, 3.0, 4.5)
$cands.Add($p2)

# 3. N2O4 / MMH
$p3 = New-Object PropellantCandidate
$p3.Name = "N2O4 / MMH"; $p3.ShortName = "N2O4 / MMH"; $p3.OxName = "N2O4"; $p3.FuelName = "MMH"
$p3.rho_o = 1447.0; $p3.rho_f = 874.0
$p3.Tboil_o = 294.3; $p3.Tfreeze_o = 261.9; $p3.Tboil_f = 360.4; $p3.Tfreeze_f = 220.7
$p3.r_peak = 2.16; $p3.r_design = 1.65
$p3.cstar_ref = 1725.0; $p3.T1_peak = 3395.0; $p3.T1_des = 3150.0; $p3.k_eff = 1.21; $p3.M_mol = 21.4
$p3.Scores = [double[]]@(4.0, 4.5, 1.0, 4.0, 4.5, 4.5, 5.0, 1.5)
$cands.Add($p3)

# 4. 90% H2O2 / RP-1
$p4 = New-Object PropellantCandidate
$p4.Name = "90% H2O2 / RP-1"; $p4.ShortName = "90% H2O2 / RP-1"; $p4.OxName = "90% H2O2"; $p4.FuelName = "RP-1"
$p4.rho_o = 1392.0; $p4.rho_f = 807.0
$p4.Tboil_o = 414.0; $p4.Tfreeze_o = 261.7; $p4.Tboil_f = 489.0; $p4.Tfreeze_f = 225.0
$p4.r_peak = 7.50; $p4.r_design = 6.50
$p4.cstar_ref = 1650.0; $p4.T1_peak = 2930.0; $p4.T1_des = 2840.0; $p4.k_eff = 1.19; $p4.M_mol = 22.0
$p4.Scores = [double[]]@(2.5, 5.0, 2.5, 3.0, 3.5, 4.0, 4.5, 2.5)
$cands.Add($p4)

$F  = 5000.0
$tp = 30.0

Write-Output "=== PHASE 2 PROPELLANT TRADE STUDY (Nominal 2.0 MPa vs. Justified 2.5 MPa SL) ==="
Write-Output ("Delivered Efficiency: eta_c* = {0:F2}, eta_CF = {1:F2}, eta_Isp = {2:F4}" -f [Phase2Calc]::ETA_CSTAR, [Phase2Calc]::ETA_CF, [Phase2Calc]::ETA_ISP)
Write-Output ""

foreach ($c in $cands) {
    [Phase2Calc]::EvaluateCandidate($c, $F, $tp, $wMain, $wAlt)
    Write-Output ("--- {0} (r_peak={1:F2}, r_des={2:F2}, k_eff={3:F2}) ---" -f $c.Name, $c.r_peak, $c.r_design, $c.k_eff)
    Write-Output ("  [6.895 MPa Ref] CF_id={0:F4} | Isp_th={1:F1} s" -f $c.CF_ideal_ref, $c.Isp_th_ref)
    Write-Output ("  [2.0 MPa Nom]   CF_id={0:F4} | Ae/At={1:F3} | Isp_th={2:F1} s | Isp_del={3:F2} s | Id={4:F1} s | mp_use={5:F2} kg" -f $c.CF_ideal_20, $c.eps_20, $c.Isp_th_20, $c.Isp_del_20, $c.Id_del_20, $c.mp_usable_20)
    Write-Output ("  [2.5 MPa Des]   CF_id={0:F4} | Ae/At={1:F3} | Isp_th={2:F1} s | Isp_del={3:F2} s | Id={4:F1} s | mp_use={5:F2} kg | V_liq={6:F2} L" -f $c.CF_ideal_25, $c.eps_25, $c.Isp_th_25, $c.Isp_del_25, $c.Id_del_25, $c.mp_usable_25, $c.Vol_liq_25_L)
    Write-Output ("  rho_bulk = {0:F1} kg/m^3 (SG = {1:F3}) | Weighted Score = {2:F3}/5.00 | Alt Score = {3:F3}/5.00" -f $c.rho_bulk, $c.SG_bulk, $c.WeightedScore, $c.AltWeightedScore)
    Write-Output ""
}

# Detailed Tank Sizing for Selected Propellant: LOX / RP-1 (r = 2.25)
$sel = $cands[0]
$resFrac = 0.02   # 2.0% trapped/residual propellant
$ullOx   = 0.10   # 10.0% ullage for cryogenic LOX
$ullFu   = 0.07   # 7.0% ullage for storable RP-1
$ms_p1   = 25.0
$mpay    = 10.0

# Check 2.0 MPa nominal mass budget first (shows why 2.5 MPa is justified!)
$mp_load_20 = $sel.mp_usable_20 * (1.0 + $resFrac)
$m0_20      = $mp_load_20 + $ms_p1 + $mpay
$TW0_20     = $F / ($m0_20 * [Phase2Calc]::G0)

# Selected design point: Pc = 2.5 MPa (within permitted 1.5-3.0 MPa range)
$mo_usable = $sel.mdot_o_25 * $tp
$mf_usable = $sel.mdot_f_25 * $tp
$mp_usable = $mo_usable + $mf_usable

$mo_res    = $mo_usable * $resFrac
$mf_res    = $mf_usable * $resFrac
$mo_load   = $mo_usable + $mo_res
$mf_load   = $mf_usable + $mf_res
$mp_load   = $mo_load + $mf_load

$Vo_liq    = ($mo_load / $sel.rho_o) * 1000.0   # L
$Vf_liq    = ($mf_load / $sel.rho_f) * 1000.0   # L
$Vo_ull    = $Vo_liq * $ullOx
$Vf_ull    = $Vf_liq * $ullFu
$Vo_tank   = $Vo_liq + $Vo_ull
$Vf_tank   = $Vf_liq + $Vf_ull
$V_tot     = $Vo_tank + $Vf_tank

# Pressure-fed tank structural sizing at Pc = 2.5 MPa
$Pc_MPa    = 2.50
$dP_inj    = 0.50   # 20% of Pc for combustion stability (Sutton Ch. 8)
$dP_feed   = 0.30   # valves, lines, fittings, cooling drop
$P_tank    = $Pc_MPa + $dP_inj + $dP_feed  # 3.30 MPa MEOP

$Di        = 0.190  # m inner diameter (fits inside 0.200 m Phase 1 airframe OD)
$Ri        = $Di / 2.0
$tw        = 0.0025 # 2.5 mm 6061-T6 aluminum wall
$Do        = $Di + 2.0 * $tw  # 0.195 m
$rho_Al    = 2700.0
$Sy_Al     = 276.0  # MPa
$Su_Al     = 310.0  # MPa

$sigma_hoop = ($P_tank * $Ri) / $tw
$SF_yield   = $Sy_Al / $sigma_hoop
$SF_ult     = $Su_Al / $sigma_hoop

$Ai        = [Math]::PI * $Ri * $Ri
$V_domes   = (4.0 / 3.0) * [Math]::PI * [Math]::Pow($Ri, 3)

$L_cyl_o   = (($Vo_tank / 1000.0) - $V_domes) / $Ai
$L_tot_o   = $L_cyl_o + $Di
$L_cyl_f   = (($Vf_tank / 1000.0) - $V_domes) / $Ai
$L_tot_f   = $L_cyl_f + $Di

$A_surf_o  = 2.0 * [Math]::PI * ($Ri + $tw/2.0) * $L_cyl_o + 4.0 * [Math]::PI * [Math]::Pow($Ri + $tw/2.0, 2)
$A_surf_f  = 2.0 * [Math]::PI * ($Ri + $tw/2.0) * $L_cyl_f + 4.0 * [Math]::PI * [Math]::Pow($Ri + $tw/2.0, 2)
$m_tank_o  = $A_surf_o * $tw * $rho_Al * 1.15
$m_tank_f  = $A_surf_f * $tw * $rho_Al * 1.15

# Regulated Helium COPV estimate (30 MPa initial pressure)
$R_He      = 2077.0
$k_He      = 1.667
$P_copv    = 30.0
$T_He_o    = 180.0
$T_He_f    = 260.0
$m_He_o    = ($P_tank * 1e6 * ($Vo_tank / 1000.0)) / ($R_He * $T_He_o) * ($k_He / (1.0 - $P_tank / $P_copv))
$m_He_f    = ($P_tank * 1e6 * ($Vf_tank / 1000.0)) / ($R_He * $T_He_f) * ($k_He / (1.0 - $P_tank / $P_copv))
$m_He_tot  = $m_He_o + $m_He_f
$V_copv_L  = ($m_He_tot * $R_He * 293.0) / ($P_copv * 1e6) * 1000.0

$m0_25     = $mp_load + $ms_p1 + $mpay
$TW0_25    = $F / ($m0_25 * [Phase2Calc]::G0)

$m0_20_status = if ($m0_20 -le 100.0) { "PASS" } else { "EXCEEDS 100 kg" }
$m0_25_status = if ($m0_25 -le 100.0) { "PASS" } else { "EXCEEDS 100 kg" }
$tw_25_status = if ($TW0_25 -ge 5.0)  { "PASS" } else { "BELOW 5.0" }

Write-Output "=== CHAMBER PRESSURE JUSTIFICATION (2.0 MPa Nominal vs. 2.5 MPa Design) ==="
Write-Output ("  At 2.0 MPa: Isp_del = {0:F2} s | mp_load (+2% res) = {1:F2} kg | m0 = {2:F2} kg ({3}) | T/W0 = {4:F3}" -f $sel.Isp_del_20, $mp_load_20, $m0_20, $m0_20_status, $TW0_20)
Write-Output ("  At 2.5 MPa: Isp_del = {0:F2} s | mp_load (+2% res) = {1:F2} kg | m0 = {2:F2} kg ({3}) | T/W0 = {4:F3} ({5})" -f $sel.Isp_del_25, $mp_load, $m0_25, $m0_25_status, $TW0_25, $tw_25_status)
Write-Output ""
Write-Output "=== SELECTED ENGINE PROPELLANT & TANK SIZING: LOX / RP-1 (r = 2.25, Pc = 2.5 MPa) ==="
Write-Output ("  Delivered SL Isp = {0:F2} s | Total mdot = {1:F4} kg/s | Ae/At = {2:F3}" -f $sel.Isp_del_25, $sel.mdot_25, $sel.eps_25)
Write-Output ("  LOX: mdot_o = {0:F4} kg/s | usable = {1:F2} kg | +2% res = {2:F2} kg | loaded = {3:F2} kg" -f $sel.mdot_o_25, $mo_usable, $mo_res, $mo_load)
Write-Output ("  RP1: mdot_f = {0:F4} kg/s | usable = {1:F2} kg | +2% res = {2:F2} kg | loaded = {3:F2} kg" -f $sel.mdot_f_25, $mf_usable, $mf_res, $mf_load)
Write-Output ("  TOT: usable = {0:F2} kg | residuals = {1:F2} kg | loaded = {2:F2} kg" -f $mp_usable, ($mo_res+$mf_res), $mp_load)
Write-Output ("  LOX Volume: liq = {0:F2} L | +10% ullage = {1:F2} L | tank vol = {2:F2} L" -f $Vo_liq, $Vo_ull, $Vo_tank)
Write-Output ("  RP1 Volume: liq = {0:F2} L | +7% ullage  = {1:F2} L | tank vol = {2:F2} L" -f $Vf_liq, $Vf_ull, $Vf_tank)
Write-Output ("  Total Internal Tank Volume = {0:F2} L ({1:F5} m^3)" -f $V_tot, ($V_tot/1000.0))
Write-Output ("  Tank MEOP = {0:F2} MPa | Di = {1:F3} m | tw = {2:F1} mm | Do = {3:F3} m" -f $P_tank, $Di, ($tw*1000), $Do)
Write-Output ("  6061-T6 Hoop Stress = {0:F1} MPa | SF_yield = {1:F2} | SF_ult = {2:F2}" -f $sigma_hoop, $SF_yield, $SF_ult)
Write-Output ("  LOX Tank: L_cyl = {0:F3} m | L_total = {1:F3} m | est shell mass = {2:F2} kg" -f $L_cyl_o, $L_tot_o, $m_tank_o)
Write-Output ("  RP1 Tank: L_cyl = {0:F3} m | L_total = {1:F3} m | est shell mass = {2:F2} kg" -f $L_cyl_f, $L_tot_f, $m_tank_f)
Write-Output ("  Combined Tank Length = {0:F3} m | Combined Tank Mass = {1:F2} kg" -f ($L_tot_o + $L_tot_f), ($m_tank_o + $m_tank_f))
Write-Output ("  Regulated Helium (30 MPa COPV): m_He = {0:F3} kg (LOX:{1:F3}, RP1:{2:F3}) | COPV vol = {3:F2} L" -f $m_He_tot, $m_He_o, $m_He_f, $V_copv_L)

# Export CSV summary
$csvPath = Join-Path $ProjectDir "phase2_trade_study.csv"
$sw = New-Object System.IO.StreamWriter($csvPath)
$sw.WriteLine("Candidate,r_peak,r_design,T1_des_K,k_eff,cstar_ref_ms,Isp_th_ref_s,Isp_del_20MPa_s,Isp_del_25MPa_s,rho_bulk_kgm3,Density_Isp_25MPa_s,mdot_25MPa_kgs,mp_usable_25MPa_kg,V_liq_25MPa_L,Weighted_Score,Alt_Weighted_Score")
foreach ($c in $cands) {
    $sw.WriteLine(("{0},{1:F2},{2:F2},{3:F0},{4:F2},{5:F1},{6:F1},{7:F2},{8:F2},{9:F1},{10:F1},{11:F4},{12:F2},{13:F2},{14:F3},{15:F3}" -f `
        $c.Name, $c.r_peak, $c.r_design, $c.T1_des, $c.k_eff, $c.cstar_ref, $c.Isp_th_ref, $c.Isp_del_20, $c.Isp_del_25, `
        $c.rho_bulk, $c.Id_del_25, $c.mdot_25, $c.mp_usable_25, $c.Vol_liq_25_L, $c.WeightedScore, $c.AltWeightedScore))
}
$sw.Close()

$pTradeProj = Join-Path $ProjectDir "phase2_propellant_trade_study.png"
$pTankProj  = Join-Path $ProjectDir "phase2_tank_sizing_layout.png"
$pTradeArt  = Join-Path $ArtifactDir "phase2_propellant_trade_study.png"
$pTankArt   = Join-Path $ArtifactDir "phase2_tank_sizing_layout.png"

[Phase2Calc]::PlotTradeStudy($cands, $critNames, $wMain, $pTradeProj)
[Phase2Calc]::PlotTankSizing($Di, $tw, $Do, $L_tot_o, $L_cyl_o, $Vo_liq, $Vo_ull, $mo_load, $L_tot_f, $L_cyl_f, $Vf_liq, $Vf_ull, $mf_load, $P_tank, $SF_yield, $pTankProj)
Copy-Item $pTradeProj $pTradeArt -Force
Copy-Item $pTankProj  $pTankArt  -Force

Write-Output ""
Write-Output "Saved Phase 2 CSV and PNG plots to $ProjectDir and $ArtifactDir"
