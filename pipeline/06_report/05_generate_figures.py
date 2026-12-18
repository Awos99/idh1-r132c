"""Generate five standalone TikZ figures from the study tables.

The default output directory is results/figures/src/. Use --output-dir to
select another directory for the generated TeX sources.

Figures produced:
  1. ``fig4_enrichment_and_seeds.tex``  -- ChEMBL R132C benchmark + 3-seed scatter
  2. ``fig4_screening_funnel_wt.tex``   -- Screening funnel + WT 1T0L selectivity
  3. ``fig4_boltz_vs_md.tex``           -- Steered Boltz-2 relaxation & ivosidenib rescue
  4. ``fig4_md_quadrant_and_traces.tex``-- 22-drug MD quadrant + 0-25 ns RMSD curves
  5. ``fig4_paediatric_age_and_funnel.tex`` -- Paediatric <12 y age strip + funnel

Usage::

    uv run python pipeline/06_report/05_generate_figures.py
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.run import Run  # noqa: E402

STAGE = "06_report"
DEFAULT_OUTPUT = paths.FIGURES / "src"

HEADER = r"""\documentclass{article}
\usepackage[paperwidth=%(w)scm,paperheight=%(h)scm,margin=0pt]{geometry}
\usepackage{tikz}
\usepackage{xcolor}
\pagestyle{empty}
\setlength{\parindent}{0pt}

\definecolor{go1}{HTML}{010073}
\definecolor{go2}{HTML}{007B8A}
\definecolor{amber}{HTML}{A85E00}
\definecolor{pecred}{HTML}{B8292F}
\definecolor{slate}{HTML}{5C8AA8}

\begin{document}
\begin{tikzpicture}[x=1cm,y=1cm,font=\sffamily]
\useasboundingbox (0,0) rectangle (%(w)s,%(h)s);
"""

FOOTER = r"""\end{tikzpicture}
\end{document}
"""


def tex_esc(s: str) -> str:
    return s.replace("_", r"\_").replace("&", r"\&").replace("%", r"\%")


def build_fig1_enrichment_and_seeds() -> str:
    # Read enrichment metrics (vs_library_decoys)
    with open(paths.TABLES / "validation_enrichment_metrics.csv", newline="", encoding="utf-8") as fh:
        enr = [r for r in csv.DictReader(fh) if r["benchmark"] == "vs_library_decoys"]
    enr.sort(key=lambda r: float(r["bedroc_20"]), reverse=True)

    labels = {
        "consensus_cs_cv": r"\textbf{Consensus (CNNscore + CNN\_VS)}",
        "cnn_score": "CNNscore (pose quality)",
        "cnn_vs": r"CNN\_VS (pose $\times$ affinity)",
        "consensus_cs_vina": "Consensus (CNNscore + Vina)",
        "cnn_affinity": "CNNaffinity (predicted affinity)",
        "vina_neg": "Classical Vina (empirical)",
    }

    with open(paths.TABLES / "validation_seed_variance.csv", newline="", encoding="utf-8") as fh:
        seeds = list(csv.DictReader(fh))

    lines = [HEADER % {"w": "15.6", "h": "6.8"}]

    # Panel (a) title
    lines.append(r"\node[anchor=west,font=\sffamily\scriptsize\bfseries,text=go1] at (0.25,6.45) {(a) ChEMBL R132C enrichment (50 actives vs.\ 496 decoys)};")

    # Panel (a) bars: x from 4.30 to 7.90 (width 3.6 cm for BEDROC20 up to 0.60)
    x0, bw_max = 4.30, 3.30
    for gx_val in [0.0, 0.2, 0.4, 0.6]:
        gx = x0 + bw_max * (gx_val / 0.6)
        lines.append(f"\\draw[black!12,line width=0.4pt] ({gx:.2f},1.05) -- ({gx:.2f},5.95);")
        lines.append(f"\\node[anchor=north,font=\\sffamily\\tiny,text=black!60] at ({gx:.2f},1.00) {{{gx_val:.1f}}};")
    lines.append(f"\\draw[black!35,line width=0.6pt] ({x0:.2f},1.05) -- ({x0:.2f},5.95);")
    lines.append(r"\node[anchor=north,font=\sffamily\tiny,text=black!70] at (5.95,0.62) {BEDROC ($\alpha=20$)};")
    lines.append(r"\node[anchor=west,font=\sffamily\tiny\bfseries,text=black!65] at (8.05,6.08) {EF 1\%};")

    ys = [5.55, 4.75, 3.95, 3.15, 2.35, 1.55]
    for r, y in zip(enr, ys):
        sc = r["score"]
        bed = float(r["bedroc_20"])
        ef1 = float(r["ef_1pct"])
        bw = bw_max * (bed / 0.6)
        col = "go2" if sc == "consensus_cs_cv" else ("pecred" if sc == "vina_neg" else "go1!75")
        lines.append(f"\\node[anchor=east,font=\\sffamily\\tiny,text=black!85] at (4.18,{y:.2f}) {{{labels.get(sc, tex_esc(sc))}}};")
        lines.append(f"\\fill[{col},rounded corners=1.2pt] ({x0:.2f},{y-0.22:.2f}) rectangle ({x0+bw:.2f},{y+0.22:.2f});")
        lines.append(f"\\node[anchor=west,font=\\sffamily\\tiny\\bfseries,text=black!85] at ({x0+bw+0.08:.2f},{y:.2f}) {{{bed:.3f}}};")
        ef_col = "pecred" if ef1 == 0 else ("go2" if sc == "consensus_cs_cv" else "black!80")
        lines.append(f"\\node[anchor=west,font=\\sffamily\\tiny\\bfseries,text={ef_col}] at (8.05,{y:.2f}) {{{ef1:.2f}$\\times$}};")

    # Divider
    lines.append(r"\draw[black!18,line width=0.5pt] (9.15,0.45) -- (9.15,6.55);")

    # Panel (b) seed scatter: Seed 0 vs Seed 1 CNNscore (range 0.55 to 1.00)
    lines.append(r"\node[anchor=west,font=\sffamily\scriptsize\bfseries,text=go1] at (9.45,6.45) {(b) 3-seed Monte Carlo scatter (50 drugs)};")
    px0, py0, pw, ph = 10.25, 1.15, 4.85, 4.75
    vmin, vmax = 0.55, 1.00
    lines.append(f"\\draw[black!35,line width=0.6pt] ({px0:.2f},{py0:.2f}) rectangle ({px0+pw:.2f},{py0+ph:.2f});")
    for tv in [0.6, 0.7, 0.8, 0.9, 1.0]:
        f = (tv - vmin) / (vmax - vmin)
        tx = px0 + f * pw
        ty = py0 + f * ph
        lines.append(f"\\draw[black!10,line width=0.35pt] ({tx:.2f},{py0:.2f}) -- ({tx:.2f},{py0+ph:.2f});")
        lines.append(f"\\draw[black!10,line width=0.35pt] ({px0:.2f},{ty:.2f}) -- ({px0+pw:.2f},{ty:.2f});")
        lines.append(f"\\node[anchor=north,font=\\sffamily\\tiny,text=black!60] at ({tx:.2f},{py0-0.06:.2f}) {{{tv:.1f}}};")
        lines.append(f"\\node[anchor=east,font=\\sffamily\\tiny,text=black!60] at ({px0-0.06:.2f},{ty:.2f}) {{{tv:.1f}}};")
    # Diagonal y=x
    lines.append(f"\\draw[black!40,dashed,line width=0.55pt] ({px0:.2f},{py0:.2f}) -- ({px0+pw:.2f},{py0+ph:.2f});")
    lines.append(r"\node[anchor=north,font=\sffamily\tiny,text=black!70] at (12.68,0.62) {Seed 0 CNNscore};")
    lines.append(r"\node[anchor=south,rotate=90,font=\sffamily\tiny,text=black!70] at (9.62,3.52) {Seed 1 CNNscore};")

    for r in seeds:
        s0 = max(vmin, min(vmax, float(r["cnn_s0"])))
        s1 = max(vmin, min(vmax, float(r["cnn_s1"])))
        sd = float(r["cnn_sd"])
        cx = px0 + (s0 - vmin) / (vmax - vmin) * pw
        cy = py0 + (s1 - vmin) / (vmax - vmin) * ph
        col = "pecred" if sd > 0.08 else ("amber" if sd > 0.03 else "go1")
        lines.append(f"\\fill[{col},opacity=0.8] ({cx:.2f},{cy:.2f}) circle (1.5pt);")

    lines.append(r"\node[rounded corners=2pt,draw=amber!70,fill=amber!8,align=left,font=\sffamily\tiny,text=black!85,inner sep=3pt,anchor=north west] at (10.42,5.75) {\textbf{450 GNINA runs (3 seeds)}\\Median SD = 0.0138 ($\approx$28$\times$ rank gap)\\Spearman $\rho$ = 0.461 / 0.525\\$\Rightarrow$ Top 100 is a candidate pool};")

    lines.append(FOOTER)
    return "\n".join(lines)


def build_fig2_screening_funnel_wt() -> str:
    with open(paths.TABLES / "screen_wt_counterdock.csv", newline="", encoding="utf-8") as fh:
        wt_rows = list(csv.DictReader(fh))
    by_name = {r["pref_name"].upper(): r for r in wt_rows}

    lines = [HEADER % {"w": "15.6", "h": "6.6"}]

    # Panel (a) Screening Funnel
    lines.append(r"\node[anchor=west,font=\sffamily\scriptsize\bfseries,text=go1] at (0.25,6.25) {(a) Screening attrition funnel (2,066 drugs $\to$ 100 shortlist)};")
    steps = [
        ("1. Docked library (3 pockets)", 2066, "go1!55", "15,190 runs"),
        ("2. Deep quality check depth", 400, "go1!70", "$-1{,}666$ lower score"),
        ("3. Valid 3D pose (PoseBusters)", 399, "go1!80", "$-1$ invalid geometry"),
        ("4. Allosteric pocket (4.5 \\AA)", 375, "go1!90", "$-24$ outside pocket"),
        ("5. Anchored ($\\ge$12 contacts)", 369, "go1", "$-6$ too few contacts"),
        ("\\textbf{6. Official shortlist pool}", 100, "go2", "$-269$ below top 100"),
    ]
    x0, maxw = 3.95, 3.05
    import math
    max_log = math.log10(2067)
    ys = [5.50, 4.65, 3.80, 2.95, 2.10, 1.25]
    for (lbl, n, col, drop), y in zip(steps, ys):
        bw = max(0.35, maxw * (math.log10(n + 1) / max_log))
        lines.append(f"\\node[anchor=east,font=\\sffamily\\tiny,text=black!85] at (3.85,{y:.2f}) {{{lbl}}};")
        lines.append(f"\\fill[{col},rounded corners=1.2pt] ({x0:.2f},{y-0.23:.2f}) rectangle ({x0+bw:.2f},{y+0.23:.2f});")
        lines.append(f"\\node[anchor=west,font=\\sffamily\\tiny\\bfseries,text=black!85] at ({x0+bw+0.08:.2f},{y+0.08:.2f}) {{{n:,}}};")
        lines.append(f"\\node[anchor=west,font=\\sffamily\\tiny,text=pecred!85] at ({x0+bw+0.08:.2f},{y-0.14:.2f}) {{{drop}}};")

    # Divider
    lines.append(r"\draw[black!18,line width=0.5pt] (9.10,0.45) -- (9.10,6.35);")

    # Panel (b) Mutant vs WT 1T0L Vina selectivity
    lines.append(r"\node[anchor=west,font=\sffamily\scriptsize\bfseries,text=go1] at (9.35,6.25) {(b) Mutant vs.\ WT IDH1 (\texttt{1T0L}) Vina energy};")
    # x axis from -15 to +45 kcal/mol -> px0=11.10 to 15.25 (width 4.15)
    px0, pw = 11.10, 4.15
    vmin, vmax = -15.0, 45.0
    xzero = px0 + (0.0 - vmin) / (vmax - vmin) * pw
    lines.append(f"\\draw[black!45,dashed,line width=0.6pt] ({xzero:.2f},1.05) -- ({xzero:.2f},5.80);")
    lines.append(f"\\node[anchor=south,font=\\sffamily\\tiny,text=black!65] at ({xzero:.2f},5.82) {{0 (clash)}};")
    for tv in [-15, 0, 15, 30, 45]:
        tx = px0 + (tv - vmin) / (vmax - vmin) * pw
        lines.append(f"\\draw[black!12,line width=0.35pt] ({tx:.2f},1.05) -- ({tx:.2f},5.80);")
        lines.append(f"\\node[anchor=north,font=\\sffamily\\tiny,text=black!60] at ({tx:.2f},0.98) {{{tv:+d}}};")
    lines.append(r"\node[anchor=north,font=\sffamily\tiny,text=black!70] at (13.18,0.58) {Vina affinity (kcal/mol; positive = steric clash)};")

    items = [
        ("Ivosidenib (ctrl)", float(by_name["IVOSIDENIB"]["mut_vina_kcal"]), float(by_name["IVOSIDENIB"]["wt_vina_kcal"])),
        ("Vorasidenib (ctrl)", float(by_name["VORASIDENIB"]["mut_vina_kcal"]), float(by_name["VORASIDENIB"]["wt_vina_kcal"])),
        ("Olutasidenib (ctrl)", float(by_name["OLUTASIDENIB"]["mut_vina_kcal"]), float(by_name["OLUTASIDENIB"]["wt_vina_kcal"])),
        ("Median (100 drugs)", -8.40, 6.49),
    ]
    y_wt = [5.15, 4.05, 2.95, 1.85]
    for (lbl, mv, wv), y in zip(items, y_wt):
        xm = px0 + (mv - vmin) / (vmax - vmin) * pw
        xw = px0 + (min(vmax, wv) - vmin) / (vmax - vmin) * pw
        lines.append(f"\\node[anchor=east,font=\\sffamily\\tiny,text=black!85] at (11.00,{y:.2f}) {{{lbl}}};")
        lines.append(f"\\draw[black!40,line width=1.1pt] ({xm:.2f},{y:.2f}) -- ({xw:.2f},{y:.2f});")
        lines.append(f"\\fill[go2] ({xm:.2f},{y:.2f}) circle (2.3pt);")
        lines.append(f"\\fill[pecred] ({xw:.2f},{y:.2f}) circle (2.3pt);")
        lines.append(f"\\node[anchor=south,font=\\sffamily\\tiny,text=go2] at ({xm:.2f},{y+0.12:.2f}) {{{mv:.1f}}};")
        lines.append(f"\\node[anchor=south,font=\\sffamily\\tiny,text=pecred] at ({xw:.2f},{y+0.12:.2f}) {{+{wv:.1f}}};")

    # Legend
    lines.append(r"\fill[go2] (9.55,1.22) circle (2.0pt); \node[anchor=west,font=\sffamily\tiny] at (9.68,1.22) {Mutant pocket};")
    lines.append(r"\fill[pecred] (12.15,1.22) circle (2.0pt); \node[anchor=west,font=\sffamily\tiny] at (12.28,1.22) {Healthy WT \texttt{1T0L} (rejected)};")

    lines.append(FOOTER)
    return "\n".join(lines)


def build_fig3_boltz_vs_md() -> str:
    with open(paths.TABLES / "boltz_steered_ablation.csv", newline="", encoding="utf-8") as fh:
        b_rows = list(csv.DictReader(fh))
    b_map = {r["pref_name"].upper(): r for r in b_rows}
    with open(paths.TABLES / "phase2_md_summary.csv", newline="", encoding="utf-8") as fh:
        m_rows = list(csv.DictReader(fh))
    m_map = {r["pref_name"].upper(): r for r in m_rows}

    lines = [HEADER % {"w": "15.6", "h": "6.4"}]

    # Panel (a) Steered Boltz-2 controls + PoseBusters bar
    lines.append(r"\node[anchor=west,font=\sffamily\scriptsize\bfseries,text=go1] at (0.25,6.05) {(a) Steered Boltz-2 binder probability ($n=23$, matched pocket)};")
    sel = [
        ("Vorasidenib (IDH1 ctrl)", "VORASIDENIB", "go1"),
        ("Olutasidenib (IDH1 ctrl)", "OLUTASIDENIB", "go1"),
        ("Amlodipine (paed $<$12 y)", "AMLODIPINE", "amber"),
        ("Enasidenib (IDH2 weak ctrl)", "ENASIDENIB", "slate"),
        ("Valacyclovir (paed $<$12 y)", "VALACYCLOVIR", "amber"),
        ("\\textbf{Ivosidenib (IDH1 ctrl, \\#23)}", "IVOSIDENIB", "pecred"),
    ]
    x0, bw_max = 4.35, 3.30
    for tv in [0.0, 0.25, 0.5, 0.75, 1.0]:
        gx = x0 + bw_max * tv
        lines.append(f"\\draw[black!12,line width=0.4pt] ({gx:.2f},1.05) -- ({gx:.2f},5.60);")
        lines.append(f"\\node[anchor=north,font=\\sffamily\\tiny,text=black!60] at ({gx:.2f},0.98) {{{tv:.2f}}};")
    lines.append(f"\\draw[black!35,line width=0.6pt] ({x0:.2f},1.05) -- ({x0:.2f},5.60);")
    lines.append(r"\node[anchor=north,font=\sffamily\tiny,text=black!70] at (6.00,0.58) {Steered Boltz-2 $p_{\mathrm{binder}}$ (5 diffusion samples)};")

    ys = [5.20, 4.45, 3.70, 2.95, 2.20, 1.45]
    for (lbl, key, col), y in zip(sel, ys):
        p = float(b_map[key]["steered_p_binder"])
        rk = b_map[key]["steered_boltz_rank"]
        bw = max(0.08, bw_max * p)
        lines.append(f"\\node[anchor=east,font=\\sffamily\\tiny,text=black!85] at (4.22,{y:.2f}) {{{lbl}}};")
        lines.append(f"\\fill[{col},rounded corners=1.2pt] ({x0:.2f},{y-0.21:.2f}) rectangle ({x0+bw:.2f},{y+0.21:.2f});")
        lines.append(f"\\node[anchor=west,font=\\sffamily\\tiny\\bfseries,text=black!85] at ({x0+bw+0.08:.2f},{y:.2f}) {{{p:.3f} (\\#{rk})}};")

    # Divider
    lines.append(r"\draw[black!18,line width=0.5pt] (9.15,0.45) -- (9.15,6.15);")

    # Panel (b) OpenMM relaxation + MD rescue comparison
    lines.append(r"\node[anchor=west,font=\sffamily\scriptsize\bfseries,text=go1] at (9.40,6.05) {(b) Geometry relaxation \& 25 ns MD rescue};")

    # Top sub-box: PoseBusters 7/23 -> 23/23
    lines.append(r"\node[anchor=west,font=\sffamily\tiny\bfseries,text=black!75] at (9.45,5.50) {Boltz-2 PoseBusters validity (0.23--0.63 \AA\ shift):};")
    lines.append(r"\node[anchor=east,font=\sffamily\tiny] at (11.20,5.02) {Raw Boltz-2};")
    lines.append(r"\fill[pecred!80,rounded corners=1pt] (11.30,4.86) rectangle (12.40,5.18);")
    lines.append(r"\node[anchor=west,font=\sffamily\tiny\bfseries] at (12.50,5.02) {7 / 23 (30\%)};")
    lines.append(r"\node[anchor=east,font=\sffamily\tiny] at (11.20,4.52) {+ OpenMM relax};")
    lines.append(r"\fill[go2,rounded corners=1pt] (11.30,4.36) rectangle (14.90,4.68);")
    lines.append(r"\node[anchor=east,font=\sffamily\tiny\bfseries,text=white] at (14.80,4.52) {23 / 23 (100\%)};")

    # Bottom sub-box: 25 ns MD MM-GBSA on the same controls & picks
    lines.append(r"\node[anchor=west,font=\sffamily\tiny\bfseries,text=black!75] at (9.45,3.88) {25 ns explicit-solvent MD MM-GBSA (kcal/mol):};")
    md_sel = [
        ("Ivosidenib (ctrl)", "IVOSIDENIB", "go2"),
        ("Olutasidenib (ctrl)", "OLUTASIDENIB", "go2"),
        ("Amlodipine ($<$12 y)", "AMLODIPINE", "amber"),
        ("Valacyclovir ($<$12 y)", "VALACYCLOVIR", "amber"),
        ("Vorasidenib (ctrl)", "VORASIDENIB", "go1!70"),
    ]
    mx0, mbw = 11.45, 3.10
    yms = [3.40, 2.82, 2.24, 1.66, 1.08]
    for (lbl, key, col), y in zip(md_sel, yms):
        dg = abs(float(m_map[key]["mmgbsa_10_25ns_mean_kcal"]))
        rmsd = float(m_map[key]["lig_rmsd_10_25ns_mean"])
        bw = mbw * (dg / 60.0)
        lines.append(f"\\node[anchor=east,font=\\sffamily\\tiny,text=black!85] at (11.35,{y:.2f}) {{{lbl}}};")
        lines.append(f"\\fill[{col},rounded corners=1pt] ({mx0:.2f},{y-0.17:.2f}) rectangle ({mx0+bw:.2f},{y+0.17:.2f});")
        lines.append(f"\\node[anchor=west,font=\\sffamily\\tiny\\bfseries,text=black!85] at ({mx0+bw+0.06:.2f},{y:.2f}) {{$-${dg:.1f} ({rmsd:.2f}\\AA)}};")

    lines.append(FOOTER)
    return "\n".join(lines)


def build_fig4_md_quadrant_and_traces() -> str:
    with open(paths.TABLES / "phase2_md_summary.csv", newline="", encoding="utf-8") as fh:
        md_rows = list(csv.DictReader(fh))
    with open(paths.TABLES / "phase2_md_timeseries.csv", newline="", encoding="utf-8") as fh:
        ts_rows = list(csv.DictReader(fh))
    ts_by_name: dict[str, list[tuple[float, float]]] = {}
    for r in ts_rows:
        ts_by_name.setdefault(r["pref_name"].upper(), []).append((float(r["time_ns"]), float(r["lig_rmsd_A"])))

    lines = [HEADER % {"w": "15.6", "h": "7.2"}]

    # Panel (a): 22-drug Quadrant Plot (X: RMSD 0..8 A, Y: MM-GBSA -65..-15 kcal/mol, stronger UP)
    lines.append(r"\node[anchor=west,font=\sffamily\scriptsize\bfseries,text=go1] at (0.25,6.85) {(a) 22-drug MD stability vs.\ energy (10--25 ns)};")
    px0, py0, pw, ph = 1.05, 1.15, 6.45, 5.20
    xmin, xmax = 0.0, 8.0
    ymin, ymax = -15.0, -65.0  # -65 at top!

    def sx(v: float) -> float:
        return px0 + (v - xmin) / (xmax - xmin) * pw

    def sy(v: float) -> float:
        return py0 + (v - ymin) / (ymax - ymin) * ph

    # Sweet spot shaded (RMSD <= 2.5 and MM-GBSA <= -30)
    lines.append(f"\\fill[go2!10] ({sx(0):.2f},{sy(-30):.2f}) rectangle ({sx(2.5):.2f},{sy(-65):.2f});")
    lines.append(f"\\node[anchor=north west,font=\\sffamily\\tiny\\bfseries,text=go2] at ({sx(0.1):.2f},{sy(-64.2):.2f}) {{Stable \\& tight}};")
    # Unstable zone (>4.0 A)
    lines.append(f"\\fill[pecred!8] ({sx(4.0):.2f},{sy(-15):.2f}) rectangle ({sx(8.0):.2f},{sy(-65):.2f});")
    lines.append(f"\\node[anchor=north east,font=\\sffamily\\tiny\\bfseries,text=pecred] at ({sx(7.9):.2f},{sy(-64.2):.2f}) {{Unstable ($>$4 \\AA)}};")

    # Frame & grid
    lines.append(f"\\draw[black!35,line width=0.6pt] ({px0:.2f},{py0:.2f}) rectangle ({px0+pw:.2f},{py0+ph:.2f});")
    lines.append(f"\\draw[amber,dashed,line width=0.65pt] ({sx(2.5):.2f},{py0:.2f}) -- ({sx(2.5):.2f},{py0+ph:.2f});")
    for xv in [0, 2, 4, 6, 8]:
        lines.append(f"\\node[anchor=north,font=\\sffamily\\tiny,text=black!60] at ({sx(xv):.2f},{py0-0.06:.2f}) {{{xv} \\AA}};")
    for yv in [-20, -30, -40, -50, -60]:
        lines.append(f"\\draw[black!10,line width=0.35pt] ({px0:.2f},{sy(yv):.2f}) -- ({px0+pw:.2f},{sy(yv):.2f});")
        lines.append(f"\\node[anchor=east,font=\\sffamily\\tiny,text=black!60] at ({px0-0.06:.2f},{sy(yv):.2f}) {{{yv}}};")
    lines.append(r"\node[anchor=north,font=\sffamily\tiny,text=black!70] at (4.28,0.62) {Equilibrated ligand RMSD (10--25 ns, \AA)};")
    lines.append(r"\node[anchor=south,rotate=90,font=\sffamily\tiny,text=black!70] at (0.40,3.75) {MM-GBSA $\Delta G$ (kcal/mol)};")

    label_offsets = {
        "BOSUTINIB": ("west", 0.10, 0.06),
        "IVOSIDENIB": ("west", 0.10, 0.08),
        "OLUTASIDENIB": ("west", 0.10, 0.12),
        "ERTUGLIFLOZIN": ("west", 0.10, -0.14),
        "PANTOPRAZOLE": ("east", -0.08, -0.14),
        "AMLODIPINE": ("west", 0.10, -0.04),
        "VALACYCLOVIR": ("west", 0.10, -0.12),
        "VORASIDENIB": ("west", 0.10, 0.00),
        "FAMOTIDINE": ("west", 0.10, 0.04),
        "PRIMAQUINE": ("east", -0.10, 0.12),
    }

    for r in md_rows:
        name = r["pref_name"].upper()
        x = float(r["lig_rmsd_10_25ns_mean"])
        y = float(r["mmgbsa_10_25ns_mean_kcal"])
        coh = r["cohort"]
        col = "go1" if coh == "approved_control" else ("amber" if coh == "secondary_paediatric_sub12" else "go2")
        rad = "2.2pt" if coh != "primary_blind_go2" else "1.7pt"
        lines.append(f"\\fill[{col},opacity=0.9] ({sx(x):.2f},{sy(y):.2f}) circle ({rad});")
        if name in label_offsets:
            anc, dx, dy = label_offsets[name]
            lines.append(f"\\node[anchor={anc},font=\\sffamily\\tiny,text=black!85] at ({sx(x)+dx:.2f},{sy(y)+dy:.2f}) {{{name.capitalize()}}};")

    # Legend
    lines.append(r"\fill[go1] (1.10,0.22) circle (2pt); \node[anchor=west,font=\sffamily\tiny] at (1.22,0.22) {Control (3)};")
    lines.append(r"\fill[go2] (2.95,0.22) circle (2pt); \node[anchor=west,font=\sffamily\tiny] at (3.07,0.22) {Blind oral (15)};")
    lines.append(r"\fill[amber] (5.10,0.22) circle (2pt); \node[anchor=west,font=\sffamily\tiny] at (5.22,0.22) {Paed $<$12 y (4)};")

    # Divider
    lines.append(r"\draw[black!18,line width=0.5pt] (7.85,0.45) -- (7.85,6.95);")

    # Panel (b): 0-25 ns RMSD trajectories for 7 key drugs
    lines.append(r"\node[anchor=west,font=\sffamily\scriptsize\bfseries,text=go1] at (8.10,6.85) {(b) 0--25 ns RMSD trajectories (7 key drugs)};")
    tx0, ty0, tw, th = 8.95, 1.15, 6.25, 5.20
    tmax, rmax = 25.0, 8.5

    def st(t: float) -> float:
        return tx0 + (t / tmax) * tw

    def sr(r: float) -> float:
        return ty0 + (min(rmax, r) / rmax) * th

    # Equilibrated 10-25 ns shaded window
    lines.append(f"\\fill[go2!8] ({st(10):.2f},{ty0:.2f}) rectangle ({st(25):.2f},{ty0+th:.2f});")
    lines.append(f"\\node[anchor=north,font=\\sffamily\\tiny,text=go2] at ({st(17.5):.2f},{ty0+th-0.08:.2f}) {{10--25 ns analysis window}};")
    lines.append(f"\\draw[black!35,line width=0.6pt] ({tx0:.2f},{ty0:.2f}) rectangle ({tx0+tw:.2f},{ty0+th:.2f});")
    lines.append(f"\\draw[amber,dashed,line width=0.65pt] ({tx0:.2f},{sr(2.5):.2f}) -- ({tx0+tw:.2f},{sr(2.5):.2f});")
    lines.append(f"\\node[anchor=south west,font=\\sffamily\\tiny,text=amber] at ({tx0+0.08:.2f},{sr(2.5)+0.04:.2f}) {{2.5 \\AA\\ guide}};")

    for tv in [0, 5, 10, 15, 20, 25]:
        lines.append(f"\\node[anchor=north,font=\\sffamily\\tiny,text=black!60] at ({st(tv):.2f},{ty0-0.06:.2f}) {{{tv} ns}};")
    for rv in [0, 2, 4, 6, 8]:
        lines.append(f"\\draw[black!10,line width=0.35pt] ({tx0:.2f},{sr(rv):.2f}) -- ({tx0+tw:.2f},{sr(rv):.2f});")
        lines.append(f"\\node[anchor=east,font=\\sffamily\\tiny,text=black!60] at ({tx0-0.06:.2f},{sr(rv):.2f}) {{{rv} \\AA}};")
    lines.append(r"\node[anchor=north,font=\sffamily\tiny,text=black!70] at (12.08,0.62) {Simulation time (ns)};")
    lines.append(r"\node[anchor=south,rotate=90,font=\sffamily\tiny,text=black!70] at (8.32,3.75) {Ligand heavy-atom RMSD (\AA)};")

    traces = [
        ("PRIMAQUINE", "pecred", "0.95pt", "Primaquine (7.3\\AA)"),
        ("FAMOTIDINE", "pecred!65!amber", "0.95pt", "Famotidine (4.8\\AA)"),
        ("AMLODIPINE", "amber", "0.95pt", "Amlodipine (2.3\\AA)"),
        ("VALACYCLOVIR", "amber!70!black", "0.85pt", "Valacyclovir (2.2\\AA)"),
        ("IVOSIDENIB", "go1", "0.95pt", "Ivosidenib (2.1\\AA)"),
        ("OLUTASIDENIB", "go1!60!go2", "0.95pt", "Olutasidenib (1.3\\AA)"),
        ("ERTUGLIFLOZIN", "go2", "1.0pt", "Ertugliflozin (1.1\\AA)"),
    ]
    for name, col, lw, lbl in traces:
        pts = ts_by_name.get(name, [])
        if not pts:
            continue
        # Subsample every 2nd point (50 points) for crisp smooth TikZ path
        coords = " -- ".join(f"({st(t):.2f},{sr(v):.2f})" for t, v in pts[::2])
        lines.append(f"\\draw[{col},line width={lw}] {coords};")

    # Clean white-backed legend box in upper-left so trace lines never collide with labels
    lines.append(r"\fill[white,fill opacity=0.92,draw=black!20,rounded corners=1.5pt] (9.03,4.08) rectangle (11.78,6.28);")
    leg_y = 6.10
    for idx, (_n, col, _lw, lbl) in enumerate(traces):
        y = leg_y - idx * 0.30
        lines.append(f"\\draw[{col},line width=1.1pt] (9.12,{y:.2f}) -- (9.45,{y:.2f}); \\node[anchor=west,font=\\sffamily\\tiny] at (9.50,{y:.2f}) {{{lbl}}};")

    lines.append(FOOTER)
    return "\n".join(lines)


def build_fig5_paediatric_age_and_funnel() -> str:
    with open(paths.TABLES / "report_paediatric_sub12_clinical.csv", newline="", encoding="utf-8") as fh:
        paed = list(csv.DictReader(fh))
    # Sort by min_age_years ascending, then rank
    paed.sort(key=lambda r: (float(r["min_age_years"]), int(r["rank"])))
    with open(paths.TABLES / "phase2_md_summary.csv", newline="", encoding="utf-8") as fh:
        md_map = {r["pref_name"].upper(): r["stability_tier"] for r in csv.DictReader(fh)}

    lines = [HEADER % {"w": "15.6", "h": "8.4"}]

    # Panel (a): Age strip for all 20 <12 y drugs
    lines.append(r"\node[anchor=west,font=\sffamily\scriptsize\bfseries,text=go1] at (0.25,8.08) {(a) All 20 shortlisted drugs FDA-approved below age 12};")
    x0, xw = 3.05, 4.95
    max_age = 18.0

    def sa(age: float) -> float:
        return x0 + (min(max_age, age) / max_age) * xw

    # Red gap <12 y
    lines.append(f"\\fill[pecred!6] ({sa(0):.2f},0.85) rectangle ({sa(12):.2f},7.55);")
    lines.append(f"\\draw[pecred,dashed,line width=0.65pt] ({sa(12):.2f},0.85) -- ({sa(12):.2f},7.55);")
    lines.append(f"\\node[anchor=south east,font=\\sffamily\\tiny,text=pecred] at ({sa(11.8):.2f},7.58) {{No approved IDH1 drug $<$12 y}};")
    for av in [0, 3, 6, 9, 12, 15, 18]:
        lines.append(f"\\draw[black!12,line width=0.35pt] ({sa(av):.2f},0.85) -- ({sa(av):.2f},7.55);")
        lines.append(f"\\node[anchor=north,font=\\sffamily\\tiny,text=black!60] at ({sa(av):.2f},0.80) {{{av}}};")
    lines.append(r"\node[anchor=north,font=\sffamily\tiny,text=black!70] at (5.52,0.42) {FDA-established paediatric age (years)};")

    tier_col = {
        "chronic_plausible": "go2",
        "chronic_major_caveats": "amber",
        "acute_or_procedural_only": "pecred",
        "no_registry_studies": "slate",
    }
    n_p = len(paed)
    for i, r in enumerate(paed):
        y = 7.36 - i * (6.36 / max(1, n_p - 1))
        name = r["pref_name"].upper()
        age = float(r["min_age_years"])
        tier = r["chronic_10yr_tier"]
        col = tier_col.get(tier, "slate")
        md_t = md_map.get(name)
        star = r" $\star$" if (tier == "chronic_plausible" and md_t == "stable") else ""
        nm_txt = f"\\textbf{{{name.capitalize()}{star}}}" if star else name.capitalize()
        lines.append(f"\\node[anchor=east,font=\\sffamily\\tiny,text={'go2' if star else 'black!85'}] at (2.98,{y:.2f}) {{{nm_txt}}};")
        lines.append(f"\\draw[{col},line width={'2.1pt' if star else '1.4pt'},line cap=round] ({sa(age):.2f},{y:.2f}) -- ({sa(18):.2f},{y:.2f});")
        lines.append(f"\\fill[{col}] ({sa(age):.2f},{y:.2f}) circle ({'1.8pt' if star else '1.3pt'});")

    # Divider
    lines.append(r"\draw[black!18,line width=0.5pt] (8.30,0.45) -- (8.30,8.15);")

    # Panel (b): Paediatric <12 y + MD Narrowing Funnel
    lines.append(r"\node[anchor=west,font=\sffamily\scriptsize\bfseries,text=go1] at (8.55,8.08) {(b) Paediatric $<$12 y + 25 ns MD funnel};")
    f_steps = [
        ("1. Step 05 shortlist pool", 100, "go1!65", "starting pool"),
        ("2. Active US FDA label", 72, "go1!80", "$-28$ non-US / withdrawn"),
        ("3. FDA-approved $<$12 y", 20, "go1", "$-52$ adult / $\\ge$12 y only"),
        ("4. Paediatric clinical trials", 19, "go1", "$-1$ zero trials"),
        ("5. Chronic / repeated use", 14, "amber", "$-5$ acute / surgical only"),
        ("6. Chronic daily, no BBW", 4, "go2!80", "$-10$ BBW / organ toxicity"),
        ("\\textbf{7. Confirmed MD stable}", 2, "go2", "$-2$ drift / unstable"),
    ]
    fx0, fmax = 11.10, 1.55
    yfs = [7.30, 6.35, 5.40, 4.45, 3.50, 2.55, 1.60]
    import math
    mlog = math.log10(101)
    for (lbl, n, col, drop), y in zip(f_steps, yfs):
        bw = max(0.28, fmax * (math.log10(n + 1) / mlog))
        lines.append(f"\\node[anchor=east,font=\\sffamily\\tiny,text=black!85] at (11.02,{y:.2f}) {{{lbl}}};")
        lines.append(f"\\fill[{col},rounded corners=1.2pt] ({fx0:.2f},{y-0.23:.2f}) rectangle ({fx0+bw:.2f},{y+0.23:.2f});")
        lines.append(f"\\node[anchor=west,font=\\sffamily\\tiny\\bfseries,text=black!85] at ({fx0+bw+0.07:.2f},{y+0.09:.2f}) {{{n}}};")
        lines.append(f"\\node[anchor=west,font=\\sffamily\\tiny,text=pecred!85] at ({fx0+bw+0.07:.2f},{y-0.13:.2f}) {{{drop}}};")

    # Legend at bottom right (wrapped cleanly inside right margin)
    lines.append(r"\node[rounded corners=2pt,draw=go2,fill=go2!8,align=left,text width=6.60cm,font=\sffamily\tiny,text=black!85,inner sep=3pt,anchor=south west] at (8.55,0.22) {$\star$ \textbf{Final 2 paediatric $<$12 y MD-stable candidates:}\\Amlodipine (age 6+, 2.26 \AA, $-37.7$ kcal/mol) \& Valacyclovir (age 2+, 2.17 \AA, $-30.7$ kcal/mol)};")

    lines.append(FOOTER)
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate the five IDH1 study figures.")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    output = parser.parse_args().output_dir
    with Run(STAGE, "05_generate_figures") as run:
        paths.ensure(output)
        figs = {
            "fig4_enrichment_and_seeds.tex": build_fig1_enrichment_and_seeds(),
            "fig4_screening_funnel_wt.tex": build_fig2_screening_funnel_wt(),
            "fig4_boltz_vs_md.tex": build_fig3_boltz_vs_md(),
            "fig4_md_quadrant_and_traces.tex": build_fig4_md_quadrant_and_traces(),
            "fig4_paediatric_age_and_funnel.tex": build_fig5_paediatric_age_and_funnel(),
        }
        for fname, content in figs.items():
            out = output / fname
            out.write_text(content, encoding="utf-8")
            run.say(f"wrote {out.name} ({len(content):,} bytes)")


if __name__ == "__main__":
    main()
