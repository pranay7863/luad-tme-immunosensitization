"""
Study 2 (Human NSCLC TME): Generate 4 Publication-Grade Figures (300 DPI PNG + SVG)
All figures use portable Path(__file__).resolve() paths and visually clean, colorblind-safe styling.
"""
import json
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec

ROOT = Path(__file__).resolve().parent.parent
STATS = ROOT / "stats"
FIG_DIR = Path(__file__).resolve().parent / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.0,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.2,
    "axes.labelweight": "bold",
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 8.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})

# Load analyzed data
MANIFEST = json.load(open(ROOT / "trackA_manifest.json", encoding="utf-8"))
COHORT = json.load(open(ROOT / "data" / "processed" / "htan_msk_luad_cohort.json", encoding="utf-8"))
pa = [json.loads(l) for l in open(ROOT / "results" / "trackA_partA_malignant_16x8.jsonl", encoding="utf-8") if l.strip()]
pb = [json.loads(l) for l in open(ROOT / "results" / "trackA_partB_tme_cytokines_24.jsonl", encoding="utf-8") if l.strip()]
df_lead = pd.read_csv(STATS / "partA_drug_leaderboard_16x8.csv")
df_pat = pd.read_csv(STATS / "partA_patient_stratification.csv")
df_jac = pd.read_csv(STATS / "partA_16x16_drug_jaccard.csv", index_col=0)
df_pb = pd.read_csv(STATS / "partB_cytokine_antagonism_24.csv")
df_spec = pd.read_csv(STATS / "partA_aspirin_subtracted_specific_hits.csv")

drugs_all = MANIFEST["drug_order"]
patients = MANIFEST["patients_all8"]
by_dp = {(r["condition"], r["donor"]): r for r in pa}

def save_fig(fig, stem: str):
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(FIG_DIR / f"{stem}.svg", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {stem}.png & .svg")

# =============================================================================
# FIGURE 1: Aspirin Specificity Audit + 13-Drug x 9-Axis Real-Patient Heatmap
# =============================================================================
fig = plt.figure(figsize=(14.5, 6.4))
gs = GridSpec(1, 2, width_ratios=[1.0, 1.55], wspace=0.28)

# Panel A: Specificity Scatter (J_vs_Aspirin vs Median Up/Dn Ratio)
axA = fig.add_subplot(gs[0, 0])
j_asp = [float(df_jac.loc[d, "Aspirin"]) for d in drugs_all]
ud_rat = [float(np.median([by_dp[(d, p)]["n_up"] / max(by_dp[(d, p)]["n_down"], 1) for p in patients])) for d in drugs_all]

# Shaded null-drift zone
axA.axvspan(0.18, 1.08, color="#fce8e6", alpha=0.55, zorder=0)
axA.axhspan(2.2, 5.2, color="#fce8e6", alpha=0.35, zorder=0)
axA.axvline(0.18, color="#c0392b", linestyle="--", linewidth=1.0, alpha=0.8)
axA.axhline(2.2, color="#c0392b", linestyle="--", linewidth=1.0, alpha=0.8)
axA.text(0.58, 4.92, "Null / Unbalanced Drift Zone\n(Disqualified from CALR/HLA claims)", color="#922b21",
         fontsize=7.8, fontweight="bold", ha="center", va="top",
         bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#c0392b", alpha=0.9))

# Plot points with category colors
cat_colors = {
    "Clean IFN/MHC/TGFb Lead": "#1b7837",
    "Escape Flip (CD274+/SERP1+)": "#d95f02",
    "Null/Drift Control": "#b2182b",
    "Other FDA Drug / Polarity Flag": "#4575b4",
}
lead_set = {"Binimetinib", "Afatinib", "Trametinib", "Abemaciclib"}
esc_set = {"Ropivacaine", "Levobupivacaine", "Pitavastatin"}
null_set = {"Aspirin", "Decitabine", "Pravastatin"}

# Label offsets tuned cleanly to prevent any overlap
offsets = {
    "Aspirin": (-0.06, -0.32),
    "Decitabine": (0.04, 0.14),
    "Pravastatin": (0.04, -0.22),
    "Trametinib": (0.03, -0.34),
    "Binimetinib": (0.04, 0.25),
    "Afatinib": (0.04, -0.58),
    "Abemaciclib": (0.05, 0.56),
    "Pitavastatin": (0.05, 0.85),
    "Ropivacaine": (0.04, -0.14),
    "Levobupivacaine": (0.04, -0.82),
    "Dexamethasone": (0.04, 0.30),
    "Tofacitinib": (0.05, 0.04),
    "Tucatinib": (0.05, -0.40),
    "Dabrafenib": (0.04, -0.02),
    "Panobinostat": (0.04, 0.40),
    "Everolimus": (0.04, 0.12),
}

for d, x, y in zip(drugs_all, j_asp, ud_rat):
    if d in null_set:
        c, mk, sz = cat_colors["Null/Drift Control"], "X", 85
    elif d in lead_set:
        c, mk, sz = cat_colors["Clean IFN/MHC/TGFb Lead"], "o", 85
    elif d in esc_set:
        c, mk, sz = cat_colors["Escape Flip (CD274+/SERP1+)"], "D", 75
    else:
        c, mk, sz = cat_colors["Other FDA Drug / Polarity Flag"], "s", 55
    axA.scatter(x, y, c=c, marker=mk, s=sz, edgecolors="black", linewidths=0.6, zorder=4)

# Annotate only the key drugs cleanly (avoid crowding cluster around x=0.04..0.12, y=1.0)
key_lbls = [
    ("Aspirin", (-0.12, -0.45)),
    ("Decitabine", (-0.06, 0.42)),
    ("Pravastatin", (0.06, -0.42)),
    ("Binimetinib", (0.14, 1.52)),
    ("Afatinib", (0.28, 1.15)),
    ("Trametinib", (0.16, 0.35)),
    ("Pitavastatin", (0.30, 1.80)),
    ("Ropivacaine / Levobupivacaine", (0.42, 0.65)),
    ("Abemaciclib", (0.50, 1.48)),
]
coord_map = {d: (x, y) for d, x, y in zip(drugs_all, j_asp, ud_rat)}
for name, (tx, ty) in key_lbls:
    if name.startswith("Ropivacaine"):
        px, py = coord_map["Ropivacaine"]
        axA.annotate("Ropivacaine &\nLevobupivacaine", xy=(px, py), xytext=(tx, ty),
                     fontsize=7.6, fontweight="bold", color="#b34d00",
                     arrowprops=dict(arrowstyle="->", color="#b34d00", lw=0.8, shrinkA=2, shrinkB=4))
    elif name in null_set:
        px, py = coord_map[name]
        axA.annotate(name, xy=(px, py), xytext=(px + tx, py + ty),
                     fontsize=7.8, fontweight="bold", color="#922b21",
                     arrowprops=dict(arrowstyle="->", color="#922b21", lw=0.8, shrinkA=2, shrinkB=4))
    else:
        px, py = coord_map[name]
        col = "#145a32" if name in lead_set else "#b34d00"
        axA.annotate(name, xy=(px, py), xytext=(tx, ty),
                     fontsize=7.8, fontweight="bold", color=col,
                     arrowprops=dict(arrowstyle="->", color=col, lw=0.8, shrinkA=2, shrinkB=4))

axA.set_xlim(-0.04, 1.08)
axA.set_ylim(0.15, 5.15)
axA.set_xlabel("Mean Jaccard Similarity to Aspirin Control (8 Patients)")
axA.set_ylabel("Median Stage-1 Up / Down Token Ratio")
axA.set_title("A. Aspirin Negative-Control Specificity Audit (16 Drugs)", pad=10)
handles = [
    plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#1b7837", markeredgecolor="k", markersize=7, label="Clean Real-Patient Sensitizer"),
    plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#d95f02", markeredgecolor="k", markersize=6.5, label="Translational Escape Flip"),
    plt.Line2D([0], [0], marker="X", color="w", markerfacecolor="#b2182b", markeredgecolor="k", markersize=7.5, label="Null / Drift Mode (Excluded)"),
    plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#4575b4", markeredgecolor="k", markersize=6, label="Other Balanced FDA Drug"),
]
axA.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.99, 0.78), frameon=True, framealpha=0.92, fontsize=7.4)

# Panel B: 13 Balanced FDA Drugs x 10 Key Axes Real-Patient Penetrance Heatmap
axB = fig.add_subplot(gs[0, 1])
ordered_drugs = [
    "Binimetinib", "Afatinib", "Trametinib", "Abemaciclib",
    "Tucatinib", "Dabrafenib", "Everolimus", "Panobinostat", "Dexamethasone", "Tofacitinib",
    "Pitavastatin", "Ropivacaine", "Levobupivacaine",
]
axes_cols = [
    ("IFITM3+",  "IFITM3", "up"),
    ("IFITM1+",  "IFITM1", "up"),
    ("ISG15+",   "ISG15",  "up"),
    ("B2M+",     "B2M",    "up"),
    ("HLA-A+",   "HLA-A",  "up"),
    ("TGFB1-",   "TGFB1",  "down"),
    ("SMAD3-",   "SMAD3",  "down"),
    ("NR4A2+",   "NR4A2",  "up"),
    ("SERP1+",   "SERPINE1", "up"),
    ("CD274+",   "CD274",  "up"),
]
asp_base = {lbl: sum(g in by_dp[("Aspirin", p)][dr] for p in patients) for lbl, g, dr in axes_cols}
mat = np.zeros((len(ordered_drugs), len(axes_cols)))
pmat = np.ones((len(ordered_drugs), len(axes_cols)))
for i, d in enumerate(ordered_drugs):
    for j, (lbl, g, dr) in enumerate(axes_cols):
        c = sum(g in by_dp[(d, p)][dr] for p in patients)
        mat[i, j] = c
        ac = asp_base[lbl]
        _, pf = stats.fisher_exact([[c, 8 - c], [ac, 8 - ac]], alternative="greater")
        pmat[i, j] = pf

# Color beneficial columns (0..6) in green/teal, mechanistic NR4A2 (7) in purple, escape columns (8..9) in crimson
rgb_img = np.ones((len(ordered_drugs), len(axes_cols), 3))
cmap_ben = plt.cm.YlGn
cmap_nr = plt.cm.Purples
cmap_esc = plt.cm.OrRd
for i in range(len(ordered_drugs)):
    for j in range(len(axes_cols)):
        val = mat[i, j] / 8.0
        if j <= 6:
            rgb_img[i, j] = cmap_ben(0.05 + 0.85 * val)[:3]
        elif j == 7:
            rgb_img[i, j] = cmap_nr(0.05 + 0.80 * val)[:3]
        else:
            rgb_img[i, j] = cmap_esc(0.05 + 0.88 * val)[:3]

axB.imshow(rgb_img, aspect="auto")
for i in range(len(ordered_drugs)):
    for j in range(len(axes_cols)):
        c = int(mat[i, j])
        pf = pmat[i, j]
        star = "***" if pf < 0.002 else ("**" if pf < 0.01 else ("*" if pf < 0.05 else ""))
        txt = f"{c}/8{star}" if c > 0 else "0"
        col = "white" if c >= 6 else ("#555555" if c == 0 else "black")
        fw = "bold" if (c >= 4 or star) else "normal"
        axB.text(j, i, txt, ha="center", va="center", color=col, fontsize=7.6, fontweight=fw)

# Visual dividers separating Beneficial | NR4A2 | Escape and Drug Tiers
axB.axvline(6.5, color="black", lw=1.6)
axB.axvline(7.5, color="#666666", lw=1.1, ls="--")
axB.axhline(3.5, color="#1b7837", lw=1.6, ls="--")
axB.axhline(9.5, color="#b2182b", lw=1.6, ls="--")

ylabels = [f"{d}*" if d == "Tofacitinib" else d for d in ordered_drugs]
axB.set_yticks(range(len(ordered_drugs)))
axB.set_yticklabels(ylabels, fontsize=8.4)
for idx_y in [0, 1, 2, 3]:
    axB.get_yticklabels()[idx_y].set_fontweight("bold")
    axB.get_yticklabels()[idx_y].set_color("#145a32")
for idx_y in [10, 11, 12]:
    axB.get_yticklabels()[idx_y].set_fontweight("bold")
    axB.get_yticklabels()[idx_y].set_color("#922b21")

axB.set_xticks(range(len(axes_cols)))
axB.set_xticklabels([x[0] for x in axes_cols], rotation=35, ha="right", fontsize=8.3, fontweight="bold")
axB.set_title("B. Real-Patient Penetrance Across 8 MSK LUAD Tumors (Balanced Drugs; *p<0.05, **p<0.01, ***p<0.002 vs Aspirin)", pad=22, fontsize=9.6)
axB.text(3.0, -0.82, "ANTI-TUMOR IMMUNO-SENSITIZATION", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#145a32")
axB.text(7.0, -0.82, "PD", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#4a1486")
axB.text(8.5, -0.82, "ESCAPE", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#922b21")
fig.text(0.45, 0.015, "*Tofacitinib (JAKi) flagged for unexpected unstimulated ISG polarity (see Discussion).", fontsize=7.5, style="italic", color="#444444")

fig.subplots_adjust(top=0.86, bottom=0.17)
save_fig(fig, "fig1_translational_cliff_and_specificity")

# =============================================================================
# FIGURE 2: Patient-Biomarker Stratification & Intraclass Divergence
# =============================================================================
fig = plt.figure(figsize=(14.5, 6.2))
gs = GridSpec(2, 2, width_ratios=[1.05, 1.25], hspace=0.40, wspace=0.28)

# Panel A: Baseline Tumor B2M vs B2M+ Rescuability & TGFB1- Suppressibility
ax1 = fig.add_subplot(gs[0, 0])
x_b2m = df_pat["baseline_B2M"].values
y_b2m = df_pat["n_B2M_up"].values
rho1, p1 = stats.spearmanr(x_b2m, y_b2m)
m1, b1 = np.polyfit(x_b2m, y_b2m, 1)
xs = np.linspace(x_b2m.min() - 0.2, x_b2m.max() + 0.2, 50)
ax1.plot(xs, m1 * xs + b1, color="#1b7837", lw=1.6, ls="--", alpha=0.8)
for _, r in df_pat.iterrows():
    c = "#c0392b" if r["tissue_type"] == "Metastasis" else "#2b8cbe"
    mk = "^" if r["tissue_type"] == "Metastasis" else "o"
    ax1.scatter(r["baseline_B2M"], r["n_B2M_up"], c=c, marker=mk, s=75, edgecolors="k", lw=0.6, zorder=4)
    dx, dy = (0.09, 0.25) if r["donor"] not in ("HTA8_1030", "HTA8_1016") else (0.09, -0.75)
    if r["donor"] == "HTA8_1027": dx, dy = (-0.75, 0.45)
    if r["donor"] == "HTA8_1029": dx, dy = (0.12, -0.35)
    ax1.text(r["baseline_B2M"] + dx, r["n_B2M_up"] + dy, f"{r['donor'].replace('HTA8_','P')} ({r['stage']})", fontsize=7.2)

ax1.text(0.97, 0.94, f"Spearman ρ = {rho1:+.3f}\np = {p1:.4f} (n = 8)", transform=ax1.transAxes,
         ha="right", va="top", fontsize=8.0, fontweight="bold",
         bbox=dict(boxstyle="round,pad=0.28", fc="#f0f9f0", ec="#1b7837"))
ax1.set_xlabel("Baseline Pure-Tumor B2M Expression (log1p CP10K)")
ax1.set_ylabel("# Drugs Rescuing +B2M (of 16)")
ax1.set_title("A. MHC-I-Lost Stage III/IV Tumors Are Most Rescuable", pad=8)
h_pm = [
    plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#c0392b", markeredgecolor="k", markersize=7, label="Metastasis (Treated)"),
    plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#2b8cbe", markeredgecolor="k", markersize=6.5, label="Primary Tumor"),
]
ax1.legend(handles=h_pm, loc="lower left", frameon=True, fontsize=7.3)
ax1.set_ylim(0.5, 12.2)

# Panel B: Baseline SMAD3 & STK11 vs SERPINE1+ Escape Count
ax2 = fig.add_subplot(gs[1, 0])
x_stk = df_pat["baseline_STK11"].values
y_serp = df_pat["n_SERPINE1_up"].values
rho2, p2 = stats.spearmanr(x_stk, y_serp)
rho_sm, p_sm = stats.spearmanr(df_pat["baseline_SMAD3"].values, y_serp)
m2, b2 = np.polyfit(x_stk, y_serp, 1)
xs2 = np.linspace(0.0, 0.28, 50)
ax2.plot(xs2, m2 * xs2 + b2, color="#b2182b", lw=1.6, ls="--", alpha=0.8)
for _, r in df_pat.iterrows():
    c = "#c0392b" if r["tissue_type"] == "Metastasis" else "#2b8cbe"
    mk = "^" if r["tissue_type"] == "Metastasis" else "o"
    ax2.scatter(r["baseline_STK11"], r["n_SERPINE1_up"], c=c, marker=mk, s=75, edgecolors="k", lw=0.6, zorder=4)
    lbl = r["donor"].replace("HTA8_", "P")
    off = {"P1029": (0.008, -0.10), "P1027": (0.008, 0.15), "P1028": (0.008, 0.12),
           "P1005": (-0.028, -0.35), "P1016": (0.006, 0.15), "P1031": (0.006, 0.15),
           "P1030": (-0.015, 0.20), "P1023": (-0.025, -0.38)}.get(lbl, (0.006, 0.12))
    ax2.text(r["baseline_STK11"] + off[0], r["n_SERPINE1_up"] + off[1], lbl, fontsize=7.3)

ax2.text(0.97, 0.94, f"STK11 vs SERP1+: ρ = {rho2:+.3f}, p = {p2:.4f}\nSMAD3 vs SERP1+: ρ = {rho_sm:+.3f}, p = {p_sm:.4f}",
         transform=ax2.transAxes, ha="right", va="top", fontsize=7.7, fontweight="bold",
         bbox=dict(boxstyle="round,pad=0.28", fc="#fef0ee", ec="#b2182b"))
ax2.set_xlabel("Baseline Pure-Tumor STK11 Expression (log1p CP10K)")
ax2.set_ylabel("# Drugs with +SERPINE1")
ax2.set_title("B. STK11-Low / SMAD3-Low Tumors Show Higher SERPINE1 Escape", pad=10)
ax2.set_xlim(0.0, 0.29)
ax2.set_ylim(0.3, 4.6)

# Panel C: Intraclass Mechanistic Divergence (Top: Afatinib vs Tucatinib; Bottom: Binimetinib vs Trametinib)
ax3 = fig.add_subplot(gs[0, 1])
genes_rtk = ["IFITM1+", "IFITM3+", "ISG15+", "IFI6+", "B2M+", "HLA-A+", "CCND1-"]
g_spec_rtk = [("IFITM1","up"), ("IFITM3","up"), ("ISG15","up"), ("IFI6","up"), ("B2M","up"), ("HLA-A","up"), ("CCND1","down")]
afa_v = [sum(g in by_dp[("Afatinib", p)][dr] for p in patients) for g, dr in g_spec_rtk]
tuc_v = [sum(g in by_dp[("Tucatinib", p)][dr] for p in patients) for g, dr in g_spec_rtk]
x_pos = np.arange(len(genes_rtk))
w = 0.36
ax3.bar(x_pos - w/2, afa_v, w, color="#1b7837", edgecolor="k", lw=0.6, label="Afatinib (Dual EGFR/HER2 Covalent TKI)")
ax3.bar(x_pos + w/2, tuc_v, w, color="#a6bddb", edgecolor="k", lw=0.6, label="Tucatinib (Selective HER2-Only TKI)")
for i, (av, tv) in enumerate(zip(afa_v, tuc_v)):
    ax3.text(i - w/2, av + 0.18, f"{av}/8", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#145a32")
    ax3.text(i + w/2, tv + 0.18, f"{tv}/8", ha="center", va="bottom", fontsize=7.4, color="#333333")
ax3.set_xticks(x_pos)
ax3.set_xticklabels(genes_rtk, fontweight="bold")
ax3.set_ylim(0, 10.6)
ax3.set_ylabel("Patients Active (of 8)")
ax3.set_title("C. RTK Divergence: Dual EGFR/HER2 (Afatinib) Unlocks Type-I IFN; HER2-Only Does Not", pad=8, fontsize=9.4)
ax3.legend(loc="upper center", bbox_to_anchor=(0.52, 0.99), ncol=1, frameon=True, fontsize=7.4)

ax4 = fig.add_subplot(gs[1, 1])
genes_mek = ["IFITM3+", "IFITM1+", "ISG15+", "B2M+", "HLA-A+", "SMAD3-", "TGFB1-", "EGR1-", "PHLDA1-"]
g_spec_mek = [("IFITM3","up"), ("IFITM1","up"), ("ISG15","up"), ("B2M","up"), ("HLA-A","up"), ("SMAD3","down"), ("TGFB1","down"), ("EGR1","down"), ("PHLDA1","down")]
bini_v = [sum(g in by_dp[("Binimetinib", p)][dr] for p in patients) for g, dr in g_spec_mek]
tram_v = [sum(g in by_dp[("Trametinib", p)][dr] for p in patients) for g, dr in g_spec_mek]
x_pos2 = np.arange(len(genes_mek))
ax4.bar(x_pos2 - w/2, bini_v, w, color="#2166ac", edgecolor="k", lw=0.6, label="Binimetinib (MEK1/2i: IFN + MHC-I + SMAD3-)")
ax4.bar(x_pos2 + w/2, tram_v, w, color="#f4a582", edgecolor="k", lw=0.6, label="Trametinib (MEK1/2i: TGFB1- + MAPK-PD)")
for i, (bv, trv) in enumerate(zip(bini_v, tram_v)):
    ax4.text(i - w/2, bv + 0.18, f"{bv}/8", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#084594")
    ax4.text(i + w/2, trv + 0.18, f"{trv}/8", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#a63603")
ax4.axvline(5.5, color="#555555", ls=":", lw=1.1)
ax4.set_xticks(x_pos2)
ax4.set_xticklabels(genes_mek, fontweight="bold", fontsize=7.9)
ax4.set_ylim(0, 10.9)
ax4.set_ylabel("Patients Active (of 8)")
ax4.set_title("D. MEK1/2 Paralog Split: Binimetinib (IFN/SMAD3-) vs. Trametinib (TGFB1-)", pad=8, fontsize=9.4)
ax4.legend(loc="upper right", frameon=True, fontsize=7.4)

save_fig(fig, "fig2_patient_stratification_and_intraclass")

# =============================================================================
# FIGURE 3: Native Human TME Cytokine Antagonism (TAMs & CAFs — Part B)
# =============================================================================
fig = plt.figure(figsize=(15.0, 6.8))
gs = GridSpec(2, 2, width_ratios=[1.55, 1.0], height_ratios=[1.15, 1.0], hspace=0.45, wspace=0.25)

# Panel A: SPP1+/GPNMB+ TAMs (4 patients x 3 conditions across 16 genes)
axT = fig.add_subplot(gs[0, :])
tam_cols = ["APOE", "GPNMB", "TREM2", "SPP1", "MRC1", "CD163", "CXCL9", "CXCL10", "CXCL11", "GBP1", "STAT1", "IRF1", "HLA-A", "B2M", "HLA-DRA", "IDO1", "CD274"]
sub_tam = df_pb[df_pb["compartment"] == "TAM_SPP1_GPNMB"].copy()
# Order rows grouped by condition (IFNG, TGFB1, IFNG+TGFB1) x 4 patients
cond_order = ["IFNG", "TGFB1", "IFNG+TGFB1"]
pats4 = MANIFEST["patients_cyto4"]
tam_mat = np.zeros((12, len(tam_cols)))
tam_sign = np.zeros((12, len(tam_cols)))
row_lbls = []
r_idx = 0
for cond in cond_order:
    for p in pats4:
        row = sub_tam[(sub_tam["condition"] == cond) & (sub_tam["donor"] == p)].iloc[0]
        row_lbls.append(f"{cond:10s} | {p.replace('HTA8_', 'P')}")
        for c_i, g in enumerate(tam_cols):
            tam_mat[r_idx, c_i] = float(row[f"{g}_res"])
            tam_sign[r_idx, c_i] = int(row[g])
        r_idx += 1

imT = axT.imshow(tam_mat, cmap="RdBu_r", vmin=-0.45, vmax=0.45, aspect="auto")
for i in range(12):
    for j in range(len(tam_cols)):
        s = int(tam_sign[i, j])
        v = tam_mat[i, j]
        if s != 0:
            sym = "+" if s > 0 else "−"
            txt = f"{sym}{abs(v):.2f}"
            col = "white" if abs(v) >= 0.23 else "black"
            axT.text(j, i, txt, ha="center", va="center", color=col, fontsize=6.7, fontweight="bold")

axT.axhline(3.5, color="black", lw=1.4)
axT.axhline(7.5, color="black", lw=1.4)
axT.axvline(5.5, color="black", lw=1.5)
axT.axvline(14.5, color="#b2182b", lw=1.6, ls="--")
axT.set_yticks(range(12))
axT.set_yticklabels(row_lbls, fontsize=7.6)
axT.set_xticks(range(len(tam_cols)))
axT.set_xticklabels(tam_cols, fontweight="bold", fontsize=8.3)
axT.set_title("A. Real Human SPP1+/GPNMB+/TREM2+ TAMs (4 MSK Patients): IFNG Overrides TGFB1 — Driving CXCL9+ Polarity & Dual IDO1/CD274 Brake", pad=18, fontsize=9.8)
axT.text(2.5, -0.8, "IMMUNOSUPPRESSIVE TAM AXIS (COLLAPSED)", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#084594")
axT.text(10.0, -0.8, "ANTI-TUMOR CXCL9 / MHC-I/II EFFECTOR AXIS (ACTIVATED)", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#99000d")
axT.text(15.5, -0.8, "BRAKE", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#922b21")
cb = fig.colorbar(imT, ax=axT, fraction=0.015, pad=0.012)
cb.set_label("Active Stage-2 Δ", fontsize=7.8)

# Panel B: CAF_Fibroblast (4 patients x IFNG vs IFNG+TGFB1 across key ECM/immune markers)
axC = fig.add_subplot(gs[1, 0])
caf_cols = ["COL1A1", "COL1A2", "COL3A1", "ACTA2", "SPARC", "TIMP1", "HLA-A", "HLA-B", "B2M", "POSTN"]
sub_caf = df_pb[df_pb["compartment"] == "CAF_Fibroblast"].copy()
caf_mat = np.zeros((12, len(caf_cols)))
caf_sign = np.zeros((12, len(caf_cols)))
r_idx = 0
for cond in cond_order:
    for p in pats4:
        row = sub_caf[(sub_caf["condition"] == cond) & (sub_caf["donor"] == p)].iloc[0]
        for c_i, g in enumerate(caf_cols):
            caf_mat[r_idx, c_i] = float(row[f"{g}_res"])
            caf_sign[r_idx, c_i] = int(row[g])
        r_idx += 1

imC = axC.imshow(caf_mat, cmap="RdBu_r", vmin=-0.52, vmax=0.52, aspect="auto")
for i in range(12):
    for j in range(len(caf_cols)):
        s = int(caf_sign[i, j])
        v = caf_mat[i, j]
        if s != 0:
            sym = "+" if s > 0 else "−"
            txt = f"{sym}{abs(v):.2f}"
            col = "white" if abs(v) >= 0.28 else "black"
            axC.text(j, i, txt, ha="center", va="center", color=col, fontsize=6.6, fontweight="bold")

axC.axhline(3.5, color="black", lw=1.4)
axC.axhline(7.5, color="black", lw=1.4)
axC.axvline(5.5, color="black", lw=1.4)
axC.axvline(8.5, color="#b2182b", lw=1.5, ls="--")
axC.set_yticks(range(12))
axC.set_yticklabels(row_lbls, fontsize=7.5)
axC.set_xticks(range(len(caf_cols)))
axC.set_xticklabels(caf_cols, fontweight="bold", fontsize=8.1)
axC.set_title("B. Matched Human CAFs: COL1A1/SPARC/ACTA2 Collapse vs. POSTN Persistence", pad=14, fontsize=9.4)
axC.text(2.5, -0.78, "COLLAGEN / MYOFIBROBLAST BARRIER", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#084594")
axC.text(7.0, -0.78, "MHC-I", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#333333")
axC.text(9.0, -0.78, "VALVE", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#922b21")

# Panel C: Cytokine Dominance Bar Chart (IFNG+TGFB1 Jaccard to IFNG vs TGFB1)
axD = fig.add_subplot(gs[1, 1])
pb_idx = {(r["compartment"], r["donor"], r["condition"]): r for r in pb}
def sset(r): return {f"+{g}" for g in r["up"]} | {f"-{g}" for g in r["down"]}
def jac(r1, r2):
    a, b = sset(r1), sset(r2)
    return len(a & b) / max(len(a | b), 1)

comps_plot = [("TAM_SPP1_GPNMB", "SPP1+/GPNMB+\nTAMs (n=4)"), ("CAF_Fibroblast", "Matched Lung\nCAFs (n=4)")]
ji_means, jt_means, ji_se, jt_se = [], [], [], []
ji_pts, jt_pts = [], []
for comp, _ in comps_plot:
    ji = [jac(pb_idx[(comp, p, "IFNG+TGFB1")], pb_idx[(comp, p, "IFNG")]) for p in pats4]
    jt = [jac(pb_idx[(comp, p, "IFNG+TGFB1")], pb_idx[(comp, p, "TGFB1")]) for p in pats4]
    ji_means.append(np.mean(ji)); jt_means.append(np.mean(jt))
    ji_se.append(np.std(ji, ddof=1)/np.sqrt(4)); jt_se.append(np.std(jt, ddof=1)/np.sqrt(4))
    ji_pts.append(ji); jt_pts.append(jt)

xp = np.arange(2)
axD.bar(xp - 0.19, ji_means, 0.36, yerr=ji_se, capsize=4, color="#2166ac", edgecolor="k", lw=0.6, label="Similarity to IFNG alone")
axD.bar(xp + 0.19, jt_means, 0.36, yerr=jt_se, capsize=4, color="#ef8a62", edgecolor="k", lw=0.6, label="Similarity to TGFB1 alone")
for k in range(2):
    axD.scatter(np.full(4, k - 0.19) + np.linspace(-0.06, 0.06, 4), ji_pts[k], c="white", edgecolors="k", s=24, zorder=5)
    axD.scatter(np.full(4, k + 0.19) + np.linspace(-0.06, 0.06, 4), jt_pts[k], c="white", edgecolors="k", s=24, zorder=5)
    top_i = max(max(ji_pts[k]), ji_means[k] + ji_se[k]) + 0.03
    top_t = max(max(jt_pts[k]), jt_means[k] + jt_se[k]) + 0.03
    axD.text(k - 0.19, top_i, f"μ={ji_means[k]:.3f}", ha="center", fontsize=8.0, fontweight="bold", color="#084594")
    axD.text(k + 0.19, top_t, f"μ={jt_means[k]:.3f}", ha="center", fontsize=8.0, fontweight="bold", color="#a63603")

axD.set_xticks(xp)
axD.set_xticklabels([x[1] for x in comps_plot], fontweight="bold")
axD.set_ylim(0, 0.75)
axD.set_ylabel("Signed Gene-Set Jaccard Similarity")
axD.set_title("C. IFNG Dominates TGFB1 Transcriptional Fate", pad=14, fontsize=9.4)
axD.legend(loc="upper right", frameon=True, fontsize=7.7)

save_fig(fig, "fig3_tme_tam_caf_reprogramming")

# =============================================================================
# FIGURE 4: Cell-Line -> Patient Translational Cliff & Mechanistic Blueprint
# =============================================================================
fig = plt.figure(figsize=(16.0, 6.2))
gs = GridSpec(1, 2, width_ratios=[1.05, 1.15], wspace=0.62)

# Panel A: Direct Paired Comparison: A549 Cell Line (Study 1, n=10) vs Real MSK Human Patients (Study 2, n=8)
axL = fig.add_subplot(gs[0, 0])
# Exact verified Study 1 A549 10-cell penetrance (DOI 10.5281/zenodo.24750051) vs Study 2 8-patient MSK penetrance
comp_rows = [
    ("Trametinib\n(TGFB1−)",           100.0, 75.0,  "Preserved"),
    ("Pitavastatin\n(B2M+)",           100.0, 87.5,  "Preserved"),
    ("Pitavastatin\n(SERPINE1+ Escape)", 0.0, 87.5,  "New Escape"),
    ("Ropivacaine\n(CALR+ / SMAD3−)",  100.0,  0.0,  "Lost in Patients"),
    ("Ropivacaine\n(CD274+ PD-L1)",      0.0, 87.5,  "New Escape"),
    ("Levobupivacaine\n(CALR+ / SMAD3−)",100.0, 0.0, "Lost in Patients"),
    ("Levobupivacaine\n(CD274+ PD-L1)",  0.0, 87.5,  "New Escape"),
    ("Tucatinib\n(B2M+)",               90.0, 12.5,  "Lost in Patients"),
]
y_p = np.arange(len(comp_rows))[::-1]
col_state = {"Preserved": "#1b7837", "Lost in Patients": "#377eb8", "New Escape": "#d73027"}

for yi, (lbl, a549_pct, msk_pct, st) in zip(y_p, comp_rows):
    c = col_state[st]
    axL.annotate("", xy=(msk_pct, yi), xytext=(a549_pct, yi),
                 arrowprops=dict(arrowstyle="-|>", color=c, lw=2.2, mutation_scale=12))
    axL.scatter(a549_pct, yi, s=80, c="white", edgecolors="#222222", lw=1.4, zorder=5)
    axL.scatter(msk_pct, yi, s=85, c=c, edgecolors="k", lw=0.8, zorder=6)
    # Place concise label cleanly
    mid = (a549_pct + msk_pct) / 2.0
    axL.text(mid, yi + 0.25, f"{a549_pct:.0f}% → {msk_pct:.1f}%", ha="center", va="bottom",
             fontsize=7.3, fontweight="bold", color=c)

axL.set_yticks(y_p)
axL.set_yticklabels([x[0] for x in comp_rows], fontsize=8.0, fontweight="bold")
axL.set_xlim(-8, 108)
axL.set_ylim(-0.7, len(comp_rows) - 0.1)
axL.set_xlabel("Active Penetrance Across Cells / Human Tumors (%)")
axL.set_title("A. The Translational Cliff: A549 Cell Line (n=10) → MSK Patients (n=8)", pad=10)
h_cl = [
    plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="white", markeredgecolor="#222", markeredgewidth=1.4, markersize=7, label="A549 Cell Line (Study 1)"),
    plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#1b7837", markeredgecolor="k", markersize=7, label="Real MSK Patients: Preserved"),
    plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#377eb8", markeredgecolor="k", markersize=7, label="Real MSK Patients: Signal Lost"),
    plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#d73027", markeredgecolor="k", markersize=7, label="Real MSK Patients: Escape Flip"),
]
axL.legend(handles=h_cl, loc="lower center", bbox_to_anchor=(0.5, -0.26), ncol=2, frameon=True, fontsize=7.4)

# Panel B: ChEMBL Potency & Orthogonal Human LUAD Target Convergence
axR = fig.add_subplot(gs[0, 1])
chembl_entries = [
    ("Trametinib → MEK2/1\n(PDB 7JUR | TGFB1− 6/8)",        8.79, "#1b7837", "1.6 nM IC50"),
    ("Tucatinib → HER2\n(PDB 8VB5 | CCND1− 7/8, 0% IFN)",   8.70, "#4575b4", "2.0 nM IC50"),
    ("Afatinib → EGFR/HER2*\n(PDB 4G5J | IFITM1 7/8, 0% Esc)",8.60, "#1b7837", "~2.5 nM IC50 (cov.)"),
    ("Pitavastatin → HMGCR\n(PDB 3CCW | B2M+ 7/8)",         8.39, "#d95f02", "4.1 nM IC50"),
    ("Pitavastatin → NR4A2\n(PDB 1OVL | NR4A2 6/8, SERP1+)", 6.92, "#d73027", "120 nM EC50"),
    ("Tucatinib → EGFR\n(225× weaker than HER2)",           6.35, "#999999", "449 nM IC50"),
    ("Levobupiv. → KCNH2\n(hERG cardiac liability flag)",   4.89, "#b2182b", "13.0 µM IC50"),
    ("Ropivacaine → KCNK3\n(TASK-1 / CD274+ 7/8 flip)",     4.28, "#b2182b", "53.0 µM IC50"),
]
y_c = np.arange(len(chembl_entries))[::-1]
vals_p = [x[1] for x in chembl_entries]
cols_p = [x[2] for x in chembl_entries]
axR.barh(y_c, vals_p, height=0.62, color=cols_p, edgecolor="k", lw=0.6, alpha=0.90)
# Vertical line at 0.5 uM screening concentration (pConc = 6.30)
axR.axvline(6.301, color="black", ls="--", lw=1.3)
axR.text(6.301, len(chembl_entries) - 0.12, "Test Conc. 0.5 µM (pC = 6.3)", fontsize=7.6, fontweight="bold",
         ha="center", va="bottom", color="black",
         bbox=dict(boxstyle="round,pad=0.22", fc="#fff9db", ec="black", lw=0.7))

for yi, (_, val, col, note) in zip(y_c, chembl_entries):
    axR.text(val + 0.12, yi, note, va="center", ha="left", fontsize=7.4, fontweight="bold", color="#222222")

axR.set_yticks(y_c)
axR.set_yticklabels([x[0] for x in chembl_entries], fontsize=7.6, fontweight="bold")
axR.set_xlim(0, 11.4)
axR.set_ylim(-0.65, len(chembl_entries) + 0.45)
axR.set_xlabel("Biochemical Potency: −log10(IC50 or EC50 in M) [ChEMBL]")
axR.set_title("B. Biochemical Target Potency vs. 0.5 µM Real-Patient Response", pad=12)
fig.text(0.51, 0.015, "*Afatinib covalent Cys797 EGFR/HER2 potency from Solca et al. (PDB 4G5J); all others directly normalized via ChEMBL API.",
         fontsize=7.2, style="italic", color="#444444")

fig.subplots_adjust(bottom=0.24)
save_fig(fig, "fig4_mechanistic_convergence_blueprint")
print("ALL 4 STUDY 2 FIGURES GENERATED SUCCESSFULLY!")
