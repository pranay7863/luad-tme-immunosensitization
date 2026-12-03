"""Compile Study 2 preprint.pdf (embedded 300-DPI Figures 1-4) + LaTeX source bundle + QA page renders."""
from __future__ import annotations

import zipfile
from pathlib import Path
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY, TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import inch
from reportlab.platypus import (
    Image,
    KeepTogether,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

BASE = Path(__file__).resolve().parent
FIG = BASE / "figures"
PDF_PATH = BASE / "preprint.pdf"
ZIP_PATH = BASE / "cellgemma_study2_luad_tme_latex_bundle_v1.0.zip"


def scaled_img(path: Path, max_w: float = 6.75 * inch, max_h: float = 3.55 * inch) -> Image:
    from PIL import Image as PILImage
    with PILImage.open(path) as im:
        w, h = im.size
    ratio = min(max_w / w, max_h / h)
    return Image(str(path), width=w * ratio, height=h * ratio)


def build_pdf():
    doc = SimpleDocTemplate(
        str(PDF_PATH),
        pagesize=A4,
        leftMargin=0.72 * inch,
        rightMargin=0.72 * inch,
        topMargin=0.68 * inch,
        bottomMargin=0.68 * inch,
        title="Patient-Stratified Immuno-Sensitization, Translational Escape Switches, and Multi-Cell Microenvironment Reprogramming in Human Lung Adenocarcinoma",
        author="Pranay Nitin Mane",
    )

    styles = getSampleStyleSheet()
    s_title = ParagraphStyle("TitleCustom", parent=styles["Title"], fontName="Helvetica-Bold", fontSize=14.8, leading=18.5, alignment=TA_CENTER, spaceAfter=5, textColor=colors.HexColor("#111111"))
    s_sub = ParagraphStyle("SubCustom", parent=styles["Normal"], fontName="Helvetica", fontSize=8.9, leading=12.0, alignment=TA_CENTER, spaceAfter=10, textColor=colors.HexColor("#444444"))
    s_h1 = ParagraphStyle("H1Custom", parent=styles["Heading1"], fontName="Helvetica-Bold", fontSize=11.0, leading=14.0, spaceBefore=9, spaceAfter=3.5, textColor=colors.HexColor("#005588"), keepWithNext=True)
    s_h2 = ParagraphStyle("H2Custom", parent=styles["Heading2"], fontName="Helvetica-Bold", fontSize=9.6, leading=12.5, spaceBefore=6, spaceAfter=2.5, textColor=colors.HexColor("#222222"))
    s_body = ParagraphStyle("BodyCustom", parent=styles["Normal"], fontName="Helvetica", fontSize=9.0, leading=12.5, alignment=TA_JUSTIFY, spaceAfter=4.5)
    s_abs = ParagraphStyle("AbsCustom", parent=s_body, fontSize=8.4, leading=11.6, leftIndent=10, rightIndent=10, backColor=colors.HexColor("#F4F8FB"), borderPadding=7, spaceAfter=8)
    s_cap = ParagraphStyle("CapCustom", parent=styles["Normal"], fontName="Helvetica", fontSize=8.0, leading=10.6, alignment=TA_JUSTIFY, spaceBefore=3, spaceAfter=8, textColor=colors.HexColor("#333333"))
    s_ref = ParagraphStyle("RefCustom", parent=styles["Normal"], fontName="Helvetica", fontSize=7.6, leading=10.0, alignment=TA_LEFT, spaceAfter=2.2, textColor=colors.HexColor("#333333"))
    s_cell = ParagraphStyle("CellCustom", parent=styles["Normal"], fontName="Helvetica", fontSize=7.3, leading=9.3, alignment=TA_LEFT)
    s_cell_b = ParagraphStyle("CellBold", parent=s_cell, fontName="Helvetica-Bold")

    story = []
    story.append(Paragraph(
        "Patient-Stratified Immuno-Sensitization, Translational Escape Switches, and Multi-Cell Microenvironment Reprogramming in Human Lung Adenocarcinoma",
        s_title,
    ))
    story.append(Paragraph(
        "<b>Pranay Nitin Mane</b><br/>"
        "Stylomo AI Technologies Private Limited, Dhule, Maharashtra, India &nbsp;|&nbsp; hello@stylomo.com &nbsp;|&nbsp; https://stylomo.com<br/>"
        "December 3, 2026 &nbsp;|&nbsp; 192 Multi-Compartment Human LUAD TME Simulations (HTAN MSK Cohort) &nbsp;|&nbsp; CC BY 4.0",
        s_sub,
    ))

    story.append(Paragraph(
        "<b>Abstract.</b> Preclinical immuno-oncology screens rely heavily on immortalized cell lines such as A549, yet candidate immuno-sensitizers frequently fail in human tumors due to inter-patient heterogeneity, adaptive checkpoint induction, and stromal/myeloid suppression. "
        "Operating strictly inside the verified pharmacological envelope of <b>CellGemma</b> (google/cellgemma-e4b) established in our prior 665-simulation audit (DOI: 10.5281/zenodo.24750051), we conducted a <b>192-simulation multi-compartment translational discovery study</b> grounded in raw single-cell RNA-seq from <b>8 clinically stratified human lung adenocarcinoma (LUAD) patients</b> (Stage IIB–IV, Primary &amp; Metastatic, Naive &amp; Treated; Memorial Sloan Kettering HTAN cohort, <i>Nature Immunology</i> 2023, 82,991 cells, 23 donors; 100% intact <i>B2M</i>/<i>HLA-A/B/C</i> UMI counts after discarding a <i>B2M</i>=0 cohort during QC). "
        "A 40-run <b>Stage 0 biological gate</b> validated native human cytokine polarity on Stage IV patient CAFs (<i>IFNG</i>: -<i>COL1A1</i> #4, -<i>ACTA2</i> #5, +<i>IRF1</i> #75; <i>TGFB1</i>: +<i>ACTA2</i> #18, +<i>FN1</i> #153) while pruning winner-take-all 2-drug small-molecule prompts (<i>Pitavastatin+Ropivacaine</i> collapsed to 79.3–80.3% <i>Ropivacaine</i> alone despite order invariance <i>J</i>=0.854) and degenerate cancer-drug transfer onto primary CD8+ T cells. "
        "Auditing 16 FDA drugs across all 8 pure malignant tumor clusters (Part A, 128 runs) against an <b>Aspirin negative control</b> (excluding an unbalanced Up/Down=3.1–4.7 drift mode shared by <i>Decitabine</i> and <i>Pravastatin</i>) and profiling native <i>IFNG</i>/<i>TGFB1</i> antagonism across 4 matched patients' CAFs and <i>SPP1+</i>/<i>GPNMB+</i> TAMs (Part B, 24 runs), we uncover five biological hypotheses: "
        "(1) <b>Binimetinib</b> (MEK1/2i) and <b>Afatinib</b> (covalent EGFR/HER2 Cys797 TKI, PDB 4G5J) ignite clean Type-I IFN/MHC-I waves (+<i>IFITM3</i> 8/8, <i>p</i>=0.0001; +<i>IFITM1</i> 7/8, <i>p</i>=0.001; +<i>ISG15</i> 6/8; +<i>B2M</i> 5/8; 0/8 <i>CD274+</i>), with <b>Binimetinib</b> uniquely suppressing <i>SMAD3</i> (4/8 vs. 0/120, <i>p</i>=6.9e-6), <b>Trametinib</b> suppressing <i>TGFB1</i> (6/8, <i>p</i>=0.003), and HER2-only <b>Tucatinib</b> inducing 0/8 IFN genes despite -<i>CCND1</i> (7/8); "
        "(2) <b>Ropivacaine/Levobupivacaine</b> flip from 0/20 <i>CD274+</i> in A549 to <b>14/16 (87.5%) <i>CD274</i> (PD-L1) escape</b> in real human LUAD (<i>p</i>&lt;1e-14 vs. all other 14 drugs), while <b>Pitavastatin</b> engages ChEMBL-confirmed <i>NR4A2</i> (120 nM EC50; +<i>NR4A2</i> 6/8) and couples +<i>B2M</i> (7/8) to +<i>SERPINE1</i> escape (7/8, <i>p</i>=0.001); "
        "(3) lower baseline tumor <i>B2M</i> correlates with higher <i>B2M</i> rescuability (rho=-0.755, <i>p</i>=0.0305) and <i>TGFB1</i> suppressibility (rho=-0.764, <i>p</i>=0.0274), while lower <i>STK11</i> (rho=-0.729, <i>p</i>=0.0404) and <i>SMAD3</i> (rho=-0.770, <i>p</i>=0.0255) predict <i>SERPINE1</i> escape; "
        "(4) <i>IFNG+TGFB1</i> overrides <i>TGFB1</i> in human <i>SPP1+</i>/<i>TREM2+</i> TAMs (4/4 patients; -<i>APOE</i>/-<i>GPNMB</i>/-<i>TREM2</i> 4/4 to +<i>CXCL9</i>/+<i>HLA-A</i>/+<i>B2M</i> 4/4) while amplifying <b>+<i>IDO1</i> to rank #1–#2 (4/4)</b> and expanding +<i>CD274</i> (1/4 to 3/4); and "
        "(5) <i>IFNG</i> collapses CAF <i>COL1A1</i>/<i>SPARC</i> (4/4) and Stage IV <i>ACTA2</i> (#1) while <b>Periostin (+<i>POSTN</i>, 3/4)</b> persists as an IFN-gamma-resistant stromal valve.",
        s_abs,
    ))

    story.append(Paragraph("1. Cohort Curation, Raw-Count QC &amp; Stage 0 Biological Gate", s_h1))
    story.append(Paragraph(
        "Raw-count auditing prevented a major silent artifact: an initial 18-patient public LUAD dataset (CZ CELLxGENE 01ff5cf0, 117,266 cells) contained zero UMI counts for <i>B2M</i> and <i>HLA-B</i> and was rejected immediately. "
        "We selected the uncorrupted Memorial Sloan Kettering HTAN LUAD cohort (<i>Nature Immunology</i> 2023, DOI 10.1038/s41590-023-01504-2; 82,991 cells, 23 patients; 4.98M <i>B2M</i> UMIs, 1.00–1.42M <i>HLA-A/B/C</i> UMIs, 93.66% overlap with CellGemma's 19,720-gene <i>tahoe</i> vocabulary). "
        "Eight clinically stratified patients spanning Stage IIB–IV, Primary vs. Metastatic, and Naive vs. Treated disease were curated using pure malignant Phenograph tumor clusters (normal bystander clusters C24/C30 excluded) alongside matched <i>CAF_Fibroblast</i>, <i>TAM_SPP1_GPNMB</i>, and <i>CD8_T_Cell</i> compartments (Table 1).",
        s_body,
    ))

    t1_data = [
        [Paragraph(x, s_cell_b) for x in ["Patient", "Stage / Site", "Tx", "Tumor (n, Cl.)", "B2M (Rank)", "STK11", "SMAD3", "CAF / TAM / CD8"]],
        ["HTA8_1029", "IIIB Primary", "Naive", "6,222 (C4)", "0.73 (#322)", "0.03", "0.05", "24 / 8 / 709"],
        ["HTA8_1031", "IIIA Metastasis", "Treated", "5,627 (C0)", "1.28 (#201)", "0.15", "0.17", "14 / 20 / 516"],
        ["HTA8_1028", "IV Metastasis", "Treated", "382 (C0)", "1.03 (#214)", "0.11", "0.08", "81 / 1,592 / 97"],
        ["HTA8_1030", "IV Metastasis", "Treated", "2,970 (C0,C38)", "1.98 (#26)", "0.24", "0.27", "33 / 162 / 207"],
        ["HTA8_1023", "IIB Primary", "Treated", "710 (C26)", "2.97 (#70)", "0.26", "0.47", "312 / 44 / 227"],
        ["HTA8_1016", "IV Primary", "Naive", "236 (C20)", "3.51 (#20)", "0.12", "0.13", "294 / 860 / 269"],
        ["HTA8_1005", "IIB Primary", "Treated", "537 (C31)", "3.18 (#44)", "0.10", "0.09", "536 / 130 / 686"],
        ["HTA8_1027", "IIIA Primary", "Treated", "221 (C33)", "4.32 (#6)", "0.02", "0.10", "99 / 135 / 346"],
    ]
    t1_rows = [t1_data[0]] + [[Paragraph(c, s_cell) for c in row] for row in t1_data[1:]]
    tbl1 = Table(t1_rows, colWidths=[0.82*inch, 0.98*inch, 0.56*inch, 0.96*inch, 0.80*inch, 0.50*inch, 0.54*inch, 1.05*inch])
    tbl1.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#E8F0F6")),
        ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#CCCCCC")),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#FAFAFA")]),
        ("TOPPADDING", (0, 0), (-1, -1), 2.5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
    ]))
    story.append(KeepTogether([
        Paragraph("<b>Table 1.</b> Curated 8-patient Memorial Sloan Kettering human LUAD cohort (pure malignant clusters + matched TME).", s_cap),
        tbl1,
        Spacer(1, 5),
    ]))

    story.append(Paragraph(
        "Our 40-run <b>Stage 0 biological gate</b> confirmed canonical cytokine polarity on Stage IV CAFs (HTA8_1016: <i>IFNG</i> drove +<i>IRF1</i> #75, +<i>HLA-A</i> #83, -<i>COL1A1</i> #4, -<i>ACTA2</i> #5; <i>TGFB1</i> drove +<i>ACTA2</i> #18, +<i>FN1</i> #153) and metastatic tumors (HTA8_1030: <i>TGFB1</i> drove +<i>FN1</i> #1, -<i>HLA-A</i>, -<i>ISG15</i>), while catching and eliminating two invalid OOD modes: (i) 2-drug small-molecule prompts exhibited winner-take-all dominance despite order invariance (3-seed <i>J</i>(P+R, R+P)=0.854, yet both matched <i>Ropivacaine</i> alone at <i>J</i>=0.793–0.803 vs. 0.048 for <i>Pitavastatin</i>), and (ii) cancer-drug transfer onto primary CD8+ T cells collapsed (<i>Dexamethasone</i> +10/-0) or hallucinated epithelial <i>KRT14</i>. All subsequent simulations stayed strictly inside verified regimes (Part A single-agent FDA drugs on malignant tumors; Part B native human cytokines on matched CAFs and TAMs).",
        s_body,
    ))

    story.append(Paragraph("2. Aspirin Specificity Audit, Clean Immuno-Sensitizers &amp; Escape Flips", s_h1))
    story.append(Paragraph(
        "In Part A (16 FDA drugs x 8 patients = 128 runs), negative control <b>Aspirin</b> entered an unbalanced drift mode (median Up/Down=4.65, +361/-131) emitting <i>CALR+</i> (8/8) and <i>HLA-C+</i> (7/8). Both <b>Decitabine</b> (<i>J</i>_vs_Asp=0.271, Up/Down=3.60) and <b>Pravastatin</b> (<i>J</i>_vs_Asp=0.217, Up/Down=3.11) fell into this exact null cluster and were disqualified (Fig. 1A). Across the 13 balanced drugs (Up/Down=0.96–1.11, <i>J</i>_vs_Asp=0.015–0.126; Fig. 1B), four FDA oncology drugs achieved clean, zero-PD-L1 real-patient immuno-sensitization: "
        "<b>Binimetinib</b> unlocked +<i>IFITM3</i> (8/8, <i>p</i>=0.0001), +<i>IFITM1</i> (6/8, <i>p</i>=0.003), +<i>ISG15</i> (6/8, <i>p</i>=0.003), +<i>IFI6</i> (4/8, <i>p</i>=0.038), +<i>B2M</i>/+<i>HLA-A/B</i> (5/8), and uniquely suppressed <b>-<i>SMAD3</i></b> (4/8 vs. 0/120 across all other 15 drugs, Fisher <i>p</i>=6.9e-6; 0/8 <i>CD274+</i>). "
        "<b>Afatinib</b> (covalent EGFR/HER2 Cys797 TKI, PDB 4G5J) matched this Type-I IFN/MHC-I wave (+<i>IFITM1</i> 7/8, <i>p</i>=0.001; +<i>IFITM3</i> 6/8; +<i>ISG15</i> 6/8; +<i>IFI6</i> 5/8, <i>p</i>=0.013; +<i>B2M</i> 5/8; -<i>CCND1</i> 6/8, <i>p</i>=0.003) with 0/8 <i>CD274+</i> and 0/8 <i>SERPINE1+</i> escape. "
        "<b>Trametinib</b> split orthogonally onto -<i>TGFB1</i> (6/8, <i>p</i>=0.003) and -<i>EGR1</i> (7/8, <i>p</i>=0.020) with 0/8 escape, and <b>Abemaciclib</b> cleanly induced +<i>B2M</i> (5/8) and +<i>CALR</i> (5/8) with 0/8 escape. "
        "Conversely, <b>Tofacitinib</b> (JAK1/2/3i) unexpectedly up-shifted <i>IFITM1/B2M/ISG15</i> in unstimulated tumor cells and is transparently flagged as a probable JAK/STAT polarity caveat.",
        s_body,
    ))

    story.append(KeepTogether([
        scaled_img(FIG / "fig1_translational_cliff_and_specificity.png", max_w=6.8*inch, max_h=3.25*inch),
        Paragraph("<b>Figure 1. Aspirin negative-control specificity audit and 13-drug real-patient penetrance matrix across 8 MSK LUAD tumors.</b> (A) Isolation of the unbalanced null-drift zone (Aspirin, Decitabine, Pravastatin). (B) Stage-1 active penetrance (k/8) with one-sided Fisher exact significance vs. Aspirin separating clean IFN/MHC-I/TGF-beta-SMAD3 leads from class-replicated escape flips.", s_cap),
    ]))

    story.append(Paragraph("3. Patient-Biomarker Stratification &amp; Intraclass Mechanistic Divergence", s_h1))
    story.append(Paragraph(
        "Baseline pure-tumor biomarkers significantly stratified both rescue potential and escape risk across the 8 human patients (Fig. 2A–B). "
        "Lower baseline <i>B2M</i> correlated strongly with <b>more</b> drugs rescuing +<i>B2M</i> (Spearman rho=-0.755, <i>p</i>=0.0305) and suppressing -<i>TGFB1</i> (rho=-0.764, <i>p</i>=0.0274), demonstrating that MHC-I downregulation in Stage III/IV LUAD (HTA8_1029, HTA8_1031, HTA8_1028) is transcriptionally reversible. "
        "Lower baseline <i>STK11</i> (rho=-0.729, <i>p</i>=0.0404) and <i>SMAD3</i> (rho=-0.770, <i>p</i>=0.0255) predicted higher vulnerability to drug-induced +<i>SERPINE1</i> escape (peaking at 4/16 drugs in <i>STK11</i>-depleted HTA8_1029, whereas <i>Afatinib</i>, <i>Trametinib</i>, and <i>Abemaciclib</i> stayed 0% <i>SERPINE1+</i>). "
        "Direct intraclass comparisons exposed sharp mechanistic splits (Fig. 2C–D): selective HER2-only <b>Tucatinib</b> (ChEMBL ERBB2 IC50=2.0 nM, 225x selective over EGFR at 449 nM; PDB 8VB5) suppressed <i>CCND1</i> (7/8, <i>p</i>=0.001) identically to <b>Afatinib</b> (6/8) yet induced 0/8 Type-I IFN genes—isolating dual EGFR/HER2 blockade as the interferon trigger—while MEK1/2 paralogs split cleanly between <b>Binimetinib</b> (IFN/MHC-I/<i>SMAD3</i>-) and <b>Trametinib</b> (<i>TGFB1</i>-/<i>EGR1</i>-/<i>PHLDA1</i>-).",
        s_body,
    ))

    story.append(KeepTogether([
        scaled_img(FIG / "fig2_patient_stratification_and_intraclass.png", max_w=6.8*inch, max_h=3.20*inch),
        Paragraph("<b>Figure 2. Baseline human LUAD biomarker stratification and intraclass drug divergence.</b> (A–B) Spearman correlations across n=8 MSK patients for baseline B2M vs. +B2M rescuability and baseline STK11/SMAD3 vs. +SERPINE1 escape. (C) Dual EGFR/HER2 Afatinib vs. HER2-only Tucatinib. (D) MEK1/2 paralog divergence between Binimetinib and Trametinib.", s_cap),
    ]))

    story.append(Paragraph("4. Multi-Cell Human TME Cytokine Antagonism: TAMs &amp; CAFs (Part B)", s_h1))
    story.append(Paragraph(
        "Across 4 matched MSK patients (HTA8_1030, HTA8_1023, HTA8_1016, HTA8_1005; 24 runs), native <i>IFNG+TGFB1</i> overrode <i>TGFB1</i> in human <i>SPP1+</i>/<i>GPNMB+</i> TAMs (mean Jaccard 0.411 to <i>IFNG</i> vs. 0.054 to <i>TGFB1</i>; Fig. 3A,C). "
        "Both <i>IFNG</i> and <i>IFNG+TGFB1</i> collapsed the immunosuppressive myeloid program of Bill et al. (<i>Science</i> 2023)—-<i>APOE</i> (4/4, Delta=-0.38 to -0.49), -<i>GPNMB</i> (4/4), -<i>TREM2</i> (4/4), -<i>MRC1</i> (3/4), and -<i>SPP1</i> (rank #1–#3 in 2/4, -0.40 to -0.42)—while strongly igniting +<i>CXCL9</i> (4/4, rank #2–#6), +<i>CXCL10</i> (3/4), +<i>CXCL11</i> (3/4), +<i>GBP1/5</i> (4/4), +<i>STAT1/IRF1/HLA-A/B2M</i> (4/4), and +<i>HLA-DRA</i> (3/4). "
        "Crucially, <i>IFNG+TGFB1</i> amplified <b>+<i>IDO1</i> to rank #1–#2 in 4/4 patients</b> (+0.23) and expanded +<i>CD274</i> (PD-L1) from 1/4 (<i>IFNG</i> alone) to 3/4, explaining why unselected NSCLC <i>Epacadostat+Pembrolizumab</i> trials (KEYNOTE-654 / NCT03322540) failed while nominating TGF-beta-high / <i>SPP1+</i>-TAM-dense tumors as the rational IDO1+PD-1 biomarker niche. "
        "On matched CAFs (Fig. 3B), <i>IFNG</i> collapsed -<i>COL1A1</i> (4/4, -0.34 to -0.55) and -<i>SPARC</i> (4/4, -0.29 to -0.43), reversing Stage IV myofibroblasts under <i>IFNG+TGFB1</i> (-<i>ACTA2</i> #1, -0.46 in HTA8_1030; -<i>COL1A1/3A1/SPARC/1A2</i> #1–#4 in HTA8_1016), while <b>Periostin (+<i>POSTN</i>, 3/4, rank #5–#13)</b> persisted as an IFN-gamma-resistant stromal escape valve.",
        s_body,
    ))

    story.append(KeepTogether([
        scaled_img(FIG / "fig3_tme_tam_caf_reprogramming.png", max_w=6.8*inch, max_h=3.30*inch),
        Paragraph("<b>Figure 3. Native human TME cytokine antagonism across 4 matched MSK LUAD patients.</b> (A) SPP1+/GPNMB+/TREM2+ TAM active Stage-2 residual heatmap demonstrating 4/4 immunosuppressive collapse, 4/4 CXCL9/HLA/B2M activation, and dual IDO1/CD274 checkpoint expansion under IFNG+TGFB1. (B) Matched CAF antifibrotic collapse (COL1A1/SPARC/ACTA2) vs. persistent +POSTN escape valve. (C) Signed Jaccard dominance confirming IFNG overrides TGFB1.", s_cap),
    ]))

    story.append(Paragraph("5. The Translational Cliff, Biochemical Convergence &amp; Validation Blueprint", s_h1))
    story.append(Paragraph(
        "Direct comparison of A549 cell-line leads (Study 1, n=10) against real MSK human LUAD patients (Study 2, n=8; Fig. 4A) exposed two class-replicated escape flips invisible in A549: "
        "<b>Ropivacaine</b> and <b>Levobupivacaine</b> (pairwise <i>J</i>=0.717) flipped from 100% <i>CALR+</i>/<i>SMAD3-</i> and 0% <i>CD274+</i> in A549 to <b>14/16 (87.5%) +<i>CD274</i> (PD-L1) induction</b> in real human LUAD (7/8 each, <i>p</i>=0.001 vs. Aspirin; <i>p</i>&lt;1e-14 vs. all other 14 drugs; 0 published papers in OpenAlex) alongside 8/8 ribosomal suppression (<i>RPS2/18, RPL10</i>) and ChEMBL cardiac hERG (<i>KCNH2</i>, 13–21 uM) liabilities. "
        "Meanwhile, <b>Pitavastatin</b> blindly replicated our ChEMBL finding of potent human <b><i>NR4A2</i>/Nurr1 agonism (EC50=120 nM</b>, PDB 1OVL; Willems et al., <i>Adv. Sci.</i> 2022; active below our 0.5 uM dose, Fig. 4B), driving +<i>NR4A2</i> (6/8, <i>p</i>=0.003) and +<i>B2M</i> (7/8, <i>p</i>=0.005) tightly coupled to <b>+<i>SERPINE1</i> fibrotic escape (7/8, <i>p</i>=0.001; 0% in A549; 0 papers in OpenAlex)</b> and +<i>COL6A3</i> (8/8).",
        s_body,
    ))

    story.append(KeepTogether([
        scaled_img(FIG / "fig4_mechanistic_convergence_blueprint.png", max_w=6.8*inch, max_h=2.85*inch),
        Paragraph("<b>Figure 4. Cell-line-to-patient translational cliff and ChEMBL biochemical target convergence.</b> (A) Paired penetrance shift from A549 (n=10) to real MSK human LUAD (n=8). (B) Normalized ChEMBL -log10(IC50/EC50) potencies relative to our 0.5 uM test dose (pC=6.30), anchoring covalent Afatinib-EGFR (PDB 4G5J), Trametinib-MEK1 (PDB 7JUR), and Pitavastatin dual HMGCR/NR4A2 engagement (PDB 3CCW/1OVL).", s_cap),
    ]))

    story.append(Paragraph(
        "<b>Clinical &amp; Experimental Next Steps.</b> Our findings provide mechanistic support for Phase Ib clinical immunomodulation observed with <i>Afatinib+Pembrolizumab</i> in advanced NSCLC (NCT02364609), nominate <i>Binimetinib</i> (tested with anti-PD-1 in melanoma, NCT05926960) for <i>B2M</i>-low/<i>SMAD3</i>-high LUAD, and warn against unmonitored repurposing of amide anesthetics or lipophilic statins without tracking adaptive <i>CD274</i> and <i>NR4A2</i>–<i>SERPINE1</i> escape. All discoveries are preclinical computational hypotheses requiring direct wet-lab validation in baseline-<i>B2M</i>/<i>STK11</i>-stratified human LUAD organoid + autologous macrophage/CAF co-cultures.",
        s_body,
    ))

    story.append(Paragraph("References &amp; External Database Attribution", s_h1))
    refs = [
        "[1] Mane, P. N. (2026). Modality Siloing, Linear Subspace Rescue, and Multi-Cell Immuno-Sensitizing Drug Repurposing in CellGemma (v1.0.0). <i>Zenodo</i>. https://doi.org/10.5281/zenodo.24750051",
        "[2] HTAN MSK LUAD Cohort (2023). Transcriptional connectivity of regulatory T cells in the tumor microenvironment informs novel combination cancer therapy strategies. <i>Nature Immunology</i>. https://doi.org/10.1038/s41590-023-01504-2",
        "[3] Bill, R. et al. (2023). CXCL9:SPP1 macrophage polarity identifies a network of cellular programs that control human cancers. <i>Science</i> 381:515–524. https://doi.org/10.1126/science.ade2292",
        "[4] Willems, S. et al. (2022). Nurr1 Modulation Mediates Neuroprotective Effects of Statins. <i>Advanced Science</i> 9:2104640. https://doi.org/10.1002/advs.202104640",
        "[5] Hu, J. et al. (2023). Tumor microenvironment remodeling after neoadjuvant immunotherapy in non-small cell lung cancer. <i>Genome Medicine</i> 15:14. https://doi.org/10.1186/s13073-023-01164-9",
        "[6] Solca, F. et al. (2012). Target binding properties and cellular activity of afatinib (PDB 4G5J). <i>J. Pharmacol. Exp. Ther.</i> 343:342–350. Khan, Z. M. et al. (2020). Structural basis for trametinib at KSR-bound MEK (PDB 7JUR). <i>Nature</i> 588:509–514.",
        "[7] ClinicalTrials.gov: NCT02364609 (Afatinib+Pembrolizumab NSCLC); NCT03322540 (KEYNOTE-654/ECHO-305); NCT05926960 (Encorafenib+Binimetinib+Pembrolizumab). External data retrieved via ChEMBL, Open Targets, OpenAlex, and RCSB PDB.",
    ]
    for r in refs:
        story.append(Paragraph(r, s_ref))

    doc.build(story)
    print(f"Built {PDF_PATH} ({PDF_PATH.stat().st_size:,} B)")


def build_zip():
    with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.write(BASE / "preprint.tex", "preprint.tex")
        zf.write(BASE / "MANUSCRIPT.md", "MANUSCRIPT.md")
        for p in sorted(FIG.glob("fig*.*")):
            zf.write(p, f"figures/{p.name}")
    print(f"Built {ZIP_PATH} ({ZIP_PATH.stat().st_size:,} B)")


if __name__ == "__main__":
    build_pdf()
    build_zip()
