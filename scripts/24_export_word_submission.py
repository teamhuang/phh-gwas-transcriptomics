# -*- coding: utf-8 -*-
"""
24_export_word_submission.py — Export submission-ready Word package (2026-11-27)

Inputs  (results/99_JTM_manuscript/): MAIN_TEXT.md, SUPPLEMENTARY_METHODS.md,
        SUPPLEMENTARY_INDEX.md, TABLE*.md, REFERENCES.md, COVER_LETTER.md, figures/*.pdf
Inputs  (results/...): supplementary CSVs per SUPPLEMENTARY_INDEX.md (S1-S18)
Outputs (results/99_JTM_manuscript/word_submission/):
        01_MAIN_TEXT.docx
        02_SUPPLEMENTARY_METHODS.docx
        03_SUPPLEMENTARY_TABLES.docx  (+ Figure S4)
        04_COVER_LETTER.docx

Formatting: A4, 2.54 cm margins, Times New Roman, double-spaced body (BMC/JTM),
single-spaced tables, landscape sections for wide tables (>7 cols).
Large tables are truncated at MAXROWS with the full-file path stated.
"""
import os, re, glob, math
import pandas as pd
import fitz  # PyMuPDF
from PIL import Image
from docx import Document
from docx.shared import Pt, Cm, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.section import WD_SECTION, WD_ORIENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

ROOT = r"H:\脑积水11-13"
RES = os.path.join(ROOT, "results")
MS = os.path.join(RES, "99_JTM_manuscript")
OUT = os.path.join(MS, "word_submission")
os.makedirs(OUT, exist_ok=True)
FIGDIR = os.path.join(MS, "figures")
MAXROWS = 60          # hard cap for any rendered CSV table
DASH = "—"

# ----------------------------------------------------------------------------- helpers
def set_font(run, size=12, bold=False, italic=False, name="Times New Roman"):
    run.font.name = name
    run.font.size = Pt(size)
    run.font.bold = bold
    run.font.italic = italic
    run.font.color.rgb = RGBColor(0, 0, 0)
    rPr = run._element.get_or_add_rPr()
    rFonts = rPr.find(qn('w:rFonts'))
    if rFonts is None:
        rFonts = OxmlElement('w:rFonts'); rPr.append(rFonts)
    rFonts.set(qn('w:eastAsia'), "Times New Roman")

INLINE = re.compile(r'(\*\*.+?\*\*|\*[^*]+?\*|`[^`]+?`)')
def add_rich(par, text, size=12, base_bold=False):
    """Parse **bold**, *italic*, `code` inline markers into runs."""
    for tok in INLINE.split(text):
        if not tok: continue
        if tok.startswith('**') and tok.endswith('**') and len(tok) > 4:
            set_font(par.add_run(tok[2:-2]), size, bold=True)
        elif tok.startswith('*') and tok.endswith('*') and len(tok) > 2:
            set_font(par.add_run(tok[1:-1]), size, italic=base_bold, bold=base_bold)
        elif tok.startswith('`') and tok.endswith('`') and len(tok) > 2:
            r = par.add_run(tok[1:-1]); set_font(r, size - 1 if size > 9 else size,
                                                 bold=base_bold, name="Consolas")
        else:
            set_font(par.add_run(tok), size, bold=base_bold)

def p_add(doc, text="", size=12, bold=False, italic=False, align=None,
          double=True, space_after=6):
    p = doc.add_paragraph()
    if double:
        p.paragraph_format.line_spacing = 2.0
    else:
        p.paragraph_format.line_spacing = 1.15
    p.paragraph_format.space_after = Pt(space_after)
    if align: p.alignment = align
    if text:
        add_rich(p, text, size=size, base_bold=bold)
    elif bold or italic:
        r = p.add_run(""); set_font(r, size, bold, italic)
    return p

def h_add(doc, text, level=1):
    sizes = {1: 14, 2: 12.5, 3: 12}
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(14 if level == 1 else 10)
    p.paragraph_format.space_after = Pt(6)
    p.paragraph_format.line_spacing = 1.15
    p.paragraph_format.keep_with_next = True
    add_rich(p, text, size=sizes.get(level, 12), base_bold=True)
    return p

def shade(cell, hexcolor):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement('w:shd')
    shd.set(qn('w:val'), 'clear'); shd.set(qn('w:fill'), hexcolor)
    tcPr.append(shd)

def add_table(doc, header, rows, fontsize=9, note=None, caption=None,
              landscape_cols=None):
    """Render a table; switch to a landscape section when wide."""
    ncols = len(header) if header else (len(rows[0]) if rows else 0)
    wide = ncols > 7
    if wide:
        s = doc.add_section(WD_SECTION.NEW_PAGE)
        s.orientation = WD_ORIENT.LANDSCAPE
        s.page_width, s.page_height = Cm(29.7), Cm(21.0)
        for m in ('left_margin', 'right_margin'): setattr(s, m, Cm(1.8))
        for m in ('top_margin', 'bottom_margin'): setattr(s, m, Cm(1.8))
    if caption:
        p = doc.add_paragraph(); p.paragraph_format.space_after = Pt(4)
        p.paragraph_format.line_spacing = 1.15
        add_rich(p, caption, size=10.5, base_bold=True)
    t = doc.add_table(rows=1 if header else 0, cols=ncols)
    t.style = 'Table Grid'; t.alignment = WD_TABLE_ALIGNMENT.CENTER
    t.autofit = True
    if header:
        for j, h in enumerate(header):
            c = t.rows[0].cells[j]; c.text = ""
            par = c.paragraphs[0]; par.paragraph_format.line_spacing = 1.0
            add_rich(par, str(h), size=fontsize, base_bold=True)
            shade(c, "D9D9D9")
    for row in rows:
        cells = t.add_row().cells
        for j, v in enumerate(row):
            if j >= ncols: break
            c = cells[j]; c.text = ""
            par = c.paragraphs[0]; par.paragraph_format.line_spacing = 1.0
            add_rich(par, str(v), size=fontsize)
    if note:
        p = doc.add_paragraph(); p.paragraph_format.space_before = Pt(4)
        p.paragraph_format.line_spacing = 1.15
        add_rich(p, note, size=9)
    if wide:
        s = doc.add_section(WD_SECTION.NEW_PAGE)
        s.orientation = WD_ORIENT.PORTRAIT
        s.page_width, s.page_height = Cm(21.0), Cm(29.7)
        for m in ('left_margin', 'right_margin', 'top_margin', 'bottom_margin'):
            setattr(s, m, Cm(2.54))
    return t

def fmt(v, sig=3):
    """Format a numeric cell."""
    if v is None: return DASH
    if isinstance(v, float):
        if math.isnan(v): return DASH
        if v == 0: return "0"
        a = abs(v)
        if a < 1e-3: return f"{v:.2e}"
        if a < 1: return f"{v:.3g}"
        if a < 100: return f"{v:.3g}"
        return f"{v:.0f}"
    return str(v)

def load_csv(relpath, **kw):
    return pd.read_csv(os.path.join(RES, relpath), **kw)

def rows_from_df(df, cols=None, rename=None, maxrows=MAXROWS):
    if cols: df = df[cols]
    if rename: df = df.rename(columns=rename)
    out = [[fmt(x) for x in r] for r in df.head(maxrows).itertuples(index=False)]
    return out, len(df)

def trunc_note(n, path, extra=None):
    s = f"n = {n}. Full table: {path}"
    if extra: s += ". " + extra
    return "Note: " + s + "."

def add_png(doc, png, width_cm=16.5):
    p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(10)
    p.add_run().add_picture(png, width=Cm(width_cm))

def pdf_to_png(pdf_path, out_png, dpi=200):
    docpdf = fitz.open(pdf_path)
    page = docpdf[0]
    pix = page.get_pixmap(dpi=dpi)
    pix.save(out_png)
    docpdf.close()
    return out_png

def setup_doc():
    doc = Document()
    st = doc.styles['Normal']
    st.font.name = "Times New Roman"; st.font.size = Pt(12)
    st.element.rPr.rFonts.set(qn('w:eastAsia'), "Times New Roman")
    s = doc.sections[0]
    s.page_width, s.page_height = Cm(21.0), Cm(29.7)
    for m in ('left_margin', 'right_margin', 'top_margin', 'bottom_margin'):
        setattr(s, m, Cm(2.54))
    return doc

def page_break(doc):
    doc.add_page_break()

# ----------------------------------------------------------------- MD table parser
def parse_md(path):
    """Return list of blocks: ('h',level,text) ('p',text) ('t',header,rows) ('b',text) ('li',text)"""
    lines = open(path, encoding='utf-8').read().splitlines()
    blocks, i = [], 0
    while i < len(lines):
        ln = lines[i]
        if ln.startswith('|'):
            tbl = []
            while i < len(lines) and lines[i].startswith('|'):
                cells = [c.strip() for c in lines[i].strip().strip('|').split('|')]
                if not all(re.fullmatch(r':?-{2,}:?', c) for c in cells):
                    tbl.append(cells)
                i += 1
            blocks.append(('t', tbl[0], tbl[1:])); continue
        if ln.startswith('### '):   blocks.append(('h', 3, ln[4:].strip()))
        elif ln.startswith('## '):  blocks.append(('h', 2, ln[3:].strip()))
        elif ln.startswith('# '):   blocks.append(('h', 1, ln[2:].strip()))
        elif ln.startswith('> '):   blocks.append(('b', ln[2:].strip()))
        elif re.match(r'^\s*[-*] ', ln): blocks.append(('li', re.sub(r'^\s*[-*] ', '', ln)))
        elif re.match(r'^\s*\d+\. ', ln): blocks.append(('li', re.sub(r'^\s*\d+\. ', '', ln)))
        elif ln.strip() and ln.strip() != '---': blocks.append(('p', ln.strip()))
        i += 1
    return blocks

def render_md(doc, path, skip_headings=(), base_size=12):
    for kind, *payload in parse_md(path):
        if kind == 'h':
            txt = payload[1]
            if any(s.lower() in txt.lower() for s in skip_headings): continue
            h_add(doc, txt, level=payload[0])
        elif kind == 'p':  p_add(doc, payload[0], size=base_size)
        elif kind == 'b':
            p = doc.add_paragraph(); p.paragraph_format.left_indent = Cm(0.75)
            p.paragraph_format.line_spacing = 1.15
            add_rich(p, payload[0], size=base_size - 1)
        elif kind == 'li':
            p = doc.add_paragraph(style='List Bullet' if False else None)
            p.paragraph_format.left_indent = Cm(0.75)
            p.paragraph_format.line_spacing = 1.15
            add_rich(p, "•  " + payload[0], size=base_size)
        elif kind == 't':
            header, rows = payload
            add_table(doc, header, rows, fontsize=9)

# ============================================================================ 1. MAIN TEXT
def build_main():
    doc = setup_doc()
    # ---- title page
    p = p_add(doc, "Integrative genetic and transcriptomic prioritization of "
                   "candidate regulatory loci for subarachnoid hemorrhage and "
                   "hydrocephalus", size=16, bold=True,
              align=WD_ALIGN_PARAGRAPH.CENTER, double=False, space_after=18)
    p_add(doc, "[Authors to be completed]", size=12,
          align=WD_ALIGN_PARAGRAPH.CENTER, double=False)
    p_add(doc, "[Affiliations to be completed]", size=12,
          align=WD_ALIGN_PARAGRAPH.CENTER, double=False)
    p_add(doc, "[Corresponding author: name, email to be completed]", size=12,
          align=WD_ALIGN_PARAGRAPH.CENTER, double=False, space_after=18)
    p_add(doc, "Journal of Translational Medicine — Research article", size=12,
          align=WD_ALIGN_PARAGRAPH.CENTER, double=False)
    page_break(doc)
    blocks = parse_md(os.path.join(MS, "manuscript", "MAIN_TEXT.md"))
    in_refs = False
    for kind, *payload in blocks:
        if kind == 'h':
            lvl, txt = payload
            if txt == "Integrative genetic and transcriptomic prioritization of candidate regulatory loci for subarachnoid hemorrhage and hydrocephalus":
                continue
            if txt.strip() == "## Figure legends" or txt == "Figure legends":
                in_refs = False
            h_add(doc, txt, level=lvl); continue
        if kind == 'p':  p_add(doc, payload[0]); continue
        if kind == 'b':
            p = doc.add_paragraph(); p.paragraph_format.left_indent = Cm(0.75)
            p.paragraph_format.line_spacing = 1.15
            add_rich(p, payload[0], size=11); continue
        if kind == 'li':
            p = doc.add_paragraph(); p.paragraph_format.left_indent = Cm(0.75)
            p.paragraph_format.line_spacing = 1.5
            add_rich(p, "•  " + payload[0]); continue
        if kind == 't':
            header, rows = payload
            cap = "Main table (see Tables section)" if header else ""
            add_table(doc, header, rows, fontsize=9)
            continue
    # ---- References section from REFERENCES.md (cleaned)
    page_break(doc)
    h_add(doc, "References", 1)
    refs_md = os.path.join(MS, "manuscript", "REFERENCES.md")
    for kind, *payload in parse_md(refs_md):
        if kind != 'li': continue
        txt = payload[0]
        # strip trailing internal annotation " — *...*" and [verify] markers
        txt = re.sub(r'\s*—\s*\*.*?\*\s*$', '', txt)
        txt = txt.replace('[verify]', '').replace('**', '')
        txt = re.sub(r'\s+', ' ', txt).strip()
        p = doc.add_paragraph(); p.paragraph_format.line_spacing = 1.5
        p.paragraph_format.left_indent = Cm(0.75)
        p.paragraph_format.first_line_indent = Cm(-0.75)
        add_rich(p, txt)
    # ---- Main tables (Table 1-6)
    page_break(doc)
    h_add(doc, "Tables", 1)
    for i in range(1, 7):
        tpath = os.path.join(MS, "tables", f"TABLE{i}_*.md")
        hits = glob.glob(tpath)
        if not hits: continue
        page_break(doc) if i > 1 else None
        render_md(doc, hits[0])
    # ---- Figure legends + figures
    page_break(doc)
    h_add(doc, "Figure legends", 1)
    legend_started = False
    for kind, *payload in blocks:
        if kind == 'h' and payload[1].strip().lower() == 'figure legends':
            legend_started = True; continue
        if legend_started and kind in ('p', 'li'):
            p_add(doc, payload[0])
    # figures
    h_add(doc, "Figures", 1)
    figs = [("Figure1_study_design.pdf", "Figure 1."),
            ("Figure2_MR.pdf", "Figure 2."),
            ("Figure3_finemapping.pdf", "Figure 3."),
            ("Figure4_independent_validation.pdf", "Figure 4."),
            ("Figure5_transcriptome_singlecell.pdf", "Figure 5."),
            ("Figure6_target_prioritization.pdf", "Figure 6."),
            ("FigureS4_cross_disease.pdf", "Figure S4.")]
    for pdf, label in figs:
        path = os.path.join(FIGDIR, pdf)
        if not os.path.exists(path):
            p_add(doc, f"[Figure file missing: {pdf}]", italic=True); continue
        png = os.path.join(OUT, os.path.splitext(pdf)[0] + ".png")
        pdf_to_png(path, png)
        add_png(doc, png)
        p_add(doc, label, bold=True, double=False, space_after=12)
    out = os.path.join(OUT, "01_MAIN_TEXT.docx")
    doc.save(out); return out

# ==================================================================== 2. SUPP METHODS
def build_supp_methods():
    doc = setup_doc()
    p_add(doc, "Supplementary Methods", size=16, bold=True,
          align=WD_ALIGN_PARAGRAPH.CENTER, double=False, space_after=6)
    p_add(doc, "Integrative genetic and transcriptomic prioritization of "
               "candidate regulatory loci for subarachnoid hemorrhage and "
               "hydrocephalus", size=12, italic=True,
          align=WD_ALIGN_PARAGRAPH.CENTER, double=False, space_after=12)
    render_md(doc, os.path.join(MS, "supplementary", "SUPPLEMENTARY_METHODS.md"))
    out = os.path.join(OUT, "02_SUPPLEMENTARY_METHODS.docx")
    doc.save(out); return out

# ================================================================ 3. SUPPLEMENTARY TABLES
CAND = ['GCAT', 'CFDP1', 'MICALL1', 'RP11-252K23.2', 'TOMM22', 'TRIOBP',
        'BCAR1', 'H1F0', 'SERPINA3', 'CD1C', 'CTSS', 'AQP1', 'CLDN5']
SIG5 = [('GCAT', 'hydrocephalus'), ('CFDP1', 'sah'), ('MICALL1', 'hydrocephalus'),
        ('RP11-252K23.2', 'sah'), ('TOMM22', 'ich')]

def build_supp_tables():
    doc = setup_doc()
    p_add(doc, "Supplementary Tables", size=16, bold=True,
          align=WD_ALIGN_PARAGRAPH.CENTER, double=False, space_after=6)
    p_add(doc, "Integrative genetic and transcriptomic prioritization of "
               "candidate regulatory loci for subarachnoid hemorrhage and "
               "hydrocephalus", size=12, italic=True,
          align=WD_ALIGN_PARAGRAPH.CENTER, double=False, space_after=12)
    p_add(doc, "Tables S1–S20 are generated from the analysis pipeline's result "
               "CSVs. Where a table is truncated for readability, the note below "
               "the table states the full source file (all values were taken "
               "without modification).", size=10.5, italic=True, double=False)

    def ST(title, header, rows, note=None, fontsize=9):
        p_add(doc, title, size=12, bold=True, double=False, space_after=4)
        add_table(doc, header, rows, fontsize=fontsize, note=note)
        p_add(doc, "", double=False, space_after=2)

    # ---------- S1
    ST("Table S1. Data sources and sample information",
       ["FinnGen endpoint", "Species", "Tissue", "Cases/Controls", "Status"],
       [["G6_HYDROCEPH", "Homo sapiens", "—", "2,897/463,029", "verified"],
        ["G6_HCCOMM", "Homo sapiens", "—", "753/497,451", "verified"],
        ["G6_HCOBSTR", "Homo sapiens", "—", "544/497,451", "verified"],
        ["I9_SAH", "Homo sapiens", "—", "4,180/450,276", "verified"],
        ["I9_ICH", "Homo sapiens", "—", "5,112/450,016", "verified"]],
       note="Source: results/99_report/FINAL_REPORT.md §1.")
    df = load_csv("02_transcriptomics/gse_verification_table.csv")
    r, n = rows_from_df(df, maxrows=99)
    ST("Table S1 (cont.). GEO dataset verification",
       list(df.columns), r, note=trunc_note(n, "results/02_transcriptomics/gse_verification_table.csv"))
    df = load_csv("12_independent_validation/independent_gwas_inventory.csv")
    r, n = rows_from_df(df, maxrows=99)
    ST("Table S1 (cont.). Independent GWAS inventory",
       list(df.columns), r, note=trunc_note(n, "results/12_independent_validation/independent_gwas_inventory.csv"))

    # ---------- S2 (815 forward MR; all rows, key columns)
    df = load_csv("10_genetic_QC/WP1_MR_reanalysis.csv")
    cols = ['gene', 'outcome', 'n_iv', 'iv_tier', 'OR', 'OR_lo', 'OR_hi', 'pval',
            'fdr', 'Q_p', 'egger_intercept_p', 'presso_global_p',
            'steiger_correct', 'loo_min_p', 'f_median', 'single_iv_caveat']
    sub = df[cols].copy()
    sub['OR'] = df['OR'].map(lambda v: f"{v:.3g}")
    sub['OR_lo'] = df['OR_lo'].map(lambda v: f"{v:.3g}")
    sub['OR_hi'] = df['OR_hi'].map(lambda v: f"{v:.3g}")
    r, n = rows_from_df(sub, maxrows=1000)
    ST("Table S2. All 815 forward cis-MR results (with post hoc tier labels)",
       [c.replace('_', ' ') for c in cols], r,
       note=trunc_note(n, "results/10_genetic_QC/WP1_MR_reanalysis.csv",
                       "iv_tier: 1 = multi-IV full sensitivity; 2 = 2–3 IV limited; 3 = single-IV exploratory. "
                       "ORs are on the eQTLGen Z-statistic-derived exposure scale."),
       fontsize=8)

    # ---------- S3 (92 reverse MR locus-level)
    df = load_csv("10_genetic_QC/WP1_reverse_locus_summary.csv")
    cols = ['IV', 'gene', 'outcome', 'n_iv', 'beta', 'beta_lo', 'beta_hi', 'pval',
            'fdr', 'steiger_correct', 'n_genes_sharing_this_locus', 'nearest_symbol',
            'nearest_dist_bp', 'is_nearest_gene', 'interpretation']
    r, n = rows_from_df(df[cols], maxrows=200)
    ST("Table S3. Reverse MR — locus-level reorganization (5 loci × 92 genes)",
       [c.replace('_', ' ') for c in cols], r,
       note=trunc_note(n, "results/10_genetic_QC/WP1_reverse_locus_summary.csv",
                       "All reverse estimates are n_IV=1 Wald ratios; signals concentrate at 5 disease loci and are not used as gene-level causal evidence."),
       fontsize=8)

    # ---------- S4 IV QC
    df = load_csv("10_genetic_QC/WP1_IV_QC.csv")
    mask = pd.Series(False, index=df.index)
    for g, o in SIG5:
        mask |= (df['gene'].astype(str) == g) & (df['outcome_set'].astype(str) == o)
    sub = df[mask]
    cols = ['gene', 'outcome_set', 'SNP', 'effect_allele.exposure',
            'other_allele.exposure', 'beta.exposure', 'se.exposure',
            'pval.exposure', 'F_recomputed', 'F_ok', 'is_palindrome']
    r, n = rows_from_df(sub[cols], maxrows=200)
    ST("Table S4. IV quality control (F recomputation) — FDR-significant pairs shown",
       [c.replace('_', ' ') for c in cols], r,
       note=f"Shown: IVs of the five FDR-significant gene–outcome pairs (n = {n}). "
            "Full table (all 1,875 IV records): results/10_genetic_QC/WP1_IV_QC.csv. "
            "145/1,875 IV records are palindromic with unknown exposure EAF and were excluded from the QC-constrained primary MR.",
       fontsize=8)
    df = load_csv("10_genetic_QC/WP1_LD_crosscheck.csv")
    r, n = rows_from_df(df, maxrows=99)
    ST("Table S4 (cont.). Pairwise LD crosscheck among instruments of significant genes",
       list(df.columns), r, note=trunc_note(n, "results/10_genetic_QC/WP1_LD_crosscheck.csv",
                                            "All pairs r²≤0.001 pass; flags indicate warnings only."))
    df = load_csv("10_genetic_QC/WP1_IV_SNP_reuse.csv")
    r, n = rows_from_df(df, maxrows=400)
    ST("Table S4 (cont.). SNPs reused as instruments across genes",
       list(df.columns), r, note=trunc_note(n, "results/10_genetic_QC/WP1_IV_SNP_reuse.csv",
                                            "Locus-level non-independence; interpreted in Discussion."))
    df = load_csv("10_genetic_QC/WP1_palindrome_sensitivity.csv")
    r, n = rows_from_df(df, maxrows=20)
    ST("Table S4 (cont.). Palindrome sensitivity summary", list(df.columns), r,
       note=trunc_note(n, "results/10_genetic_QC/WP1_palindrome_sensitivity.csv"))
    # S4a external replication per-SNP
    df = load_csv("12_independent_validation/wp3_direction_replication.csv")
    r, n = rows_from_df(df, maxrows=50)
    ST("Table S4a. External replication — per-SNP beta/SE/EAF, ancestry and overlap status",
       list(df.columns), r, note=trunc_note(n, "results/12_independent_validation/wp3_direction_replication.csv"),
       fontsize=8)
    # S4c GCAT
    df = load_csv("10_genetic_QC/GCAT_IV_QC.csv")
    r, n = rows_from_df(df, maxrows=10)
    ST("Table S4c. GCAT per-SNP QC (five archived instruments)", list(df.columns), r,
       note=trunc_note(n, "results/10_genetic_QC/GCAT_IV_QC.csv",
                       "rs112558299 (G/C palindromic) has missing exposure EAF and is excluded under the missing-EAF rule; the primary GCAT estimate uses the four non-palindromic IVs."),
       fontsize=8)
    df = load_csv("10_genetic_QC/GCAT_palindrome_sensitivity_recalculated.csv")
    r, n = rows_from_df(df, maxrows=10)
    ST("Table S4c (cont.). GCAT palindrome sensitivity (direct recalculation)",
       list(df.columns), r,
       note=trunc_note(n, "results/10_genetic_QC/GCAT_palindrome_sensitivity_recalculated.csv",
                       "Five-IV fixed-effect IVW including rs112558299: OR 1.43 [1.16–1.78], P=0.0011, Q_p=0.011 — retained as a deficient-instrument sensitivity, not an alternative primary model."),
       fontsize=8)

    # ---------- S5 fine-mapping
    df = load_csv("11_finemapping/credible_sets.csv")
    r, n = rows_from_df(df, maxrows=100)
    ST("Table S5. Provisional credible sets (original SuSiE screen — archived, not core evidence)",
       list(df.columns), r, note=trunc_note(n, "results/11_finemapping/credible_sets.csv",
                                            "All SuSiE CS/PIP outputs are provisional: the signed-Z and allele-aligned rerun did not converge for GWAS-side inputs and s_rss exceeded the pre-specified 0.05 threshold."),
       fontsize=8)
    df = load_csv("11_finemapping/pip_summary.csv")
    sub = df[df['pip'] >= 0.01].sort_values('pip', ascending=False)
    r, n = rows_from_df(sub, maxrows=120)
    ST("Table S5 (cont.). PIP summary — SNPs with PIP≥0.01",
       list(df.columns), r,
       note=f"Shown: PIP≥0.01 (n = {n}); full table ({len(df)} SNPs): results/11_finemapping/pip_summary.csv.",
       fontsize=8)
    df = load_csv("11_finemapping/wp2_alignment_convergence_diagnostics.csv")
    r, n = rows_from_df(df, maxrows=10)
    ST("Table S5 (cont.). Alignment and convergence diagnostics (signed-Z rerun)",
       list(df.columns), r, note=trunc_note(n, "results/11_finemapping/wp2_alignment_convergence_diagnostics.csv",
                                            "5/5 GWAS-side fits did not converge; only the GCAT eQTL-side fit converged."),
       fontsize=8)
    df = load_csv("11_finemapping/wp2_aligned_credible_set_diagnostics.csv")
    r, n = rows_from_df(df, maxrows=40)
    ST("Table S5 (cont.). Aligned credible-set diagnostics", list(df.columns), r,
       note=trunc_note(n, "results/11_finemapping/wp2_aligned_credible_set_diagnostics.csv"),
       fontsize=8)

    # ---------- S6 colocalization
    df = load_csv("06_coloc_smr/coloc_results.csv")
    r, n = rows_from_df(df, maxrows=400)
    ST("Table S6. Main colocalization results (significance-prefiltered eQTL baseline)",
       list(df.columns), r, note=trunc_note(n, "results/06_coloc_smr/coloc_results.csv"),
       fontsize=8)
    df = load_csv("06_coloc_smr/eqtlgen_blood_unfiltered_coloc.csv")
    r, n = rows_from_df(df, maxrows=60)
    ST("Table S6 (cont.). Unfiltered eQTLGen summary statistics — baseline PP4",
       list(df.columns), r,
       note=trunc_note(n, "results/06_coloc_smr/eqtlgen_blood_unfiltered_coloc.csv",
                       "Present this table next to the main-analysis values: BCAR1/GCAT/H1F0 fall to PP4≈0 with unfiltered statistics (prefilter artifact)."),
       fontsize=8)
    df = load_csv("11_finemapping/coloc_drop_cs_sensitivity.csv")
    r, n = rows_from_df(df, maxrows=30)
    ST("Table S6 (cont.). Drop-CS sensitivity (descriptive; withdrawn from core evidence)",
       list(df.columns), r, note=trunc_note(n, "results/11_finemapping/coloc_drop_cs_sensitivity.csv"),
       fontsize=8)
    df = load_csv("11_finemapping/coloc_prior_sensitivity.csv")
    r, n = rows_from_df(df, maxrows=210)
    ST("Table S6 (cont.). Prior grid sensitivity (198 combinations)", list(df.columns), r,
       note=trunc_note(n, "results/11_finemapping/coloc_prior_sensitivity.csv"), fontsize=8)
    df = load_csv("11_finemapping/coloc_sensitivity.csv")
    r, n = rows_from_df(df, maxrows=20)
    ST("Table S6 (cont.). Window grid sensitivity (15 combinations)", list(df.columns), r,
       note=trunc_note(n, "results/11_finemapping/coloc_sensitivity.csv"), fontsize=8)
    # S6a cross-disease
    df = load_csv("16_cross_disease/cross_disease_coloc.csv")
    r, n = rows_from_df(df, maxrows=20)
    ST("Table S6a. Cross-disease colocalization (route-deciding result)",
       list(df.columns), r,
       note=trunc_note(n, "results/16_cross_disease/cross_disease_coloc.csv",
                       "All 8 pairs PP4<0.02, PP1>0.72; no second phenotype Bonferroni-significant for regional association."),
       fontsize=8)
    df = load_csv("16_cross_disease/cross_disease_direction_table.csv")
    r, n = rows_from_df(df, maxrows=60)
    ST("Table S6a (cont.). Cross-disease regional direction table",
       list(df.columns), r, note=trunc_note(n, "results/16_cross_disease/cross_disease_direction_table.csv"),
       fontsize=8)
    df = load_csv("16_cross_disease/cross_disease_power_table.csv")
    r, n = rows_from_df(df, maxrows=20)
    ST("Table S6a (cont.). Regional association-strength diagnostics",
       list(df.columns), r,
       note=trunc_note(n, "results/16_cross_disease/cross_disease_power_table.csv",
                       "Diagnostics are not a formal numerical power calculation."),
       fontsize=8)
    df = load_csv("16_cross_disease/cross_disease_prior_sensitivity.csv")
    r, n = rows_from_df(df, maxrows=50)
    ST("Table S6a (cont.). Cross-disease prior sensitivity", list(df.columns), r,
       note=trunc_note(n, "results/16_cross_disease/cross_disease_prior_sensitivity.csv"),
       fontsize=8)

    # ---------- S7 SMR/HEIDI
    df = load_csv("06_coloc_smr/smr_heidi_summary.csv")
    sub = df[df['gene_symbol'].isin(CAND)]
    cols = ['gene_symbol', 'probeID', 'outcome', 'topSNP', 'b_SMR', 'p_SMR',
            'p_HEIDI', 'nsnp_HEIDI', 'fdr_within_outcome', 'pass', 'pass_within']
    r, n = rows_from_df(sub[cols], maxrows=80)
    ST("Table S7. SMR/HEIDI results — candidate genes shown",
       [c.replace('_', ' ') for c in cols], r,
       note=f"Shown: candidate genes (n = {n} tests). Full table (78,505 tests): "
            "results/06_coloc_smr/smr_heidi_summary.csv. HEIDI and coloc.abf are "
            "reported side by side; neither resolves signal-specific attribution.",
       fontsize=8)

    # ---------- S8 brain regions
    df = load_csv("06_coloc_smr/gtex_brain_direction_replication.csv")
    ok = df.dropna(subset=['brain_p'])
    idx = ok.groupby(['gene', 'tissue'])['brain_p'].idxmin()
    sub = ok.loc[idx]
    cols = ['gene', 'tissue', 'tissue_n', 'iv_snp', 'brain_b', 'brain_se', 'brain_p',
            'eqtlgen_b', 'eqtlgen_p', 'allele_aligned', 'dir_concordant']
    r, n = rows_from_df(sub[cols], maxrows=400)
    ST("Table S8. Brain-region eQTL replication (13 GTEx v10 regions) — per gene×region lead SNP",
       [c.replace('_', ' ') for c in cols], r,
       note=f"Shown: lead SNP per gene×region (n = {n} rows); full table (32,877 rows): "
            "results/06_coloc_smr/gtex_brain_direction_replication.csv.",
       fontsize=8)
    df = load_csv("06_coloc_smr/gtex_brain_coloc.csv")
    r, n = rows_from_df(df, maxrows=600)
    ST("Table S8 (cont.). Brain-region colocalization (13 regions)",
       list(df.columns), r, note=trunc_note(n, "results/06_coloc_smr/gtex_brain_coloc.csv"),
       fontsize=8)
    df = load_csv("06_coloc_smr/gtex_brain_coloc_locus_summary.csv")
    r, n = rows_from_df(df, maxrows=10)
    ST("Table S8 (cont.). Brain-region colocalization locus summary", list(df.columns), r,
       note=trunc_note(n, "results/06_coloc_smr/gtex_brain_coloc_locus_summary.csv"),
       fontsize=8)

    # ---------- S9 confounder
    df = load_csv("09_confounder/confounder_iv_assoc.csv")
    sub = df[df['conf_significant'].astype(bool)] if 'conf_significant' in df else df
    cols = ['SNP', 'gene', 'outcome_set', 'endpoint', 'conf_label', 'conf_p',
            'conf_beta_on_ea', 'beta_out_on_ea', 'dir_conf_vs_disease',
            'dir_conf_vs_exposure']
    r, n = rows_from_df(sub[cols], maxrows=160)
    ST("Table S9. IV confounder scan — significant associations",
       [c.replace('_', ' ') for c in cols], r,
       note=f"Shown: significant associations (n = {n}); full table (31,875 tests): "
            "results/09_confounder/confounder_iv_assoc.csv.",
       fontsize=8)
    df = load_csv("09_confounder/confounder_direction_stability.csv")
    r, n = rows_from_df(df, maxrows=40)
    ST("Table S9 (cont.). Direction stability (28 independent units)", list(df.columns), r,
       note=trunc_note(n, "results/09_confounder/confounder_direction_stability.csv",
                       "Only RP11-252K23.2 shows stable reverse-direction confounding."),
       fontsize=8)
    df = load_csv("09_confounder/confounder_shared_snp_direction.csv")
    r, n = rows_from_df(df, maxrows=5)
    ST("Table S9 (cont.). Shared-SNP direction across genes", list(df.columns), r,
       note=trunc_note(n, "results/09_confounder/confounder_shared_snp_direction.csv"),
       fontsize=8)

    # ---------- S10 GRCh offset audit
    df = load_csv("09_confounder/grch_offset_summary.csv")
    r, n = rows_from_df(df, maxrows=20)
    ST("Table S10. GRCh37/38 offset audit — summary metrics", list(df.columns), r,
       note=trunc_note(n, "results/09_confounder/grch_offset_summary.csv",
                       "Median offset 327 kb, max 2.87 Mb → all cross-database matching by rsID-exact."),
       fontsize=8)
    df = load_csv("01_data/iv_snp_grch37_grch38_offsets.csv")
    r, n = rows_from_df(df, maxrows=380)
    ST("Table S10 (cont.). Per-SNP GRCh37/38 offsets (369 IV SNPs)", list(df.columns), r,
       note=trunc_note(n, "results/01_data/iv_snp_grch37_grch38_offsets.csv"), fontsize=8)

    # ---------- S11 DEG top tables
    for f in sorted(glob.glob(os.path.join(RES, "02_transcriptomics", "GSE*_full_topTable.csv"))):
        gse = re.search(r'(GSE\d+)', os.path.basename(f)).group(1)
        df = pd.read_csv(f)
        cand_mask = df['gene'].isin(CAND)
        top = df.nsmallest(20, 'P.Value')
        sub = pd.concat([df[cand_mask], top]).drop_duplicates()
        sub = sub.sort_values('P.Value')
        cols = ['gene', 'logFC', 't', 'P.Value', 'adj.P.Val']
        r, n = rows_from_df(sub[cols], maxrows=80)
        ST(f"Table S11. Differential expression — {gse} (candidate genes + top 20 by P)",
           cols, r,
           note=f"Shown: candidate genes plus the 20 smallest-P genes (n = {n} rows); "
                f"full table ({len(df)} genes): results/02_transcriptomics/{os.path.basename(f)}.",
           fontsize=8)

    # ---------- S12 WGCNA
    df = load_csv("03_wgcna/module_trait_cor.csv")
    r, n = rows_from_df(df, maxrows=20)
    ST("Table S12. WGCNA module–trait correlations (pooled)", list(df.columns), r,
       note=trunc_note(n, "results/03_wgcna/module_trait_cor.csv"), fontsize=8)
    df = load_csv("03_wgcna/GO_enrichment.csv")
    sub = df[df['p.adjust'] < 0.05] if 'p.adjust' in df else df
    r, n = rows_from_df(sub, maxrows=130)
    ST("Table S12 (cont.). GO enrichment (FDR<0.05 shown)",
       list(df.columns), r,
       note=f"Shown: FDR<0.05 (n = {n}); full table ({len(df)} terms): results/03_wgcna/GO_enrichment.csv.",
       fontsize=8)
    df = load_csv("03_wgcna/KEGG_enrichment.csv")
    r, n = rows_from_df(df, maxrows=40)
    ST("Table S12 (cont.). KEGG enrichment", list(df.columns), r,
       note=trunc_note(n, "results/03_wgcna/KEGG_enrichment.csv"), fontsize=8)
    df = load_csv("03_wgcna/module_hub_genes.csv")
    r, n = rows_from_df(df, maxrows=25)
    ST("Table S12 (cont.). Module hub genes", list(df.columns), r,
       note=trunc_note(n, "results/03_wgcna/module_hub_genes.csv"), fontsize=8)
    df = load_csv("03_wgcna/ppi_hub_genes.csv")
    r, n = rows_from_df(df, maxrows=15)
    ST("Table S12 (cont.). PPI hub genes", list(df.columns), r,
       note=trunc_note(n, "results/03_wgcna/ppi_hub_genes.csv"), fontsize=8)
    df = load_csv("03_wgcna/gene_module_all.csv")
    sub = df[df['gene'].isin(CAND)]
    r, n = rows_from_df(sub, maxrows=30)
    ST("Table S12 (cont.). Gene–module membership — candidate genes",
       list(df.columns), r,
       note=f"Shown: candidate genes (n = {n}); full table (2,000 genes): results/03_wgcna/gene_module_all.csv.",
       fontsize=8)

    # ---------- S13 ML
    for name, title in [("algorithm_results.csv", "Algorithms and selected features"),
                        ("auc_results.csv", "Per-gene AUC (exploratory; nested CV not implemented)"),
                        ("selected_genes.csv", "Feature-ranking intersection (≥2 algorithms)")]:
        df = load_csv(f"04_ml/{name}")
        r, n = rows_from_df(df, maxrows=20)
        ST(f"Table S13. Machine-learning feature ranking — {title}", list(df.columns), r,
           note=trunc_note(n, f"results/04_ml/{name}",
                           "The ML module (AUC 0.885) is a feature-ranking tool only; nested CV was not implemented and no diagnostic value is claimed."),
           fontsize=8)

    # ---------- S14 single-cell
    df = load_csv("07_singlecell/candidate_gene_celltype_expression.csv")
    sub = df[df['human_gene'].isin(CAND)]
    cols = ['human_gene', 'mouse_gene', 'celltype', 'n_cells', 'mean_expr', 'pct_exp']
    r, n = rows_from_df(sub[cols], maxrows=100)
    ST("Table S14. Single-cell gene localization — healthy choroid plexus atlas (GSE168704), candidate genes",
       cols, r,
       note=f"Shown: candidate genes (n = {n} rows); full table (23,976 rows): "
            "results/07_singlecell/candidate_gene_celltype_expression.csv.",
       fontsize=8)
    df = load_csv("14_disease_singlecell/candidate_gene_phh_localization.csv")
    r, n = rows_from_df(df, maxrows=60)
    ST("Table S14 (cont.). Candidate genes in the PHH model (GSE272062) — refitted edgeR QL fits",
       list(df.columns), r,
       note=trunc_note(n, "results/14_disease_singlecell/candidate_gene_phh_localization.csv",
                       "Contrast LPA minus vehicle; 0/48 tests FDR<0.05."),
       fontsize=8)
    df = load_csv("14_disease_singlecell/GSE272062_pseudobulk_DEG.csv")
    sub = df[df['gene'].isin([g for g in CAND if g != 'RP11-252K23.2'])]
    r, n = rows_from_df(sub, maxrows=80)
    ST("Table S14 (cont.). Full pseudobulk DEG table — candidate genes",
       list(df.columns), r,
       note=f"Shown: candidate genes (n = {n} rows); full table (116,157 rows): "
            "results/14_disease_singlecell/GSE272062_pseudobulk_DEG.csv.",
       fontsize=8)
    df = load_csv("14_disease_singlecell/GSE272062_celltype_proportions.csv")
    r, n = rows_from_df(df, maxrows=15)
    ST("Table S14 (cont.). Cell-type proportions LPA vs vehicle (Wilcoxon)",
       list(df.columns), r,
       note=trunc_note(n, "results/14_disease_singlecell/GSE272062_celltype_proportions.csv",
                       "0/8 significant after BH correction."),
       fontsize=8)

    # ---------- S15 targets
    for name, title in [("gene_function_evidence.csv", "Gene function evidence"),
                        ("drug_target_evidence.csv", "Drug-at-target evidence"),
                        ("targetability_summary.csv", "Targetability summary (T1–T4 tiers)")]:
        df = load_csv(f"15_translational_target/{name}")
        r, n = rows_from_df(df, maxrows=20)
        ST(f"Table S15. Therapeutic target evidence — {title}", list(df.columns), r,
           note=trunc_note(n, f"results/15_translational_target/{name}"), fontsize=8)

    # ---------- S16 conditional coloc audit
    df = load_csv("11_finemapping/conditional_coloc_results.csv")
    r, n = rows_from_df(df, maxrows=30)
    ST("Table S16. Conditional colocalization audit trail (archived; not used as evidence)",
       list(df.columns), r,
       note=trunc_note(n, "results/11_finemapping/conditional_coloc_results.csv",
                       "Built and debugged through three defects; produced systematic artifacts (PP4→1.0 for baseline-zero genes). "
                       "Archive note file: results/11_finemapping/conditional_coloc_results_invalid_noop.txt. "
                       "Residual z-vectors (102,591 rows): results/11_finemapping/conditional_z_vectors.csv."),
       fontsize=8)
    noop = os.path.join(RES, "11_finemapping", "conditional_coloc_results_invalid_noop.txt")
    if os.path.exists(noop):
        txt = open(noop, encoding='utf-8', errors='replace').read().strip()
        p_add(doc, "Table S16 (cont.). Archive note (verbatim)", size=12, bold=True,
              double=False, space_after=4)
        for line in txt.splitlines():
            p = doc.add_paragraph(); p.paragraph_format.line_spacing = 1.0
            set_font(p.add_run(line), 9, name="Consolas")

    # ---------- S17 methods supplement pointer
    p_add(doc, "Table S17. Methods supplement (text)", size=12, bold=True,
          double=False, space_after=4)
    p_add(doc, "The complete methods supplement (pipeline WP1–WP5 decision criteria, "
               "coloc.susie infeasibility, conditional-coloc artifact history, lossless "
               "extraction verification) is provided as the separate file "
               "02_SUPPLEMENTARY_METHODS.docx in this submission package. Full text "
               "source: results/99_report/WP1_WP2_METHODS_RESULTS.md and repository "
               "README audit blocks.", size=10.5)

    # ---------- S18 PHH effect sizes
    df = load_csv("99_JTM_manuscript/supplementary/S18_PHH_effect_sizes.csv")
    r, n = rows_from_df(df, maxrows=60)
    ST("Table S18. PHH model effect sizes (logFC, F, exact P/FDR, detection rates)",
       list(df.columns), r,
       note=trunc_note(n, "results/99_JTM_manuscript/supplementary/S18_PHH_effect_sizes.csv",
                       "Contrast LPA minus vehicle from saved edgeR quasi-likelihood fits; detection rates computed within treatment group."),
       fontsize=8)

    # ---------- S4d CFDP1 sensitivity suite
    df = load_csv("20_cfdp1_sensitivity/S4d_CFDP1_sensitivity_master.csv")
    r, n = rows_from_df(df, maxrows=25)
    ST("Table S4d. CFDP1→SAH full sensitivity suite (FinnGen primary estimate; "
       "TwoSampleMR 0.7.14, seed 42 where applicable)",
       list(df.columns), r,
       note=trunc_note(n, "results/20_cfdp1_sensitivity/S4d_CFDP1_sensitivity_master.csv",
                       "Per-IV confounder associations and direction-stability details are in Table S9; "
                       "rs1017239 is the only IV with a direction-unstable confounder association (CHD/MI, 2/5 outcomes opposite)."),
       fontsize=8)

    # ---------- S19 candidate GO annotations
    df = load_csv("19_functional_annotation/candidate_genes_direct_GO_annotations.csv")
    r, n = rows_from_df(df, maxrows=240)
    ST("Table S19. Candidate-gene direct GO annotations (10 genes; BP/CC; "
       "direct term mapping only — no inter-gene overrepresentation model was fitted)",
       list(df.columns), r,
       note=trunc_note(n, "results/19_functional_annotation/candidate_genes_direct_GO_annotations.csv",
                       "Direct GO annotations from org.Hs.eg.db/GO.db; hypothesis-level biology, not enriched pathways."),
       fontsize=8)

    # ---------- S20 independent validation MR (v7.1)
    dfs = load_csv("17_gtex_brain_gcat_validation/gcat_gtex_brain_mr.csv")
    keep_a = [c for c in ["rsid", "ref", "alt", "maf", "beta_expo", "se_expo", "F_expo",
                          "beta_out_aligned", "se_out", "wald", "or", "or_lo", "or_hi",
                          "p_wald", "steiger_correct", "allele_aligned",
                          "exposure", "outcome", "design"] if c in dfs.columns]
    dfs_s = dfs[keep_a]
    r, n = rows_from_df(dfs_s, maxrows=20)
    ST("Table S20a. GCAT spinal-cord tissue-side directional-consistency analysis — GTEx v10 cis-eQTL "
       "(single-IV Wald; 64 panel-covered genome-wide-significant spinal-cord signals collapse to one LD block at r2<0.001; "
       "full diagnostics incl. r2 vs whole-blood IVs in the source CSV)",
       list(dfs_s.columns), r,
       note=trunc_note(n, "results/17_gtex_brain_gcat_validation/gcat_gtex_brain_mr.csv",
                       "Exposure: eQTL Catalogue GTEx v10 spinal cord (n=203, quantile-normalised). Outcome: FinnGen R12 G6_HYDROCEPH. "
                       "LD vs whole-blood instruments: rs11703407-rs1129448 r2=0.61; other pairs r2<=0.058 (gcat_iv_ld_crosscheck.csv)."),
       fontsize=8)
    dfb = load_csv("18_independent_sah_cfdp1_mr/cfdp1_independent_sah_mr.csv")
    r, n = rows_from_df(dfb, maxrows=10)
    ST("Table S20b. CFDP1 external-outcome MR — UKB+BBJ SAH meta (4-IV IVW) and "
       "its FinnGen-free BBJ-only component (single-IV Wald; partially overlapping sources)",
       list(dfb.columns), r,
       note=trunc_note(n, "results/18_independent_sah_cfdp1_mr/cfdp1_independent_sah_mr.csv",
                       "Variants bridged by chr+pos+alleles (GRCh37); effect alleles aligned to exposure."),
       fontsize=8)
    dfc = load_csv("18_independent_sah_cfdp1_mr/cfdp1_iv_ukbbbj_sah_harmonised.csv")
    dfd = load_csv("18_independent_sah_cfdp1_mr/cfdp1_iv_bbj_sah_harmonised.csv")
    r, n = rows_from_df(pd.concat([dfc, dfd], ignore_index=True), maxrows=20)
    ST("Table S20c. CFDP1 per-SNP harmonised statistics in the partially overlapping UKB+BBJ and BBJ-only SAH sources",
       list(r.columns) if hasattr(r, "columns") else list(dfc.columns), r,
       note=trunc_note(n, "results/18_independent_sah_cfdp1_mr/cfdp1_iv_*_harmonised.csv",
                       "Only rs1017239 has nominal independent signal (P=0.0023 UKB+BBJ; P=0.0087 BBJ-only)."),
       fontsize=8)

    # ---------- Figure S4
    page_break(doc)
    h_add(doc, "Supplementary Figure", 1)
    s4pdf = os.path.join(FIGDIR, "FigureS4_cross_disease.pdf")
    png = os.path.join(OUT, "FigureS4_cross_disease.png")
    if os.path.exists(s4pdf):
        pdf_to_png(s4pdf, png)
        add_png(doc, png, width_cm=16.5)
        p_add(doc, "Figure S4. Post hoc cross-disease colocalization at two loci for "
                   "eight outcome pairs: PP1, PP3 and PP4 under the main prior, with "
                   "regional minimum P values. Low PP4 denotes no evidence of sharing; "
                   "the second phenotype lacked Bonferroni-significant regional "
                   "association in all pairs, so absence of a shared variant cannot "
                   "be inferred.", size=10.5, double=False)
    out = os.path.join(OUT, "03_SUPPLEMENTARY_TABLES.docx")
    doc.save(out); return out

# ==================================================================== 4. COVER LETTER
def build_cover():
    doc = setup_doc()
    p_add(doc, "Cover Letter", size=14, bold=True, align=WD_ALIGN_PARAGRAPH.CENTER,
          double=False, space_after=12)
    render_md(doc, os.path.join(MS, "COVER_LETTER.md"), base_size=12)
    out = os.path.join(OUT, "04_COVER_LETTER.docx")
    doc.save(out); return out

if __name__ == "__main__":
    print(build_main())
    print(build_supp_methods())
    print(build_supp_tables())
    print(build_cover())
    print("DONE")
