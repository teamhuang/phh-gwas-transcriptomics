# -*- coding: utf-8 -*-
"""
28_scale_audit.py - Exposure-scale audit of the two mainline MR pairs.

Finding being tested
--------------------
For every instrument the pipeline's beta.exposure/se.exposure reproduces the raw
eQTLGen Z statistic exactly (verified below, |Z| comparison).  But the pipeline's
beta.exposure does NOT equal Z/sqrt(N) for all instruments: it does for the two
lead SNPs (GCAT rs1129448, CFDP1 rs1017239) and for none of the other six.  A
per-SNP exposure rescale factor f changes the Wald ratio (b_out/b_exp) and hence
the OR magnitude, so the two mainline ORs are re-estimated here on the raw
eQTLGen beta/SE as distributed.

What is and is not affected
----------------------------
- Directions, p-values and instrument set: unaffected (Z is unchanged).
- OR magnitudes: potentially affected, because per-IV scaling differs.

Outputs (results/21_scale_audit/):
    GCAT_raw_scale_per_iv.csv     5 GCAT IVs, raw + pipeline side by side
    GCAT_raw_scale_recompute.csv  4 non-palindromic IVs + IVW (raw scale)
    GCAT_raw_scale_5iv_palindromic.csv  archived 5-IV row (incl. palindromic)
    CFDP1_raw_scale_recompute.csv  4 IVs + IVW (raw scale)
    scale_factor_per_iv.csv        implied f per instrument, both genes
    scale_audit_summary.csv        machine-readable comparison table
    scale_audit_summary.txt        human-readable comparison table
"""
import os
import numpy as np
import pandas as pd
from scipy import stats as st

ROOT = os.environ.get("PHH_PROJECT_ROOT", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(RES, "21_scale_audit")
os.makedirs(OUT, exist_ok=True)

RAW_TSV = os.path.join(RES, "01_data", "eQTLGen_full_eqtl_summary.tsv")
PROBE = {"GCAT": "ENSG00000100116", "CFDP1": "ENSG00000153774"}

# 5th GCAT IV is A/C palindromic with missing exposure EAF -> excluded from the
# primary model; retained here only to re-check the archived 5-IV sensitivity.
GCAT_IVS = ["rs1129448", "rs186669991", "rs75464485", "rs111501686", "rs112558299"]
GCAT_IVS_PAL = ["rs112558299"]
CFDP1_IVS = ["rs1017239", "rs144287946", "rs66685023", "rs7206731"]

N_EQTLGEN = 31684


def read_raw(need):
    """Stream the 14 GB file and keep only rows for the IVs we need."""
    rows = []
    cols = ["SNP", "A1", "A2", "Freq", "Probe", "b", "SE", "p", "Orientation"]
    for ch in pd.read_csv(RAW_TSV, sep="\t", chunksize=500000, usecols=cols):
        hit = ch[ch["SNP"].isin(need)]
        if len(hit):
            rows.append(hit)
    return pd.concat(rows, ignore_index=True)


def ivw_fixed(b, se):
    """TwoSampleMR-style fixed-effect IVW with Cochran Q.

    Kept for the fixed-effect (audit) column only. The estimator of record for
    this project is TwoSampleMR::mr_ivw (multiplicative random effects): its
    standard error is the fixed-effect SE multiplied by sqrt(max(1, Q/df)).
    Reporting only the fixed-effect SE inflates significance whenever Q > df
    (e.g. GCAT on the raw scale, Q=7.55 on df=3 -> se x 1.587).
    """
    b = np.asarray(b, float); se = np.asarray(se, float)
    w = 1.0 / se ** 2
    beta = np.sum(w * b) / np.sum(w)
    se_b = np.sqrt(1.0 / np.sum(w))
    q = float(np.sum(w * (b - beta) ** 2))
    df = len(b) - 1
    q_p = float(st.chi2.sf(q, df)) if df > 0 else float("nan")
    return beta, se_b, q, q_p


def ivw_mre(b, se):
    """TwoSampleMR::mr_ivw estimator: multiplicative random-effects IVW.

    se = se_fixed * sqrt(max(1, Q/df)); Q attenuated only when it exceeds df.
    Verified to reproduce the locked 815-test screen (script 25) to <6e-10.
    """
    b = np.asarray(b, float); se = np.asarray(se, float)
    w = 1.0 / se ** 2
    beta = np.sum(w * b) / np.sum(w)
    se_fe = np.sqrt(1.0 / np.sum(w))
    q = float(np.sum(w * (b - beta) ** 2))
    df = len(b) - 1
    q_p = float(st.chi2.sf(q, df)) if df > 0 else float("nan")
    sigma2 = max(1.0, q / df) if df > 0 else 1.0
    se_mre = se_fe * np.sqrt(sigma2)
    return beta, se_fe, se_mre, q, q_p, sigma2


def one_gene(gene, ivs, pipe_path, pipe_beta, pipe_se, outcome_beta, outcome_se):
    raw = read_raw(ivs)
    raw = raw[raw["Probe"] == PROBE[gene]].set_index("SNP")
    rec = []
    for snp in ivs:
        r = raw.loc[snp]
        pb, ps = pipe_beta[snp], pipe_se[snp]
        ob, ose = outcome_beta[snp], outcome_se[snp]
        f = pb / r["b"]                       # implied exposure scale factor
        z_raw = r["b"] / r["SE"]
        z_pipe = pb / ps
        rec.append({
            "gene": gene, "SNP": snp,
            "raw_b": r["b"], "raw_SE": r["SE"], "raw_p": r["p"], "raw_Freq": r["Freq"],
            "A1": r["A1"], "A2": r["A2"], "Orientation": r["Orientation"],
            "pipe_beta_exposure": pb, "pipe_se_exposure": ps,
            "scale_factor_pipe_over_raw": f,
            # relative tolerance: the pipeline beta equals |Z|/sqrt(N) only for
            # the two lead SNPs (rel. diff ~1e-5 or less); the other six are off
            # by 1.4x-2.1x, far beyond any rounding of the source file.
            "pipe_beta_equals_Z_over_sqrtN": bool(
                abs(pb - abs(z_raw) / np.sqrt(N_EQTLGEN)) / abs(z_raw / np.sqrt(N_EQTLGEN)) < 1e-3),
            "z_abs_raw": abs(z_raw), "z_abs_pipeline": abs(z_pipe),
            "beta_outcome": ob, "se_outcome": ose,
            "wald_pipe": ob / pb, "wald_pipe_se": abs(ose / pb),
            "wald_raw": ob / r["b"], "wald_raw_se": abs(ose / r["b"]),
        })
    d = pd.DataFrame(rec)
    return d


def summarise(d, gene, note):
    """Both estimators, both scales, so the fixed-effect column is never mistaken
    for the estimator of record."""
    out = []
    for scale, bc, sc in [("pipeline", "wald_pipe", "wald_pipe_se"),
                          ("raw", "wald_raw", "wald_raw_se")]:
        b, se_fe, se_mre, q, qp, sig2 = ivw_mre(d[bc], d[sc])
        for est, se in [("mre", se_mre), ("fe", se_fe)]:
            out.append({
                "gene": gene, "design": note, "scale": scale, "estimator": est,
                "n_iv": len(d), "beta": b, "OR": np.exp(b),
                "OR_lo": np.exp(b - 1.96 * se), "OR_hi": np.exp(b + 1.96 * se),
                "se": se,
                "p": float(st.norm.sf(abs(b / se)) * 2),
                "Q": q, "Q_p": qp, "sigma2_mre": sig2,
            })
    return pd.DataFrame(out)


# ---------------------------------------------------------------- GCAT
gc = pd.read_csv(os.path.join(RES, "10_genetic_QC", "GCAT_IV_QC.csv"))
assert set(GCAT_IVS) == set(gc["SNP"]), set(gc["SNP"])
pipe_beta = gc.set_index("SNP")["beta.exposure"].to_dict()
pipe_se = gc.set_index("SNP")["se.exposure"].to_dict()
gc_ob = gc.set_index("SNP")["beta.outcome"].to_dict()
gc_ose = gc.set_index("SNP")["se.outcome"].to_dict()
gc_all = one_gene("GCAT", GCAT_IVS, None, pipe_beta, pipe_se, gc_ob, gc_ose)
gc4 = gc_all[~gc_all["SNP"].isin(GCAT_IVS_PAL)]
gc_all.to_csv(os.path.join(OUT, "GCAT_raw_scale_per_iv.csv"), index=False, float_format="%.10g")
gc4.to_csv(os.path.join(OUT, "GCAT_raw_scale_recompute.csv"), index=False, float_format="%.10g")
gc5s = gc_all[gc_all["SNP"].isin(GCAT_IVS_PAL)]
gc5s.to_csv(os.path.join(OUT, "GCAT_raw_scale_5iv_palindromic.csv"), index=False, float_format="%.10g")

# ---------------------------------------------------------------- CFDP1
cf = pd.read_csv(os.path.join(RES, "05_mr", "iv_CFDP1_sah.csv"))
cf_b = cf.set_index("SNP")["beta.exposure"].to_dict()
cf_s = cf.set_index("SNP")["se.exposure"].to_dict()
cf_ob = cf.set_index("SNP")["beta.outcome"].to_dict()
cf_ose = cf.set_index("SNP")["se.outcome"].to_dict()
cf_all = one_gene("CFDP1", CFDP1_IVS, None, cf_b, cf_s, cf_ob, cf_ose)
cf_all.to_csv(os.path.join(OUT, "CFDP1_raw_scale_recompute.csv"), index=False, float_format="%.10g")

# ---------------------------------------------------------------- comparison
comp = pd.concat([summarise(gc4, "GCAT", "4 non-palindromic IVs (primary)"),
                  summarise(gc_all, "GCAT", "5 IVs incl. rs112558299 (archived sensitivity)"),
                  summarise(cf_all, "CFDP1", "4 IVs (primary)")], ignore_index=True)
comp.to_csv(os.path.join(OUT, "scale_audit_summary.csv"), index=False, float_format="%.6g")

sf = pd.concat([gc_all, cf_all], ignore_index=True)
# one_gene() names the frequency column raw_Freq (raw eQTLGen file field);
# the raw file itself also uses "Freq", so rename defensively either way.
sf = sf.rename(columns={"raw_Freq": "Freq"} if "raw_Freq" in sf.columns else {})
sf = sf[["gene", "SNP", "A1", "A2", "Freq", "raw_b", "raw_SE",
         "pipe_beta_exposure", "pipe_se_exposure", "scale_factor_pipe_over_raw",
         "pipe_beta_equals_Z_over_sqrtN", "z_abs_raw", "z_abs_pipeline"]]
sf.to_csv(os.path.join(OUT, "scale_factor_per_iv.csv"), index=False, float_format="%.10g")

# ---------------------------------------------------------------- report
lines = ["Exposure-scale audit - two mainline MR pairs", "=" * 60, ""]
lines.append("IVW recomputed on the raw eQTLGen beta/SE as distributed, both scales x")
lines.append("both estimators. estimator=mre is the estimator of record")
lines.append("(TwoSampleMR::mr_ivw: se = se_fixed * sqrt(max(1, Q/df)));")
lines.append("estimator=fe is the fixed-effect audit column.")
lines.append("")
lines.append(comp.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
lines.append("")
lines.append(sf.to_string(index=False, float_format=lambda v: f"{v:.5g}"))
lines.append("")
lines.append("Notes:")
lines.append("  * scale_factor_pipe_over_raw = pipeline beta.exposure / raw eQTLGen b.")
lines.append("  * pipe_beta_equals_Z_over_sqrtN = whether pipeline beta equals")
lines.append("    |Z|/sqrt(31684) (the scale the manuscript text claims).")
lines.append("  * Directions, p-values and instrument membership are unchanged by any")
lines.append("    per-SNP rescale (Z is identical); only OR magnitudes can move.")
lines.append("  * The fixed-effect and multiplicative-random-effects standard errors")
lines.append("    differ only when Q > df. GCAT on the raw scale has Q=7.55 on df=3,")
lines.append("    so sigma2=2.52 and the raw-scale SE is 1.587x the fixed-effect SE:")
lines.append("    the fixed-effect P=7.3e-5 becomes P=0.012 under the estimator of")
lines.append("    record. Any statement quoting the fixed-effect SE as the primary")
lines.append("    result understates the uncertainty. See S.M.15 / script 36.")
txt = "\n".join(lines)
open(os.path.join(OUT, "scale_audit_summary.txt"), "w", encoding="utf-8").write(txt)
print(txt)
print("\nWrote:", OUT)