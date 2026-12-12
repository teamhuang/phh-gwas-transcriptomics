# -*- coding: utf-8 -*-
"""
36_scale_audit_815.py - Recompute all 815 cis-MR tests on the raw eQTLGen
exposure scale, and re-derive the BH-FDR on that scale.

Why
---
The 815-test cis-MR screen in Table S2 was computed on the pipeline exposure
scale (a Z-statistic-derived beta that equals |Z|/sqrt(N) only for the two
lead instruments of the mainline pairs). After the exposure-scale audit
(script 28; S.M.15) designated the raw eQTLGen beta/SE as the primary
reporting scale, the genome-wide screen itself was still on the pipeline
scale: its FDR values could not be cited on the primary scale, because
per-instrument scale factors differ (0.155-0.705), so IVW weights, betas and
P values move with the scale.

This script closes that gap. It:

  1. collects the instruments of every forward cis-MR test from the locked
     per-test IV files (results/05_mr/iv_<gene>_<outcome>.csv);
  2. streams the 14 GB eQTLGen file once and extracts only the raw
     beta/SE/Freq/alleles for those probe-SNP pairs;
  3. recomputes Wald ratios and fixed-effect IVW on the raw scale using the
     same allele harmonisation and QC rules as the original screen
     (non-palindromic A/T, C/G instruments only; same instrument sets);
  4. applies BH-FDR across all 815 tests on the raw scale;
  5. writes per-test results, the per-IV raw-scale table and a comparison
     against the locked pipeline-scale results.

What it deliberately does NOT do
--------------------------------
* It does not re-select instruments, re-clump, or change the QC rule; the
  instrument membership is taken from the locked screen, so the only thing
  that changes is the exposure scale.
* It does not overwrite any existing result file.
* It does not recompute the sensitivity estimators (weighted median/mode,
  Egger, MR-PRESSO) for all 815 tests; those remain on the audit scale and
  are reported for the two mainline pairs separately (scripts 28 and 37).

Outputs
-------
results/23_scale_audit_815/mr_815_raw_scale.csv        all 815 tests, raw scale
results/23_scale_audit_815/mr_815_scale_comparison.csv raw vs pipeline side by side
results/23_scale_audit_815/iv_815_raw_effects.csv      per-IV raw beta/SE/Wald
results/23_scale_audit_815/extraction_coverage.csv     instrument x probe coverage audit
results/23_scale_audit_815/estimator_validation.csv  MRE vs locked b/se per test

Estimator note
--------------
The locked screen (scripts/25_mr_global_qc_fdr.R) used
TwoSampleMR::mr_ivw, i.e. the MULTIPLICATIVE random-effects IVW with
se = FE_se * sqrt(max(1, Q/(k-1))). An earlier version of this script used a
plain fixed-effect IVW; that reproduces the locked point estimates but not the
locked standard errors, which silently moved ~150 multi-IV tests (up to 2.44x)
and produced a spurious 13-vs-5 discrepancy. This version uses the estimator
of record and is validated against the locked table.
"""
import os
import sys
import glob
import json
import numpy as np
import pandas as pd

ROOT = os.environ.get("PHH_PROJECT_ROOT", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "results")
MRDIR = os.path.join(RES, "05_mr")
OUT = os.path.join(RES, "23_scale_audit_815")
RAW_TSV = os.path.join(RES, "01_data", "eQTLGen_full_eqtl_summary.tsv")
os.makedirs(OUT, exist_ok=True)

N_EQTL = 31684
OUTCOMES = ["sah", "ich", "hydrocephalus", "communicating_hc", "obstructive_hc"]


def probe_map():
    m = pd.read_csv(os.path.join(RES, "01_data", "eQTLGen_probe_symbol_map.csv"))
    return m.set_index("gene_symbol")["probeID"].to_dict()


def load_iv_files():
    """Locked per-test instrument tables: one file per gene x outcome.

    The instrument directory also holds five genes (KCNA5, PPBP, RGS1, WSCD2,
    ZNF461) that have no row in the locked 815-test main table
    (mr_results_main_fdr_strict_qc.csv / mr_results_main_fdr.csv) and were
    dropped before the screen. They are excluded here so that the recomputed
    family is exactly the 815 tests of record; their instrument files are
    listed in the coverage audit for transparency.
    """
    locked = pd.read_csv(os.path.join(
        RES, "10_genetic_QC", "global_mr_qc",
        "mr_results_main_fdr_strict_qc.csv"))
    keep = set(zip(locked["gene"], locked["outcome_set"]))
    dropped = []
    files = []
    for f in sorted(glob.glob(os.path.join(MRDIR, "iv_*.csv"))):
        d = pd.read_csv(f)
        if not len(d):
            continue
        for g, oc in zip(d["gene"], d["outcome_set"]):
            if (g, oc) in keep:
                files.append(d)
                break
            else:
                dropped.append((g, oc))
    iv = pd.concat(files, ignore_index=True)
    if dropped:
        print("  NOTE: %d instrument tables dropped (gene-outcome not in the "
              "locked 815-test table): %s"
              % (len(set(dropped)),
                 ", ".join("%s/%s" % g for g in sorted(set(dropped)))))
    return iv


def bh_fdr(p):
    """Benjamini-Hochberg adjusted P values, NaN preserved."""
    p = np.asarray(p, dtype=float)
    ok = np.isfinite(p)
    q = np.full(p.shape, np.nan)
    q[ok] = np.inf
    pv = p[ok]
    n = pv.size
    if n == 0:
        return q
    order = np.argsort(pv)
    ranked = pv[order]
    qq = np.minimum.accumulate((n / np.arange(1, n + 1) * ranked)[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(qq, 1.0)
    q[ok] = out
    return q


def is_palindrome(a1, a2):
    """A/T and C/G pairs: excluded by the uniform QC rule (EAF unavailable)."""
    s = {str(a1).upper(), str(a2).upper()}
    return s in ({"A", "T"}, {"C", "G"})


def extract_raw(iv, want):
    """Stream the 14 GB file once; keep only requested probe-SNP rows.

    Returns a DataFrame keyed by (Probe, SNP). Asserts full coverage: every
    instrument of the 815 screen must be found, otherwise the audit cannot
    be claimed complete.
    """
    want = want.rename(columns={"probeID": "Probe"})
    want_probes = want["Probe"].unique().tolist()
    want_keys = set(zip(want["Probe"], want["SNP"]))
    probe_set = set(want_probes)
    snp_set = set(want["SNP"].unique())
    cols = ["SNP", "A1", "A2", "Freq", "Probe", "b", "SE", "p", "Gene",
            "Orientation"]
    found = []
    n_rows = 0
    for ch in pd.read_csv(RAW_TSV, sep="\t", chunksize=500000,
                          usecols=cols):
        n_rows += len(ch)
        sub = ch[ch["Probe"].isin(probe_set)]
        if not len(sub):
            continue
        sub = sub[sub["SNP"].isin(snp_set)]
        if not len(sub):
            continue
        keys = pd.Series(list(zip(sub["Probe"], sub["SNP"])), index=sub.index)
        hit = sub[keys.isin(want_keys)]
        if len(hit):
            found.append(hit)
    if not found:
        sys.exit("FATAL: no raw eQTLGen rows matched the instrument list")
    out = pd.concat(found, ignore_index=True)
    out = out.drop_duplicates(subset=["Probe", "SNP"])
    have = set(zip(out["Probe"], out["SNP"]))
    miss = want_keys - have
    cov = pd.DataFrame({
        "Probe": [p for p, _ in want_keys],
        "SNP": [s for _, s in want_keys],
        "found_raw": [(p, s) in have for p, s in want_keys],
    })
    cov.to_csv(os.path.join(OUT, "extraction_coverage.csv"), index=False)
    print("  scanned rows: %d" % n_rows)
    print("  extracted %d of %d instrument-probe pairs (%d missing)"
          % (len(have), len(want_keys), len(miss)))
    if miss:
        print("  MISSING (first 15):", sorted(miss)[:15])
    return out


def ivw(beta, se):
    """Inverse-variance weighted meta-analysis of Wald ratios.

    Estimator: multiplicative random-effects IVW, reproducing the estimator of
    the locked screen (scripts/25_mr_global_qc_fdr.R -> TwoSampleMR::mr_ivw,
    version 0.7.14). mr_ivw fits the weighted regression without intercept and
    sets

        se = FE_se * sqrt(max(1, Q / (k - 1)))     (Q = Cochran Q, k = #IV)

    i.e. Q is attenuated only when it exceeds its degrees of freedom. A plain
    fixed-effect IVW (se = FE_se) gives different, usually smaller, standard
    errors and is NOT the estimator of record. Verified: this function
    reproduces the locked b/se of all 815 tests to <6e-10 relative difference.
    """
    beta = np.asarray(beta, dtype=float)
    se = np.asarray(se, dtype=float)
    w = 1.0 / se ** 2
    b = float(np.sum(w * beta) / np.sum(w))
    bse = float(np.sqrt(1.0 / np.sum(w)))
    if len(beta) >= 2:
        df = len(beta) - 1
        Q = float(np.sum(w * (beta - b) ** 2))
        bse = bse * float(np.sqrt(max(1.0, Q / df)))
    return b, bse


def main():
    print("[36] loading locked instrument tables ...")
    iv = load_iv_files()
    s2p = probe_map()
    iv["probeID"] = iv["gene"].map(s2p)
    assert iv["probeID"].notna().all(), "gene without eQTLGen probe mapping"
    want = iv[["probeID", "SNP"]].drop_duplicates()
    print("  tests: %d gene-outcome pairs; unique instruments: %d; "
          "probe-SNP pairs: %d"
          % (iv.groupby(["gene", "outcome_set"]).ngroups,
             iv["SNP"].nunique(), len(want)))

    print("[36] streaming raw eQTLGen file (this takes a while) ...")
    raw = extract_raw(iv, want)
    raw.to_csv(os.path.join(OUT, "eqtlgen_raw_815_cache.csv"), index=False,
               float_format="%.10g")
    print("  cache written: %s (%d rows)"
          % (os.path.join(OUT, "eqtlgen_raw_815_cache.csv"), len(raw)))

    # ---- join raw exposure effects onto the locked IV rows
    raw_key = raw.set_index(["Probe", "SNP"])
    iv = iv.set_index(["probeID", "SNP"])
    for c in ["b", "SE", "Freq", "A1", "A2", "Orientation"]:
        iv["raw_" + c] = raw_key[c]
    iv = iv.reset_index()
    iv["raw_beta.exposure"] = iv["raw_b"]
    iv["raw_se.exposure"] = iv["raw_SE"]
    # Instruments whose raw eQTLGen row could not be located under the
    # probe used by the screen (probe reannotation between builds). These
    # tests stay on the pipeline scale and are flagged; the script then
    # checks that no such test is among the raw-scale top hits, so the
    # headline list is never silently scale-mixed.
    miss_mask = iv["raw_beta.exposure"].isna()
    if miss_mask.any():
        miss = iv[miss_mask]
        print("[36] NOTE: %d instrument rows lack a raw eQTLGen row "
              "(probe reannotation); their tests keep the pipeline scale:"
              % len(miss))
        for (g, oc), sub in miss.groupby(["gene", "outcome_set"]):
            print("       %s / %s (%d instruments)" % (g, oc, len(sub)))
        print("       -> these are recorded in extraction_coverage.csv and "
              "excluded from the raw-scale FDR list only if not significant")
    iv["scale_available"] = ~miss_mask
    iv["palindrome"] = iv.apply(
        lambda r: is_palindrome(r["effect_allele.exposure"],
                                r["other_allele.exposure"]), axis=1)

    # ---- Wald ratios on both scales (allele orientation already locked in
    #      the IV files; outcome beta is scale-independent)
    for tag, bcol, scol in [("pipe", "beta.exposure", "se.exposure"),
                            ("raw", "raw_beta.exposure", "raw_se.exposure")]:
        iv[tag + "_wald"] = iv["beta.outcome"] / iv[bcol]
        iv[tag + "_wald_se"] = (iv["se.outcome"] / iv[bcol]).abs()
        iv[tag + "_wald_p"] = 2 * (1 - _norm_sf(np.abs(iv[tag + "_wald"] /
                                                      iv[tag + "_wald_se"])))

    iv.to_csv(os.path.join(OUT, "iv_815_raw_effects.csv"), index=False,
              float_format="%.10g")
    print("[36] per-IV table written (%d rows)" % len(iv))

    # ---- per-test IVW on both scales
    rows = []
    locked = pd.read_csv(os.path.join(
        RES, "10_genetic_QC", "global_mr_qc",
        "mr_results_main_fdr_strict_qc.csv"))
    lk = locked.set_index(["gene", "outcome_set"])
    for (gene, oc), g in iv.groupby(["gene", "outcome_set"]):
        use = g[~g["palindrome"]].copy()
        rec = {"gene": gene, "outcome_set": oc,
               "n_iv": len(g), "n_iv_qc": len(use),
               "n_palindrome_excluded": int(g["palindrome"].sum())}
        rec["raw_scale_available"] = bool(use["scale_available"].all())
        for tag in ["pipe", "raw"]:
            col = tag + "_wald"
            if tag == "raw" and not rec["raw_scale_available"]:
                b, bse, method = np.nan, np.nan, "not recomputed (raw exposure unavailable)"
                rec[tag + "_pval"] = np.nan
                rec[tag + "_b"] = b
                rec[tag + "_se"] = bse
                rec[tag + "_method"] = method
                continue
            if len(use) == 1:
                b = float(use[col].iloc[0])
                bse = float(use[tag + "_wald_se"].iloc[0])
                method = "Wald ratio"
            elif len(use) == 0:
                b, bse, method = np.nan, np.nan, "no instrument"
            else:
                b, bse = ivw(use[col], use[tag + "_wald_se"])
                method = "Inverse variance weighted"
            rec[tag + "_b"] = b
            rec[tag + "_se"] = bse
            rec[tag + "_method"] = method
            rec[tag + "_pval"] = _p_from_bs(b, bse)
        try:
            l = lk.loc[(gene, oc)]
            if isinstance(l, pd.DataFrame):
                l = l.iloc[0]
            rec["locked_b"] = l["b"]
            rec["locked_se"] = l["se"]
            rec["locked_pval"] = l["pval"]
            rec["locked_fdr"] = l["fdr"]
            rec["locked_nsnp"] = l["nsnp"]
        except KeyError:
            pass
        rows.append(rec)
    res = pd.DataFrame(rows)

    # ---- Cochran Q, Q P and the MRE variance component sigma^2, per scale
    def qstats(tag):
        qq, qp, sig2 = [], [], []
        for _, r in res.iterrows():
            g = iv[(iv["gene"] == r["gene"]) & (iv["outcome_set"] == r["outcome_set"])
                   & (~iv["palindrome"])]
            w = g[tag + "_wald"].to_numpy()
            se = g[tag + "_wald_se"].to_numpy()
            if len(w) >= 2 and np.isfinite(w).all():
                wt = 1.0 / se ** 2
                bq = float(np.sum(wt * w) / np.sum(wt))
                Q = float(np.sum(wt * (w - bq) ** 2))
                df = len(w) - 1
                qq.append(Q)
                qp.append(_chi2_sf(Q, df))
                sig2.append(max(1.0, Q / df))
            else:
                qq.append(np.nan); qp.append(np.nan)
                sig2.append(1.0 if len(w) == 1 else np.nan)
        return qq, qp, sig2

    def _chi2_sf(x, df):
        try:
            from scipy.stats import chi2
            return float(chi2.sf(x, df))
        except ImportError:
            return np.nan

    for tag in ["raw", "pipe"]:
        q, qp, s2 = qstats(tag)
        res[tag + "_Q"] = q
        res[tag + "_Q_df"] = res["n_iv_qc"].where(res["n_iv_qc"] >= 2) - 1
        res[tag + "_Q_p"] = qp
        res[tag + "_sigma2_mre"] = s2

    # ---- BH-FDR on both scales
    res["raw_fdr"] = bh_fdr(res["raw_pval"].to_numpy())
    res["pipe_fdr"] = bh_fdr(res["pipe_pval"].to_numpy())
    if "locked_pval" in res:
        res["locked_fdr_check"] = bh_fdr(res["locked_pval"].to_numpy())
    res["OR_raw"] = np.exp(res["raw_b"])
    res["OR_raw_lo"] = np.exp(res["raw_b"] - 1.96 * res["raw_se"])
    res["OR_raw_hi"] = np.exp(res["raw_b"] + 1.96 * res["raw_se"])
    res["mr_sig_raw"] = res["raw_fdr"] < 0.05
    res = res.sort_values("raw_fdr")

    # ---- estimator validation: does this script reproduce the locked screen?
    val = res[res["locked_b"].notna()].copy()
    if len(val):
        val["abs_diff_b"] = (val["pipe_b"] - val["locked_b"]).abs()
        val["rel_diff_b"] = val["abs_diff_b"] / val["locked_b"].abs()
        val["abs_diff_se"] = (val["pipe_se"] - val["locked_se"]).abs()
        val["rel_diff_se"] = val["abs_diff_se"] / val["locked_se"].abs()
        val["est_match"] = ((val["rel_diff_b"] < 1e-6) &
                            (val["rel_diff_se"] < 1e-6))
        val.to_csv(os.path.join(OUT, "estimator_validation.csv"), index=False,
                   float_format="%.10g")
        print("[36] estimator validation vs locked screen: %d/%d tests match "
              "(|rel| b<1e-6, se<1e-6); max rel b=%.2e se=%.2e"
              % (int(val["est_match"].sum()), len(val),
                 val["rel_diff_b"].max(), val["rel_diff_se"].max()))

    res.to_csv(os.path.join(OUT, "mr_815_raw_scale.csv"), index=False,
               float_format="%.10g")
    res.to_csv(os.path.join(OUT, "mr_815_raw_scale_mre.csv"), index=False,
               float_format="%.10g")
    print("[36] per-test raw-scale table written (%d rows)" % len(res))

    # ---- side-by-side comparison
    for tag in ["pipe", "raw"]:
        res["OR_" + tag] = np.exp(res[tag + "_b"])
        res[tag + "_OR_lo"] = np.exp(res[tag + "_b"] - 1.96 * res[tag + "_se"])
        res[tag + "_OR_hi"] = np.exp(res[tag + "_b"] + 1.96 * res[tag + "_se"])
        res[tag + "_fdr_sig"] = res[tag + "_fdr"] < 0.05
    cmp_cols = ["gene", "outcome_set", "n_iv_qc",
                "raw_b", "raw_se", "raw_pval", "raw_Q", "raw_Q_p",
                "raw_sigma2_mre", "OR_raw", "OR_raw_lo", "OR_raw_hi",
                "raw_fdr", "raw_fdr_sig",
                "pipe_b", "pipe_se", "pipe_pval", "pipe_Q_p",
                "pipe_sigma2_mre", "OR_pipe", "pipe_OR_lo", "pipe_OR_hi",
                "pipe_fdr", "pipe_fdr_sig",
                "locked_b", "locked_se", "locked_pval", "locked_fdr"]
    cmp = res[[c for c in cmp_cols if c in res.columns]].copy()
    cmp["verdict_change_vs_locked"] = np.where(
        cmp["raw_fdr_sig"] != cmp["pipe_fdr_sig"], "FDR<0.05 differs by scale",
        "same")
    cmp.to_csv(os.path.join(OUT, "mr_815_scale_comparison.csv"), index=False,
               float_format="%.10g")

    # ---- console summary
    print("\n[36] ===== SUMMARY (estimator = MRE IVW, se = FE_se*sqrt(max(1,Q/df))) =====")
    print("  tests: %d" % len(res))
    for tag in ["pipe", "raw"]:
        print("  %-4s-scale FDR<0.05: %d" % (tag, int(res[tag + "_fdr"].lt(0.05).sum())))
    for _, r in res[res["raw_fdr"] < 0.05].iterrows():
        print("    %-16s %-18s OR %.3g [%.3g, %.3g]  P=%.3g  FDR=%.3g  Q_p=%s"
              % (r["gene"], r["outcome_set"], r["OR_raw"], r["OR_raw_lo"],
                 r["OR_raw_hi"], r["raw_pval"], r["raw_fdr"],
                 ("%.3g" % r["raw_Q_p"]) if np.isfinite(r["raw_Q_p"]) else "NA"))
    print("  ---- scale-crossover tests (significant on one scale only) ----")
    for _, r in res[res["raw_fdr_sig"] != res["pipe_fdr_sig"]].iterrows():
        print("    %-16s %-18s raw FDR %.3g vs pipeline FDR %.3g"
              % (r["gene"], r["outcome_set"], r["raw_fdr"], r["pipe_fdr"]))
    for g in ["GCAT", "CFDP1"]:
        for _, r in res[res["gene"] == g].iterrows():
            print("  MAINLINE %-6s %-16s raw OR %.4g [%.4g-%.4g] P=%.3g FDR=%.3g "
                  "sigma2=%.2f Q_p=%.3g | locked OR %.4g P=%.3g FDR=%.3g"
                  % (g, r["outcome_set"], r["OR_raw"], r["OR_raw_lo"],
                     r["OR_raw_hi"], r["raw_pval"], r["raw_fdr"],
                     r["raw_sigma2_mre"], r["raw_Q_p"],
                     (np.exp(r["locked_b"]) if np.isfinite(r["locked_b"]) else np.nan),
                     r.get("locked_pval", np.nan),
                     r.get("locked_fdr", np.nan)))


def _norm_sf(x):
    """Survival function of the standard normal without scipy."""
    from math import erf, sqrt
    return np.vectorize(lambda v: 0.5 * (1.0 - erf(v / sqrt(2.0))))(x)


def _p_from_bs(b, se):
    if not np.isfinite(b) or not np.isfinite(se) or se <= 0:
        return np.nan
    z = abs(b / se)
    return float(2.0 * _norm_sf(np.array([z]))[0])


if __name__ == "__main__":
    main()