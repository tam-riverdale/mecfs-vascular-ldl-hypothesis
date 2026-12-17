#!/usr/bin/env python3
"""
analyze_bergen_2026.py
======================
Reproducible secondary audit of Hoel et al. (2026), Cell Reports Medicine
(DOI: 10.1016/j.xcrm.2026.102647; PRIDE accession: PAD000026) for the
ME/CFS & PEM Living Systems Hypothesis (v2.8).

Usage
-----
Place the open-access supplementary files from Hoel et al. (2026) in the
same directory (or pass paths via CLI flags):
  - mmc2.xlsx (or "mmc2 (1).xlsx") : Sheet "2_log2Matrix" (7,326 aptamers x 79 samples)
  - mmc4.xlsx                      : Pre-computed limma tables
        * "2_ME vs. HC"
        * "3_M1 vs. HC"
        * "4_M2 vs. HC"
        * "5_M3 vs. HS"
        * "7_MitoCarta"
        * "9_Neutrophils_PMA"

Example:
    python analyze_bergen_2026.py --mmc2 "mmc2 (1).xlsx" --mmc4 mmc4.xlsx

Outputs
-------
Prints structured verification tables to stdout and exports CSV summaries:
  1. cohort_clinical_severity.csv     : Exact n, means/SDs/medians, Welch & Mann-Whitney tests
  2. anchor_proteome_summary.csv      : log2FC, linear FC (2^log2FC), p, BH-FDR q, FDR pass/fail
  3. subtype_secondary_tests.csv      : M2 vs M1 Welch/MWU, BMI+Sex-adjusted OLS, 5-fold CV ROC-AUC
  4. clinical_correlations.csv        : Pearson r, p, n vs SF-36PF & Daily Steps (incl. APOD, IL-17F, resting nulls)
  5. slox1_deconvolution.csv          : Post-hoc Pearson r of bulk sLOX-1 with neutrophil vs endothelial markers
  6. compartment_skew_and_ranks.csv   : Exact compartment counts, skew ratios, and rank denominators
"""

import argparse
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats

try:
    import statsmodels.api as sm
    HAS_SM = True
except ImportError:
    HAS_SM = False

try:
    from sklearn.model_selection import StratifiedKFold, cross_val_predict
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import roc_auc_score
    HAS_SKLEARN = True
except ImportError:
    HAS_SKLEARN = False


ANCHOR_PANEL = [
    # Domain, Gene, Aptamer, Mechanism note
    ("LDL(-)/Metabolic", "APOC3",  "seq.6461.54",  "Bidirectional M1 vs M2 flip"),
    ("LDL(-)/Metabolic", "SMPD1",  "seq.10818.36", "Acid sphingomyelinase (agLDL(-)/CER)"),
    ("LDL(-)/Metabolic", "APOB",   "seq.2797.56",  "ApoB lipoprotein mass"),
    ("LDL(-)/Metabolic", "PCSK9",  "seq.8246.9",   "Slows hepatic LDL clearance"),
    ("LDL(-)/Metabolic", "INS",    "seq.4883.56",  "Insulin"),
    ("LDL(-)/Metabolic", "GCG",    "seq.4891.50",  "Glucagon"),
    ("LDL(-)/Metabolic", "LEP",    "seq.8484.24",  "Leptin"),
    ("LDL(-)/Metabolic", "ADIPOQ", "seq.3554.24",  "Adiponectin"),
    ("HDL/RCT",          "LIPG",   "seq.23148.100","Endothelial lipase (strips HDL PC)"),
    ("HDL/RCT",          "APOD",   "seq.8262.20",  "HDL lipid-peroxide scavenger"),
    ("HDL/RCT",          "PLTP",   "seq.15475.4",  "Phospholipid transfer protein"),
    ("HDL/RCT",          "APOM",   "seq.10445.20", "HDL-S1P carrier"),
    ("HDL/RCT",          "APOA1",  "seq.2750.3",   "Bulk ApoA-I mass (resting null)"),
    ("HDL/RCT",          "CETP",   "seq.7131.8",   "Cholesteryl ester transfer protein"),
    ("HDL/RCT",          "LCAT",   "seq.15413.3",  "Cholesterol esterification"),
    ("HDL/RCT",          "CMA1",   "seq.3423.59",  "Resting serum chymase (counter-directional)"),
    ("Vascular/Th17",    "ESM1",   "seq.3805.16",  "Endocan (endothelial activation)"),
    ("Vascular/Th17",    "IL17F",  "seq.2775.54",  "Th17 effector (aptamer 1; check ELISA)"),
    ("Vascular/Th17",    "IL17RC", "seq.5468.67",  "IL-17F receptor subunit"),
    ("Vascular/Th17",    "IL22",   "seq.13742.66", "Mucosal Th17 effector"),
    ("Vascular/Th17",    "IL26",   "seq.16760.2",  "Shared Th17 effector"),
    ("Vascular/Th17",    "IL17A",  "seq.9170.24",  "Classic Th17 (resting null)"),
    ("Vascular/Th17",    "ICAM1",  "seq.4342.10",  "Resting soluble sICAM-1 (null)"),
    ("Vascular/Th17",    "VCAM1",  "seq.20093.9",  "Resting soluble sVCAM-1 (null)"),
    ("Vascular/Th17",    "SELE",   "seq.3470.1",   "Resting soluble E-selectin (null)"),
    ("Vascular/Th17",    "OLR1",   "seq.7893.19",  "Bulk serum sLOX-1 (counter-directional)"),
    ("Redox/Mito",       "GPX3",   "seq.21796.43", "Plasma glutathione peroxidase 3"),
    ("Redox/Mito",       "PRDX4",  "seq.7789.182", "Peroxiredoxin-4"),
    ("Redox/Mito",       "GGT5",   "seq.21548.20", "Gamma-glutamyltransferase 5"),
    ("Redox/Mito",       "FTMT",   "seq.8048.9",   "Mitochondrial ferritin (extracellular release signal)"),
    ("Redox/Mito",       "NAMPT",  "seq.5011.11",  "Extracellular NAMPT (adipokine/stress signal)"),
    ("Redox/Mito",       "GLUD1",  "seq.25902.27", "Mitochondrial glutamate dehydrogenase"),
]

SLOX1_COVARIATES = [
    ("Neutrophil",  "LTF",   "seq.2780.35"),
    ("Neutrophil",  "ELANE", "seq.13671.40"),
    ("Neutrophil",  "PRTN3", "seq.3514.49"),
    ("Neutrophil",  "MPO",   "seq.2580.83"),
    ("Neutrophil",  "BPI",   "seq.4126.22"),
    ("Endothelial", "ICAM1", "seq.4342.10"),
    ("Endothelial", "ESM1",  "seq.3805.16"),
    ("Endothelial", "VWF",   "seq.3050.7"),
    ("Endothelial", "VCAM1", "seq.20093.9"),
    ("Endothelial", "LIPG",  "seq.23148.100"),
]


def load_data(mmc2_path: str, mmc4_path: str):
    if not os.path.exists(mmc2_path):
        sys.exit(f"ERROR: Could not find mmc2 file at '{mmc2_path}'. Download from Hoel et al. (2026) / PRIDE PAD000026.")
    if not os.path.exists(mmc4_path):
        sys.exit(f"ERROR: Could not find mmc4 file at '{mmc4_path}'. Download from Hoel et al. (2026).")

    mat = pd.read_excel(mmc2_path, sheet_name="2_log2Matrix")
    for col in ["BMI", "Sex", "Fasting_baseline", "SF36PF", "Daily_Step_Count"]:
        if col in mat.columns:
            mat[col] = pd.to_numeric(mat[col], errors="coerce")

    sheets = {
        "ME":   pd.read_excel(mmc4_path, sheet_name="2_ME vs. HC"),
        "M1":   pd.read_excel(mmc4_path, sheet_name="3_M1 vs. HC"),
        "M2":   pd.read_excel(mmc4_path, sheet_name="4_M2 vs. HC"),
        "M3":   pd.read_excel(mmc4_path, sheet_name="5_M3 vs. HS"),
        "MITO": pd.read_excel(mmc4_path, sheet_name="7_MitoCarta"),
        "NEUT": pd.read_excel(mmc4_path, sheet_name="9_Neutrophils_PMA"),
    }
    return mat, sheets


def run_clinical_severity(mat: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for grp in ["HC", "Metabotype 1", "Metabotype 2", "Metabotype 3"]:
        sub = mat[mat["Metabotype"] == grp]
        sf = sub["SF36PF"].dropna()
        st = sub["Daily_Step_Count"].dropna()
        rows.append({
            "Group": grp,
            "n_total": len(sub),
            "SF36PF_n": len(sf),
            "SF36PF_mean": round(sf.mean(), 2) if len(sf) else np.nan,
            "SF36PF_sd": round(sf.std(ddof=1), 2) if len(sf) > 1 else np.nan,
            "SF36PF_median": round(sf.median(), 2) if len(sf) else np.nan,
            "Steps_n": len(st),
            "Steps_mean": round(st.mean(), 1) if len(st) else np.nan,
            "Steps_sd": round(st.std(ddof=1), 1) if len(st) > 1 else np.nan,
            "Steps_median": round(st.median(), 1) if len(st) else np.nan,
        })
    df = pd.DataFrame(rows)

    print("\n=== 1. COHORT SAMPLE SIZES & CLINICAL SEVERITY ===")
    print(df.to_string(index=False))

    # Pairwise M2 vs M1 and omnibus Kruskal-Wallis across ME metabotypes (M1, M2, M3)
    for col in ["SF36PF", "Daily_Step_Count"]:
        a1 = mat.loc[mat["Metabotype"] == "Metabotype 1", col].dropna()
        a2 = mat.loc[mat["Metabotype"] == "Metabotype 2", col].dropna()
        a3 = mat.loc[mat["Metabotype"] == "Metabotype 3", col].dropna()
        t_w, p_w = stats.ttest_ind(a2, a1, equal_var=False)
        u_stat, p_u = stats.mannwhitneyu(a2, a1, alternative="two-sided")
        h_kw, p_kw = stats.kruskal(a1, a2, a3)
        print(f"  {col}: M2 vs M1 Welch t={t_w:.3f} (p={p_w:.4f}), MWU p={p_u:.4f} | Kruskal-Wallis (M1/M2/M3) H={h_kw:.3f} (p={p_kw:.4f})")

    return df


def run_anchor_proteome(sheets: dict) -> pd.DataFrame:
    rows = []
    for domain, gene, apt, note in ANCHOR_PANEL:
        rec = {"Domain": domain, "Gene": gene, "AptName": apt}
        for tag in ["ME", "M1", "M2", "M3"]:
            df = sheets[tag]
            hit = df[df["AptName"] == apt]
            if hit.empty:
                continue
            r = hit.iloc[0]
            lfc = float(r["logFC"])
            pv = float(r["P.Value"])
            qv = float(r["adj.P.Val"])
            rec[f"log2FC_{tag}"] = round(lfc, 3)
            rec[f"linFC_{tag}"] = round(2.0 ** lfc, 3)
            rec[f"p_{tag}"] = pv
            rec[f"q_{tag}"] = qv
            rec[f"FDR_{tag}"] = "PASS" if qv < 0.05 else ("NOMINAL" if pv < 0.05 else "NS")
        rec["Note"] = note
        rows.append(rec)

    out = pd.DataFrame(rows)
    print("\n=== 2. ANCHOR PROTEOME TABLE (PRE-COMPUTED LIMMA, BH-FDR ACROSS 7,326 APTAMERS) ===")
    cols_show = ["Domain", "Gene", "log2FC_ME", "linFC_ME", "q_ME", "log2FC_M1", "p_M1", "q_M1", "log2FC_M2", "p_M2", "q_M2", "log2FC_M3", "p_M3", "q_M3"]
    print(out[cols_show].to_string(index=False))
    return out


def run_secondary_subtype_tests(mat: pd.DataFrame) -> pd.DataFrame:
    print("\n=== 3. SECONDARY RE-ANALYSIS: M2 vs M1, BMI/SEX-ADJUSTED OLS & CROSS-VALIDATED AUC ===")
    results = []
    targets = [
        ("APOC3", "seq.6461.54"),
        ("SMPD1", "seq.10818.36"),
        ("GPX3",  "seq.21796.43"),
        ("APOD",  "seq.8262.20"),
        ("LIPG",  "seq.23148.100"),
        ("ESM1",  "seq.3805.16"),
        ("IL17F", "seq.2775.54"),
        ("FTMT",  "seq.8048.9"),
    ]

    m1m2 = mat[mat["Metabotype"].isin(["Metabotype 1", "Metabotype 2"])].copy()
    m1m2["is_M2"] = (m1m2["Metabotype"] == "Metabotype 2").astype(int)

    for gene, apt in targets:
        v1 = mat.loc[mat["Metabotype"] == "Metabotype 1", apt].dropna()
        v2 = mat.loc[mat["Metabotype"] == "Metabotype 2", apt].dropna()
        diff = v2.mean() - v1.mean()
        _, p_welch = stats.ttest_ind(v2, v1, equal_var=False)
        _, p_mwu = stats.mannwhitneyu(v2, v1, alternative="two-sided")

        p_ols_m2_m1 = np.nan
        p_ols_m2_hc = np.nan
        if HAS_SM:
            sub12 = m1m2[[apt, "is_M2", "BMI", "Sex"]].dropna()
            X12 = sm.add_constant(sub12[["is_M2", "BMI", "Sex"]])
            p_ols_m2_m1 = float(sm.OLS(sub12[apt], X12).fit().pvalues["is_M2"])

            sub_hc2 = mat[mat["Metabotype"].isin(["HC", "Metabotype 2"])][[apt, "Metabotype", "BMI", "Sex"]].dropna()
            sub_hc2["is_M2"] = (sub_hc2["Metabotype"] == "Metabotype 2").astype(int)
            X_hc2 = sm.add_constant(sub_hc2[["is_M2", "BMI", "Sex"]])
            p_ols_m2_hc = float(sm.OLS(sub_hc2[apt], X_hc2).fit().pvalues["is_M2"])

        auc_insample = np.nan
        auc_cv5 = np.nan
        if HAS_SKLEARN:
            sub_auc = m1m2[[apt, "is_M2"]].dropna()
            y = sub_auc["is_M2"].values
            X = sub_auc[[apt]].values
            auc_raw = roc_auc_score(y, X.ravel())
            auc_insample = max(auc_raw, 1.0 - auc_raw)
            skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
            probs = cross_val_predict(LogisticRegression(solver="liblinear"), X, y, cv=skf, method="predict_proba")[:, 1]
            auc_cv5 = roc_auc_score(y, probs)

        results.append({
            "Gene": gene,
            "AptName": apt,
            "M2_minus_M1_log2": round(diff, 3),
            "M2_vs_M1_linFC": round(2.0 ** diff, 3),
            "Welch_p_M2_vs_M1": p_welch,
            "MWU_p_M2_vs_M1": p_mwu,
            "OLS_BMI_Sex_p_M2_vs_M1": p_ols_m2_m1,
            "OLS_BMI_Sex_p_M2_vs_HC": p_ols_m2_hc,
            "InSample_AUC_M2_vs_M1": round(auc_insample, 3) if not np.isnan(auc_insample) else np.nan,
            "CV5_AUC_M2_vs_M1": round(auc_cv5, 3) if not np.isnan(auc_cv5) else np.nan,
        })

    res_df = pd.DataFrame(results)
    print(res_df.to_string(index=False))
    return res_df


def run_clinical_correlations(mat: pd.DataFrame) -> pd.DataFrame:
    print("\n=== 4. CLINICAL SEVERITY CORRELATIONS INSIDE ME/CFS ===")
    me_only = mat[mat["Group"] == "ME"].copy()
    corr_rows = []
    for _, gene, apt, _ in ANCHOR_PANEL:
        if apt not in me_only.columns:
            continue
        rec = {"Gene": gene, "AptName": apt}
        for outcome in ["SF36PF", "Daily_Step_Count"]:
            sub = me_only[[apt, outcome]].dropna()
            if len(sub) >= 3:
                r, p = stats.pearsonr(sub[apt], sub[outcome])
                rec[f"r_{outcome}"] = round(r, 3)
                rec[f"p_{outcome}"] = round(p, 4)
                rec[f"n_{outcome}"] = len(sub)
        corr_rows.append(rec)

    df = pd.DataFrame(corr_rows)
    print(df.to_string(index=False))

    null_genes = ["ICAM1", "VCAM1", "SELE", "OLR1"]
    null_sub = df[df["Gene"].isin(null_genes)]
    r_sf = null_sub["r_SF36PF"].dropna().abs()
    r_st = null_sub["r_Daily_Step_Count"].dropna().abs()
    print(f"  Resting vascular nulls ({', '.join(null_genes)}) observed |r| range: "
          f"SF-36PF [{r_sf.min():.3f}, {r_sf.max():.3f}], Daily Steps [{r_st.min():.3f}, {r_st.max():.3f}]")
    return df


def run_slox1_deconvolution(mat: pd.DataFrame) -> pd.DataFrame:
    print("\n=== 5. POST-HOC BULK SERUM sLOX-1 (seq.7893.19) DECONVOLUTION (n=79) ===")
    rows = []
    for lineage, gene, apt in SLOX1_COVARIATES:
        sub = mat[["seq.7893.19", apt]].dropna()
        r, p = stats.pearsonr(sub["seq.7893.19"], sub[apt])
        rows.append({"Lineage": lineage, "Gene": gene, "AptName": apt, "n": len(sub), "Pearson_r": round(r, 3), "p_value": p})
    df = pd.DataFrame(rows)
    print(df.to_string(index=False))
    return df


def run_compartment_skew_and_ranks(sheets: dict) -> pd.DataFrame:
    print("\n=== 6. COMPARTMENT SKEW RATIOS & EXACT RANK DENOMINATORS (ALL ME vs HC) ===")
    me_df = sheets["ME"]
    mito_df = sheets["MITO"]
    neut_df = sheets["NEUT"]

    rows = []
    for loc in ["Secreted", "Membrane", "Intracellular"]:
        sub = me_df[me_df["Loc"] == loc]
        sig = sub[sub["adj.P.Val"] < 0.05]
        up = int((sig["logFC"] > 0).sum())
        dn = int((sig["logFC"] < 0).sum())
        rows.append({
            "Compartment": loc,
            "Total_Tested": len(sub),
            "FDR_Sig_Total": len(sig),
            "Up_q05": up,
            "Down_q05": dn,
            "Down_to_Up_Ratio": round(dn / up, 2) if up else np.nan,
        })

    mit_sig = mito_df[mito_df["adj.P.Val"] < 0.05]
    mit_up = int((mit_sig["logFC"] > 0).sum())
    mit_dn = int((mit_sig["logFC"] < 0).sum())
    rows.append({
        "Compartment": "MitoCarta 3.0",
        "Total_Tested": len(mito_df),
        "FDR_Sig_Total": len(mit_sig),
        "Up_q05": mit_up,
        "Down_q05": mit_dn,
        "Down_to_Up_Ratio": round(mit_dn / mit_up, 2) if mit_up else np.nan,
    })

    n_up = int((neut_df["Significant"] == "Up (qval < 0.05)").sum())
    n_dn = int((neut_df["Significant"] == "Down (qval < 0.05)").sum())
    rows.append({
        "Compartment": "Neutrophil PMA",
        "Total_Tested": len(neut_df),
        "FDR_Sig_Total": n_up + n_dn,
        "Up_q05": n_up,
        "Down_q05": n_dn,
        "Down_to_Up_Ratio": round(n_dn / n_up, 2) if n_up else np.nan,
    })

    comp_df = pd.DataFrame(rows)
    print(comp_df.to_string(index=False))

    sec_up_df = me_df[(me_df["Loc"] == "Secreted") & (me_df["adj.P.Val"] < 0.05) & (me_df["logFC"] > 0)].copy()
    sec_up_fc = sec_up_df.sort_values("logFC", ascending=False).reset_index(drop=True)
    sec_up_q = sec_up_df.sort_values("adj.P.Val", ascending=True).reset_index(drop=True)
    lipg_fc_rank = int(sec_up_fc.index[sec_up_fc["AptName"] == "seq.23148.100"][0]) + 1
    lipg_q_rank = int(sec_up_q.index[sec_up_q["AptName"] == "seq.23148.100"][0]) + 1
    print(f"  LIPG rank among {len(sec_up_df)} FDR-sig upregulated Secreted aptamers (out of {int((me_df['Loc']=='Secreted').sum())} tested): "
          f"#{lipg_fc_rank} by log2FC, #{lipg_q_rank} by q-value")

    mit_up_df = mito_df[(mito_df["adj.P.Val"] < 0.05) & (mito_df["logFC"] > 0)].copy()
    mit_up_fc = mit_up_df.sort_values("logFC", ascending=False).reset_index(drop=True)
    mit_up_q = mit_up_df.sort_values("adj.P.Val", ascending=True).reset_index(drop=True)
    ftmt_fc_rank = int(mit_up_fc.index[mit_up_fc["AptName"] == "seq.8048.9"][0]) + 1
    ftmt_q_rank = int(mit_up_q.index[mit_up_q["AptName"] == "seq.8048.9"][0]) + 1
    print(f"  FTMT rank among {len(mit_up_df)} FDR-sig upregulated MitoCarta 3.0 aptamers (out of {len(mito_df)} tested): "
          f"#{ftmt_fc_rank} by log2FC, #{ftmt_q_rank} by q-value")

    return comp_df


def main():
    parser = argparse.ArgumentParser(description="Reproducible audit of Hoel et al. (2026) proteomics for ME/CFS v2.8 hypothesis.")
    parser.add_argument("--mmc2", default="mmc2 (1).xlsx", help="Path to mmc2 Excel file (2_log2Matrix)")
    parser.add_argument("--mmc4", default="mmc4.xlsx", help="Path to mmc4 Excel file (limma sheets)")
    parser.add_argument("--outdir", default="audit_outputs", help="Directory to write CSV outputs")
    args = parser.parse_args()

    mat, sheets = load_data(args.mmc2, args.mmc4)
    os.makedirs(args.outdir, exist_ok=True)

    run_clinical_severity(mat).to_csv(os.path.join(args.outdir, "cohort_clinical_severity.csv"), index=False)
    run_anchor_proteome(sheets).to_csv(os.path.join(args.outdir, "anchor_proteome_summary.csv"), index=False)
    run_secondary_subtype_tests(mat).to_csv(os.path.join(args.outdir, "subtype_secondary_tests.csv"), index=False)
    run_clinical_correlations(mat).to_csv(os.path.join(args.outdir, "clinical_correlations.csv"), index=False)
    run_slox1_deconvolution(mat).to_csv(os.path.join(args.outdir, "slox1_deconvolution.csv"), index=False)
    run_compartment_skew_and_ranks(sheets).to_csv(os.path.join(args.outdir, "compartment_skew_and_ranks.csv"), index=False)
    print(f"\nAll CSV audit tables written to ./{args.outdir}/")


if __name__ == "__main__":
    main()
