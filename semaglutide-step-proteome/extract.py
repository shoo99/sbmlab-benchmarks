"""Extract the per-aptamer summary statistics needed by analyze.py from the paper's Supplementary Data (supp.xlsx,
fetched by download.sh) into one small tracked table, step_summary.tsv.gz. Needs pandas + openpyxl.
Sheets used: S2/S3 = semaglutide 2.4 mg vs placebo, change from baseline to week 68 (STEP 1 / STEP 2);
S6/S7 = the same model with percent change and baseline of body weight and HbA1c added as covariates.
Values are copied unchanged. Usage: python3 extract.py
"""
import pandas as pd

SHEETS = {"s1": "S2_tx_STEP1", "s2": "S3_tx_STEP2", "s1adj": "S6_tx_blocked_STEP1", "s2adj": "S7_tx_blocked_STEP2"}
KEEP = ["effect_size", "std_error", "pvalue", "pvalue_adj", "qvalue"]
ANNOT = ["ANALYTEID", "Target", "TargetFullName", "UniProt", "EntrezGeneSymbol"]
out = None
for tag, sheet in SHEETS.items():
    d = pd.read_excel("supp.xlsx", sheet_name=sheet)
    assert d.ANALYTEID.is_unique and len(d) == 7289, sheet
    assert set(d.term) == {"TRT01PSema 2.4 mg"}, sheet
    d = d[ANNOT + KEEP].rename(columns={c: f"{tag}_{c}" for c in KEEP})
    out = d if out is None else out.merge(d.drop(columns=ANNOT[1:]), on="ANALYTEID", how="inner", validate="1:1")
assert len(out) == 7289
out = out.sort_values("ANALYTEID")
out.to_csv("step_summary.tsv.gz", sep="\t", index=False, float_format="%.6g", compression={"method": "gzip", "mtime": 0})
c = pd.read_excel("supp.xlsx", sheet_name="S1_biosample_clin_STEP1_2")
c.to_csv("clinical_summary.tsv", sep="\t", index=False, float_format="%.6g")
print("wrote step_summary.tsv.gz", out.shape, "and clinical_summary.tsv", c.shape)
