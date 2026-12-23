"""How much does each setting move a precursor, and does the shift depend on retention time?
log2(Precursor.Normalised / Precursor.Quantity) per run from report.parquet (Q.Value <= 0.01), by RT decile."""
import sys, polars as pl
R = sys.argv[1] if len(sys.argv) > 1 else "/mnt/g/diann-clean/norm270"
for k in ("default", "no_rt_norm", "no_norm"):
    s = pl.scan_parquet(f"{R}/{k}/report.parquet").select("Run", "RT", "Q.Value", "Precursor.Quantity", "Precursor.Normalised")
    d = s.filter((pl.col("Q.Value") <= .01) & (pl.col("Precursor.Quantity") > 0) & (pl.col("Precursor.Normalised") > 0)).collect()
    d = d.with_columns(f=(pl.col("Precursor.Normalised") / pl.col("Precursor.Quantity")).log(2),
                       run=pl.col("Run").str.extract(r"Condition_([AB])", 1) + "_" + pl.col("Run").str.extract(r"Sample_([A-Za-z]+)", 1),
                       dec=(pl.col("RT").rank("ordinal").over("Run") * 10 / (pl.len().over("Run") + 1)).floor().cast(pl.Int32) + 1)
    print(f"== {k}: {d.height} precursor values")
    a = d.group_by("run").agg(pl.col("f").median().round(3).alias("median"), pl.col("f").quantile(.05).round(3).alias("p05"), pl.col("f").quantile(.95).round(3).alias("p95")).sort("run")
    p = d.group_by("run", "dec").agg(pl.col("f").median().round(3)).sort("dec").pivot(on="dec", index="run", values="f").sort("run")
    with pl.Config(tbl_cols=-1, tbl_width_chars=200, tbl_hide_dataframe_shape=True): print(a); print(p)
