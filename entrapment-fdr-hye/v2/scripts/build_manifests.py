"""Manifests for the v2 entrapment searches (all finished 11-27). One manifest per database, because paired.py takes
one entrapment FASTA. DIA-NN MBR off = report-first-pass.parquet of the MBR-on run. Baselines (targets lost): DDA as
before (target-only searches on the verified raw files); DIA-NN the new target-only searches with identical settings."""
G = '/mnt/g/entrapment-hye/v2'; F = '/home/sysoft/entrapment-hye/v2/fp'
HDR = "search\tengine\tversion\tmbr\tresult\tbaseline\tentrapment\n"
DIANN = [('on', 'report.parquet'), ('off', 'report-first-pass.parquet')]
def rows(n):
    info = f"{G}/db/{n}/entrapment_info.json"; L = []
    if True:  # 11-30: the prefixed foreign DB was searched with FragPipe and MaxQuant too (run_v2_foreign.sh)
        for m in ('on', 'off'):
            L.append((f"FragPipe {n} MBR {m}", "fragpipe", "FragPipe 24.0", m, f"{F}/fp_{n}_mbr_{m}", f"/home/sysoft/dda-clean/fp/fp_target_only_mbr_{m}", info))
            L.append((f"MaxQuant {n} MBR {m}", "maxquant", "MaxQuant 2.8.1.0", m, f"{G}/mq/mq_{n}_mbr_{m}/raw/combined/txt", f"/mnt/g/dda-clean/mq/mq_target_only_mbr_{m}/raw/combined/txt", info))
    for inst in ('orbi', 'swath'):
        for m, f in DIANN:
            L.append((f"DIA-NN {inst} {n} MBR {m}", "diann", "DIA-NN 2.3.2", m, f"{G}/{inst}/{n}_mbr_on/{f}", f"{G}/{inst}/target_mbr_on/{f}", info))
    return L
for n in ('s1', 's2', 's3', 'foreign'):
    open(f"searches_{n}.tsv", "w").write(HDR + "".join("\t".join(r) + "\n" for r in rows(n)))
info = f"{G}/db/s1/entrapment_info.json"
rep = [("FragPipe s1 MBR on repeat", "fragpipe", "FragPipe 24.0", "on", f"{F}/fp_s1_mbr_on_repeat", "", info),
       ("FragPipe s1 MBR off repeat", "fragpipe", "FragPipe 24.0", "off", f"{F}/fp_s1_mbr_off_repeat", "", info),
       ("MaxQuant s1 MBR off repeat", "maxquant", "MaxQuant 2.8.1.0", "off", f"{G}/mq/mq_s1_mbr_off_repeat/raw/combined/txt", "", info),
       ("DIA-NN orbi s1 MBR on repeat", "diann", "DIA-NN 2.3.2", "on", f"{G}/orbi/s1_mbr_on_repeat/report.parquet", "", info),
       ("DIA-NN orbi s1 MBR off repeat (first pass)", "diann", "DIA-NN 2.3.2", "off", f"{G}/orbi/s1_mbr_on_repeat/report-first-pass.parquet", "", info),
       ("DIA-NN orbi s1 MBR off fresh search", "diann", "DIA-NN 2.3.2", "off", f"{G}/orbi/s1_mbr_off_fresh/report.parquet", "", info)]
open("searches_s1_repeat.tsv", "w").write(HDR + "".join("\t".join(r) + "\n" for r in rep))
print("ok")
