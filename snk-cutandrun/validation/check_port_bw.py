#!/usr/bin/env python
"""Check port-format bigWigs: scaled = RPM x scale_factor; sample = mean of replicates.
Usage (deeptools image): python check_port_bw.py <results_dir>"""
import csv, os, sys
import numpy as np, pyBigWig

R = sys.argv[1]
BW = f"{R}/03_peak_calling/03_bed_to_bigwig"
rows = {}
with open(f"{R}/pipeline_info/samplesheet.valid.csv") as fh:
    for r in csv.DictReader(fh):
        rows[r["sample"]] = r

def vals(p):
    f = pyBigWig.open(p)
    out = {c: np.nan_to_num(np.array(f.values(c, 0, n))) for c, n in f.chroms().items()}
    f.close()
    return out

bad = 0
groups = {}
for s, r in rows.items():
    a, b = vals(f"{BW}/replicate_bws/{s}.bigWig"), vals(f"{BW}/replicate_bws/{s}.scaled.bigWig")
    sf = float(r["scale_factor"])
    err = max(np.max(np.abs(a[c] * sf - b[c])) for c in a)
    rel = err / max(np.max(a[c]) for c in a)
    ok = rel < 1e-4
    bad += not ok
    print(f"{'OK ' if ok else 'BAD'} scaled {s}: sf={sf} max|RPM*sf - scaled|={err:.3g} (rel {rel:.2g})")
    groups.setdefault(f"{r['condition']}_{r['protein']}", []).append(s)
for g, ss in groups.items():
    ss = sorted(set(ss))
    msf = sum(float(rows[s]["scale_factor"]) for s in ss) / len(ss)
    reps = [vals(f"{BW}/replicate_bws/{s}.bigWig") for s in ss]
    # sample = bigwigAverage of the RPM replicates (bins of bigwig_merge_binsize);
    # sample.scaled = the same mean x the mean replicate scale_factor (snk-chipseq design)
    for sc, k in (("", 1.0), (".scaled", msf)):
        err = 0.0
        f = pyBigWig.open(f"{BW}/sample_bws/{g}{sc}.bigWig")
        for c, n in f.chroms().items():
            for st, en, v in (f.intervals(c) or [])[::50]:
                exp = k * np.mean([rp[c][st:en].mean() for rp in reps])
                err = max(err, abs(exp - v) / max(abs(exp), 1e-9) if exp > 1e-6 else abs(v))
        f.close()
        ok = err < 1e-3
        bad += not ok
        print(f"{'OK ' if ok else 'BAD'} sample{sc or ' rpm'} {g} = {k:g} x mean{ss}: max rel err {err:.2g}")
# RPM: replicate bigWig integral ~ 1e6 * fragment-length coverage / mapped; just print sums
print("BAD" if bad else "ALL OK", bad)
