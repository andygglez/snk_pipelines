#!/usr/bin/env python
"""Compare an nf-core/cutandrun results tree with a snk-cutandrun results tree.

Runs inside the deeptools image (python + numpy + pysam + pyBigWig):
  apptainer exec deeptools.img python compare_trees.py <nfcore_results> <snk_results> [--ignore REGEX ...]

Per file verdict:
  identical      byte-identical
  same-content   same records/values once the container format is set aside
                 (BAM records + header without @PG, bigWig intervals, gz text,
                 npz arrays, sorted text lines)
  differs        with a short description (first differing lines)
and the inventory (files only in one tree).
"""
import argparse
import filecmp
import gzip
import os
import re
import sys

IGNORE_DEFAULT = [
    r"^pipeline_info/(execution_|pipeline_dag|pipeline_report|params_)",
    r"^temp_workdir/",
    r"(^|/)\.snakemake_timestamp$",
]


def walk(root):
    out = set()
    for d, _, files in os.walk(root):
        for f in files:
            out.add(os.path.relpath(os.path.join(d, f), root))
    return out


def is_gzip(path):
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def text_lines(path):
    opener = gzip.open if is_gzip(path) else open
    with opener(path, "rt", errors="replace") as fh:
        return fh.read().splitlines()


def first_diff(a, b, n=3):
    out = []
    for i, (x, y) in enumerate(zip(a, b)):
        if x != y:
            out.append(f"    line {i + 1}:\n      nf : {x[:200]}\n      snk: {y[:200]}")
            if len(out) >= n:
                break
    if len(a) != len(b):
        out.append(f"    lines: nf {len(a)} vs snk {len(b)}")
    return "\n".join(out)


def cmp_bam(a, b):
    import pysam

    def recs(p):
        with pysam.AlignmentFile(p, "rb", check_sq=False) as fh:
            hdr = [l for l in str(fh.header).splitlines() if not l.startswith("@PG")]
            return hdr, [r.to_string() for r in fh]

    ha, ra = recs(a)
    hb, rb = recs(b)
    if ha != hb:
        return "differs", "header (without @PG) differs\n" + first_diff(ha, hb)
    if ra == rb:
        return "same-content", f"{len(ra)} records identical (@PG lines may differ)"
    if sorted(ra) == sorted(rb):
        return "same-content", f"{len(ra)} records identical, order differs"
    return "differs", f"records: nf {len(ra)} vs snk {len(rb)}\n" + first_diff(ra, rb)


def cmp_bigwig(a, b):
    import pyBigWig

    fa, fb = pyBigWig.open(a), pyBigWig.open(b)
    if fa.chroms() != fb.chroms():
        return "differs", "chromosomes differ"
    for c, ln in fa.chroms().items():
        ia, ib = fa.intervals(c) or (), fb.intervals(c) or ()
        if ia != ib:
            return "differs", f"intervals differ on {c}: {len(ia)} vs {len(ib)}"
    return "same-content", "all intervals identical"


def cmp_npz(a, b):
    import numpy as np

    za, zb = np.load(a, allow_pickle=True), np.load(b, allow_pickle=True)
    if sorted(za.files) != sorted(zb.files):
        return "differs", f"arrays {za.files} vs {zb.files}"
    for k in za.files:
        x, y = za[k], zb[k]
        if x.shape != y.shape:
            return "differs", f"{k}: shape {x.shape} vs {y.shape}"
        if x.dtype.kind in "fc":
            if not np.allclose(x, y, equal_nan=True, rtol=0, atol=0):
                return "differs", f"{k}: max abs diff {np.nanmax(np.abs(x - y))}"
        elif not (x == y).all():
            return "differs", f"{k} differs"
    return "same-content", "all arrays identical"


def cmp_zip(a, b):
    import zipfile

    with zipfile.ZipFile(a) as za, zipfile.ZipFile(b) as zb:
        ma = {i.filename: i.CRC for i in za.infolist()}
        mb = {i.filename: i.CRC for i in zb.infolist()}
    if ma == mb:
        return "same-content", "all zip members identical (timestamps differ)"
    diff = sorted(k for k in set(ma) | set(mb) if ma.get(k) != mb.get(k))
    return "differs", "zip members differ: " + ", ".join(diff[:6])


def _perm(labels):
    """column order that sorts by label (stable)."""
    return sorted(range(len(labels)), key=lambda i: labels[i])


def cmp_labeled_npz(a, b):
    """multiBamSummary: same matrix once columns are ordered by label."""
    import numpy as np

    za, zb = np.load(a, allow_pickle=True), np.load(b, allow_pickle=True)
    if "labels" not in za.files or "matrix" not in za.files:
        return None
    la, lb = [str(x) for x in za["labels"]], [str(x) for x in zb["labels"]]
    if sorted(la) != sorted(lb):
        return "differs", f"labels {la} vs {lb}"
    ma, mb = za["matrix"][:, _perm(la)], zb["matrix"][:, _perm(lb)]
    if ma.shape == mb.shape and np.array_equal(ma, mb, equal_nan=True):
        return "same-content", "identical matrix once samples are ordered by label"
    return "differs", "matrix differs after ordering samples by label"


def cmp_corr_tab(la, lb):
    """plotCorrelation --outFileCorMatrix: symmetric matrix keyed by labels."""
    def parse(lines):
        rows = [l.split("\t") for l in lines if l and not l.startswith("#")]
        cols = rows[0][1:]
        return {(r[0], c): r[i + 1] for r in rows[1:] for i, c in enumerate(cols)}
    try:
        pa, pb = parse(la), parse(lb)
    except Exception:  # noqa: BLE001
        return None
    if pa == pb:
        return "same-content", "identical correlations once samples are ordered by label"
    return None


def cmp_pca_tab(la, lb, tol=1e-9):
    """plotPCA --outFileNameData: loadings per sample, equal up to the sign of each component."""
    def parse(lines):
        rows = [l.split("\t") for l in lines if l and not l.startswith("#")]
        hdr = rows[0]
        out = {}
        for r in rows[1:]:
            vals = {hdr[i]: float(r[i]) for i in range(1, len(hdr))}
            out[r[0]] = vals
        return out
    try:
        pa, pb = parse(la), parse(lb)
    except Exception:  # noqa: BLE001
        return None
    if pa.keys() != pb.keys():
        return None
    for comp in pa:
        va, vb = pa[comp], pb[comp]
        if va.keys() != vb.keys():
            return None
        ev = "Eigenvalue"
        if abs(va[ev] - vb[ev]) > tol * max(1.0, abs(va[ev])):
            return None
        keys = [k for k in va if k != ev]
        same = all(abs(va[k] - vb[k]) <= tol for k in keys)
        flip = all(abs(va[k] + vb[k]) <= tol for k in keys)
        if not (same or flip):
            return None
    return "same-content", "identical PCA once samples are ordered by label (component signs may flip)"


def cmp_dt_matrix(la, lb):
    """computeMatrix / plotHeatmap matrices with several samples: reorder the
    per-sample column blocks by sample label, then compare rows (order-free)."""
    import json

    def canon(lines):
        if not lines or not lines[0].startswith("@"):
            return None
        hdr = json.loads(lines[0][1:])
        labels, bounds = hdr["sample_labels"], hdr["sample_boundaries"]
        order = _perm(labels)
        rows = []
        for l in lines[1:]:
            f = l.split("\t")
            vals = f[6:]
            blocks = [vals[bounds[i]:bounds[i + 1]] for i in range(len(labels))]
            rows.append("\t".join(f[:6] + [v for i in order for v in blocks[i]]))
        for k, v in list(hdr.items()):
            if isinstance(v, list) and len(v) == len(labels) and k != "sample_boundaries":
                hdr[k] = [v[i] for i in order]
        hdr.pop("sample_boundaries")
        return json.dumps(hdr, sort_keys=True), sorted(rows)
    try:
        ca, cb = canon(la), canon(lb)
    except Exception:  # noqa: BLE001
        return None
    if ca is not None and ca == cb:
        return "same-content", "identical rows once sample blocks are ordered by label"
    return None


def cmp_vals_tab(la, lb):
    """computeMatrix --outFileNameMatrix: header line 3 holds a label per column."""
    def canon(lines):
        labels = lines[2].split("\t")[1:]
        order = _perm(labels)
        out = lines[:2] + ["\t".join(sorted(labels))]
        out += sorted("\t".join(l.split("\t")[i] for i in order) for l in lines[3:])
        return out
    try:
        if canon(la) == canon(lb):
            return "same-content", "identical values once sample columns are ordered by label"
    except Exception:  # noqa: BLE001
        return None
    return None


BINARY_REPORT = (".pdf", ".png", ".svg", ".html")


def compare(a, b, rel):
    if filecmp.cmp(a, b, shallow=False):
        return "identical", ""
    if rel.endswith(".bam"):
        return cmp_bam(a, b)
    if rel.endswith((".bigWig", ".bw")):
        return cmp_bigwig(a, b)
    if rel.endswith(".npz"):
        r = cmp_labeled_npz(a, b)
        return r if r else cmp_npz(a, b)
    if rel.endswith(".bai") or rel.endswith(".tbi"):
        return "differs", "index differs (BAM/bgzip block offsets)"
    if rel.endswith(".zip"):
        return cmp_zip(a, b)
    if rel.endswith(BINARY_REPORT):
        return "differs", "report/binary (timestamps or embedded paths expected)"
    try:
        la, lb = text_lines(a), text_lines(b)
    except Exception as e:  # noqa: BLE001
        return "differs", f"unreadable as text: {e}"
    if la == lb:
        return "same-content", "decompressed text identical"
    if sorted(la) == sorted(lb):
        return "same-content", "same lines, order differs"
    for test, pat in ((cmp_corr_tab, ".plotCorrelation.mat.tab"), (cmp_pca_tab, ".plotPCA.tab"),
                      (cmp_dt_matrix, ("computeMatrix.mat.gz", "plotHeatmap.mat.tab")),
                      (cmp_vals_tab, "computeMatrix.vals.mat.tab")):
        if rel.endswith(pat):
            r = test(la, lb)
            if r:
                return r
    return "differs", first_diff(la, lb)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("nf")
    ap.add_argument("snk")
    ap.add_argument("--ignore", action="append", default=[])
    args = ap.parse_args()
    ign = [re.compile(p) for p in IGNORE_DEFAULT + args.ignore]
    keep = lambda r: not any(p.search(r) for p in ign)
    fa = {r for r in walk(args.nf) if keep(r)}
    fb = {r for r in walk(args.snk) if keep(r)}
    only_nf, only_snk, both = sorted(fa - fb), sorted(fb - fa), sorted(fa & fb)
    counts = {}
    print(f"== Inventory: nf-core {len(fa)} files, snk {len(fb)} files, shared {len(both)}")
    for r in only_nf:
        print(f"ONLY-NF   {r}")
    for r in only_snk:
        print(f"ONLY-SNK  {r}")
    print("== Shared files")
    for r in both:
        verdict, detail = compare(os.path.join(args.nf, r), os.path.join(args.snk, r), r)
        counts[verdict] = counts.get(verdict, 0) + 1
        print(f"{verdict.upper():13s} {r}" + (f"\n{detail}" if detail and verdict == "differs" else
                                              (f"  ({detail})" if detail else "")))
    print("== Summary: " + ", ".join(f"{k} {v}" for k, v in sorted(counts.items())) +
          f", only-nf {len(only_nf)}, only-snk {len(only_snk)}")


if __name__ == "__main__":
    sys.exit(main())
