#!/usr/bin/env python3
"""
Annotate bowtie2 alignments (SAM) with a RefSeq GFF3.

Output: one row per (read, unique mapping locus, distinct annotation).
  - A read with N mapping sites gets rows for each site.
  - A site overlapping several *different* kinds of annotation (e.g. an mRNA and
    a lncRNA of different genes, or a gene and an enhancer) gets one row each.
  - Redundant hierarchy is collapsed: gene -> mRNA -> exon is reported once, at
    the transcript level, as feature_type=mRNA with region=exon/intron.
    Isoforms of the same gene and type are merged into one row (region is
    "exon" if the hit is inside an exon of ANY isoform).
  - Sites with no annotation get one row with feature_type="none".
  - With --fasta, reads present in the FASTA but absent from the SAM (e.g. mapped
    with --no-unal) get one row with feature_type="unmapped" and n_loci=0.
  - A "sample" column (--sample, default: SAM file name) is the first column.

Usage:
    python annotate_bowtie2_hits.py hits.sam --gff annotation.gff.gz --out hits_annotated.tsv \\
        --fasta reads.fasta --sample my_sample
    samtools view hits.bam | python annotate_bowtie2_hits.py - --gff ... --out ...

Requires: pandas, numpy, ncls   (pip install pandas numpy ncls)
"""
import argparse
import gzip
import os
import re
import sys

import numpy as np
import pandas as pd
from ncls import NCLS

# GFF feature types that are never reported as their own annotation.
SKIP_TYPES = {"region", "match", "cDNA_match", "CDS", "exon"}
GENE_TYPES = {"gene", "pseudogene"}
REGION_LABEL = {0: "exon", 1: "exon_boundary", 2: "intron", 3: ""}

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
REF_OPS = set("MDN=X")


# --------------------------------------------------------------------------- SAM
def parse_sam(handle):
    rows = []
    for line in handle:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        flag = int(f[1])
        if flag & 4:  # unmapped
            continue
        reflen = sum(int(n) for n, op in CIGAR_RE.findall(f[5]) if op in REF_OPS)
        rev = bool(flag & 16)
        seq = f[9]
        if rev and seq != "*":
            seq = seq.translate(COMP)[::-1]  # back to the original read orientation
        start0 = int(f[3]) - 1
        rows.append((f[0], seq, f[2], start0, start0 + reflen, "-" if rev else "+"))
    df = pd.DataFrame(rows, columns=["read_id", "seq", "chrom", "start0", "end", "strand"])
    return df.drop_duplicates(["read_id", "chrom", "start0", "end", "strand"]).reset_index(drop=True)


def read_fasta(path):
    """FASTA -> DataFrame[read_id, seq]. read_id is the header up to first whitespace
    (as bowtie2 names reads)."""
    opener = gzip.open if path.endswith(".gz") else open
    ids, seqs, cur = [], [], []
    with opener(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if ids:
                    seqs.append("".join(cur))
                ids.append(line[1:].split()[0] if line[1:].split() else "")
                cur = []
            elif line:
                cur.append(line)
    if ids:
        seqs.append("".join(cur))
    return pd.DataFrame({"read_id": ids, "seq": seqs})


# --------------------------------------------------------------------------- GFF
def attr(s, key):
    return s.str.extract(rf"(?:^|;){key}=([^;]*)", expand=False)


def load_gff(path, chroms):
    cols = ["chrom", "source", "ftype", "start", "end", "score", "strand", "phase", "attrs"]
    units, exons = [], []
    reader = pd.read_csv(path, sep="\t", header=None, names=cols, usecols=[0, 1, 2, 3, 4, 6, 8],
                         dtype=str, quoting=3, chunksize=500_000)
    for ch in reader:
        ch = ch[~ch["chrom"].str.startswith("#") & ch["attrs"].notna() & ch["chrom"].isin(chroms)]
        ex = ch[ch["ftype"] == "exon"]
        if len(ex):
            e = pd.DataFrame({"chrom": ex["chrom"], "s0": ex["start"].astype(np.int64) - 1,
                              "end": ex["end"].astype(np.int64),
                              "parent": attr(ex["attrs"], "Parent").str.split(",")})
            exons.append(e.explode("parent"))
        un = ch[~ch["ftype"].isin(SKIP_TYPES)]
        if len(un):
            units.append(pd.DataFrame({
                "chrom": un["chrom"], "source": un["source"], "ftype": un["ftype"],
                "s0": un["start"].astype(np.int64) - 1, "end": un["end"].astype(np.int64),
                "annot_strand": un["strand"], "tid": attr(un["attrs"], "ID"),
                "parent": attr(un["attrs"], "Parent").str.split(",").str[0],
                "name": attr(un["attrs"], "Name"), "gene": attr(un["attrs"], "gene"),
                "biotype": attr(un["attrs"], "gene_biotype")}))
    units = pd.concat(units, ignore_index=True)
    exons = pd.concat(exons, ignore_index=True) if exons else pd.DataFrame(
        columns=["chrom", "s0", "end", "parent"])
    return units, exons


def classify_units(units, exons):
    """Decide which GFF rows get reported, and attach gene-level info."""
    tx_ids = set(exons["parent"].dropna())
    units["is_tx"] = units["tid"].isin(tx_ids)
    units["is_gene"] = units["ftype"].isin(GENE_TYPES) & ~units["is_tx"]

    # genes that already have a reported child (transcript or other sub-feature) are
    # dropped, so gene + mRNA + exon is not reported three times
    covered = set(units.loc[~units["is_gene"], "parent"].dropna())
    genes = units[units["is_gene"]]
    gene_biotype = dict(zip(genes["tid"], genes["biotype"]))
    gene_name = dict(zip(genes["tid"], genes["gene"].fillna(genes["name"])))

    keep = units[~units["is_gene"] | ~units["tid"].isin(covered)].copy()
    own_gene = keep["is_gene"] | keep["parent"].isna()
    keep["gene_id"] = np.where(own_gene, keep["tid"], keep["parent"])
    keep["gene_name"] = keep["gene"].fillna(keep["name"]).fillna(keep["gene_id"].map(gene_name))
    keep["gene_biotype"] = keep["biotype"].fillna(keep["gene_id"].map(gene_biotype))
    return keep.reset_index(drop=True)


# ------------------------------------------------------------------------ overlap
def overlaps(q_s, q_e, s_s, s_e):
    """Indices (query, subject) of overlapping half-open intervals."""
    tree = NCLS(s_s.astype(np.int64), s_e.astype(np.int64), np.arange(len(s_s), dtype=np.int64))
    return tree.all_overlaps_both(q_s.astype(np.int64), q_e.astype(np.int64),
                                  np.arange(len(q_s), dtype=np.int64))


def annotate(loci, units, exons):
    # one interval tree for all chromosomes: shift each chromosome into its own range
    codes = {c: i for i, c in enumerate(loci["chrom"].unique())}
    off = lambda chrom: chrom.map(codes).astype(np.int64) * (1 << 34)
    loci_off, unit_off, ex_off = off(loci["chrom"]), off(units["chrom"]), off(exons["chrom"])

    q_s, q_e = loci["start0"].values + loci_off.values, loci["end"].values + loci_off.values

    qi, ui = overlaps(q_s, q_e, units["s0"].values + unit_off.values, units["end"].values + unit_off.values)
    ov = units.iloc[ui].reset_index(drop=True)
    ov["locus"] = qi

    # exon / intron status for transcript-type units
    qe, ei = overlaps(q_s, q_e, exons["s0"].values + ex_off.values, exons["end"].values + ex_off.values)
    ex_hit = pd.DataFrame({
        "locus": qe, "tid": exons["parent"].values[ei],
        "contained": (exons["s0"].values[ei] + ex_off.values[ei] <= q_s[qe]) &
                     (exons["end"].values[ei] + ex_off.values[ei] >= q_e[qe])})
    ex_hit = ex_hit.groupby(["locus", "tid"], as_index=False)["contained"].max()
    ov = ov.merge(ex_hit, on=["locus", "tid"], how="left")

    rank = np.full(len(ov), 3)  # 3 = not a transcript (gene w/o transcripts, enhancer, ...)
    tx = ov["is_tx"].values
    rank[tx & (ov["contained"] == True).values] = 0           # noqa: E712  fully inside an exon
    rank[tx & (ov["contained"] == False).values] = 1          # noqa: E712  overlaps exon edge
    rank[tx & ov["contained"].isna().values] = 2              # in the transcript, no exon overlap
    ov["rank"] = rank

    # collapse isoforms: one row per (locus, gene, feature type)
    src = ov[["locus", "gene_id", "ftype", "source"]].drop_duplicates()
    src = src.groupby(["locus", "gene_id", "ftype"])["source"].agg(lambda s: ",".join(sorted(set(s)))).rename("source")
    ann = ov.groupby(["locus", "gene_id", "ftype"]).agg(
        gene_name=("gene_name", "first"), gene_biotype=("gene_biotype", "first"),
        annot_strand=("annot_strand", "first"), rank=("rank", "min"),
        n_transcripts=("tid", "nunique"), example_feature_id=("tid", "first")).join(src).reset_index()
    ann["region"] = ann["rank"].map(REGION_LABEL)
    ann = ann.rename(columns={"ftype": "feature_type"}).drop(columns="rank")
    return ann


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sam", help="SAM file from bowtie2, or '-' for stdin (e.g. samtools view x.bam | ...)")
    ap.add_argument("--gff", required=True, help="GFF3 (optionally .gz)")
    ap.add_argument("--fasta", help="original reads FASTA (optionally .gz); reads absent from the SAM "
                                    "are added as feature_type='unmapped'")
    ap.add_argument("--sample", help="value for the 'sample' column (default: SAM file name without extension)")
    ap.add_argument("--out", required=True, help="output TSV (add .gz to compress)")
    a = ap.parse_args()

    if a.sample is None:
        if a.sam == "-":
            ap.error("--sample is required when reading the SAM from stdin")
        a.sample = os.path.basename(a.sam).split(".")[0]

    hits = parse_sam(sys.stdin if a.sam == "-" else open(a.sam))
    print(f"{len(hits):,} alignments, {hits['read_id'].nunique():,} reads", file=sys.stderr)

    loci = hits[["chrom", "start0", "end", "strand"]].drop_duplicates().reset_index(drop=True)
    loci["locus"] = loci.index
    hits = hits.merge(loci, on=["chrom", "start0", "end", "strand"])
    hits["n_loci"] = hits.groupby("read_id")["locus"].transform("size")

    units, exons = load_gff(a.gff, set(loci["chrom"]))
    units = classify_units(units, exons)
    print(f"{len(units):,} reportable annotation features, {len(exons):,} exons", file=sys.stderr)

    ann = annotate(loci, units, exons)
    out = hits.merge(ann, on="locus", how="left")
    if a.fasta:
        fa = read_fasta(a.fasta)
        unm = fa[~fa["read_id"].isin(hits["read_id"])].copy()
        print(f"{len(fa):,} reads in FASTA, {len(unm):,} unmapped", file=sys.stderr)
        unm["n_loci"] = 0
        unm["feature_type"] = "unmapped"
        out = pd.concat([out, unm], ignore_index=True)
    out["feature_type"] = out["feature_type"].fillna("none")
    known = out["annot_strand"].isin(["+", "-"])
    out["same_strand"] = pd.array(np.where(known, out["annot_strand"] == out["strand"], -1), dtype="Int8")
    out["same_strand"] = out["same_strand"].replace(-1, pd.NA)  # 1 = same strand as annotation, 0 = opposite
    out["n_transcripts"] = out["n_transcripts"].astype("Int64")
    out["start"] = (out["start0"] + 1).astype("Int64")
    out["end"] = out["end"].astype("Int64")
    out["n_loci"] = out["n_loci"].astype("Int64")
    out["sample"] = a.sample
    out["read_len"] = out["seq"].str.len()
    out = out[["sample", "read_id", "seq", "read_len", "n_loci", "chrom", "start", "end", "strand",
               "feature_type", "region", "gene_id", "gene_name", "gene_biotype", "source",
               "annot_strand", "same_strand", "n_transcripts", "example_feature_id"]]
    out = out.sort_values(["read_id", "chrom", "start", "feature_type"])
    out.to_csv(a.out, sep="\t", index=False)
    print(f"wrote {len(out):,} rows to {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
