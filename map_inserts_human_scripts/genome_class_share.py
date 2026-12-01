"""Share of the human genome (GRCh38, chr1-22,X,Y, non-N bases) in each functional class, using the SAME annotation
and class rules as the insert analysis (annotate_bowtie2_hits.py + extract.py cls()/best-ranking class per locus).
Method: sample random non-N positions uniformly over the genome; each sample is a locus of WINDOW nt (1 nt = share by base;
15 nt = what a 15-nt chance match would see). Each locus gets the best-ranking class among its annotation rows
(1 protein-coding exon, 2 ncRNA exon, 3 protein-coding intron, 4 ncRNA intron, 5 other annotated, 6 unannotated).
Usage: python3 genome_class_share.py N_SAMPLES seed"""
import sys, os, importlib.util, numpy as np, pandas as pd, pysam
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sp = importlib.util.spec_from_file_location('ann', os.path.join(ROOT, 'scripts', 'annotate_bowtie2_hits.py'))
ann = importlib.util.module_from_spec(sp); sp.loader.exec_module(ann)
N = int(sys.argv[1]); seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
HG = os.environ.get('HUMAN_GENOME_DIR', os.path.join(ROOT, 'reference_genome')) + '/'   # needs GRCh38_no_alt.fa.gz(+.fai/.gzi) and the RefSeq GFF .gz
OUT = os.path.join(ROOT, 'output') + '/'
CHR = ['chr%d' % i for i in range(1, 23)] + ['chrX', 'chrY']
fa = pysam.FastaFile(HG + 'GRCh38_no_alt.fa.gz')
rng = np.random.default_rng(seed)
good = {}
for c in CHR:
    s = np.frombuffer(fa.fetch(c).upper().encode(), dtype=np.uint8)
    good[c] = np.flatnonzero(s != ord('N')); print(c, len(s), len(good[c]), file=sys.stderr)
tot = sum(len(v) for v in good.values()); print('non-N bases', tot, file=sys.stderr)
units, exons = ann.load_gff(HG + 'GCA_000001405.15_GRCh38_full_analysis_set.refseq_annotation.gff.gz', set(CHR))
units = ann.classify_units(units, exons); print(len(units), 'units', len(exons), 'exons', file=sys.stderr)
def cls(region, biotype, ftype):
    if region in ('exon', 'exon_boundary'): return 1 if biotype == 'protein_coding' else 2
    if region == 'intron': return 3 if biotype == 'protein_coding' else 4
    if ftype == 'none' or ftype == '': return 6
    return 5
res = {}
for W in (1, 15):
    rows = []
    for c in CHR:
        n = rng.multinomial(N, [len(good[x]) / tot for x in CHR])[CHR.index(c)] if False else None
    counts = rng.multinomial(N, [len(good[x]) / tot for x in CHR])
    loci = []
    for c, k in zip(CHR, counts):
        pos = rng.choice(good[c], size=k, replace=True)
        loci.append(pd.DataFrame({'chrom': c, 'start0': pos, 'end': pos + W}))
    loci = pd.concat(loci, ignore_index=True); loci['strand'] = '+'; loci['locus'] = loci.index
    a = ann.annotate(loci, units, exons)
    a['cls'] = [cls(r, b, f) for r, b, f in zip(a['region'].fillna(''), a['gene_biotype'], a['feature_type'])]
    best = a.groupby('locus')['cls'].min()
    full = pd.Series(6, index=loci['locus']); full.loc[best.index] = best.values
    res[W] = full.value_counts(normalize=True).reindex(range(1, 7)).fillna(0) * 100
    print('window', W, res[W].round(2).to_dict(), file=sys.stderr)
names = ['Protein-coding exon', 'ncRNA-gene exon', 'Protein-coding gene intron', 'ncRNA-gene intron', 'Other annotated', 'Unannotated']
df = pd.DataFrame({'class': names, 'genome_share_by_base_pct_1nt': res[1].values, 'genome_share_15nt_windows_pct': res[15].values})
df.to_csv(OUT + 'genome_class_share.tsv', sep='\t', index=False, float_format='%.3f'); print(df.to_string())
