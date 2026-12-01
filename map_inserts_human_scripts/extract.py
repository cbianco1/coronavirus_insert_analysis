import sys,csv,json,collections
tsv,out=sys.argv[1],sys.argv[2]
csv.field_size_limit(10**8)
def cls(region,biotype,ftype):
    if region in('exon','exon_boundary'):
        return 1 if biotype=='protein_coding' else 2           # coding exon / non-coding-RNA exon
    if region=='intron':
        return 3 if biotype=='protein_coding' else 4           # protein-coding-gene intron / ncRNA-gene intron
    if ftype=='none' or ftype=='': return 6                    # unannotated
    return 5                                                   # other annotated (pseudogene, regulatory, centromere ...)
def flush(f,rec):
    if rec is None: return
    rid,seq,L,nl,loci=rec
    pl=mi=0; chrom=collections.Counter(); cl=collections.Counter(); sense=[0,0]
    for (c,s,e,st),(rank,same) in loci.items():
        if st=='+': pl+=1
        else: mi+=1
        chrom[c]+=1; cl[rank]+=1
        if rank in (1,2,3,4) and same in('0','1'): sense[int(same)]+=1
    f.write(json.dumps({'id':rid,'seq':seq,'len':L,'n_loci':nl,'uniq':len(loci),'plus':pl,'minus':mi,'chrom':chrom,'cls':cl,'antisense':sense[0],'sense':sense[1]})+'\n')
with open(tsv) as fh, open(out,'w') as fo:
    r=csv.reader(fh,delimiter='\t'); next(r)
    cur=None; rec=None
    for row in r:
        rid=row[1]
        if rid!=cur:
            flush(fo,rec); cur=rid; rec=[rid,row[2],int(row[3]),int(row[4]),{}]
        if rec[3]==0 or not row[5]: continue
        key=(row[5],row[6],row[7],row[8]); rk=cls(row[10],row[13],row[9])
        old=rec[4].get(key)
        if old is None or rk<old[0]: rec[4][key]=(rk,row[16])
    flush(fo,rec)
print('done',tsv)
