import sys,json,collections
name=sys.argv[1]; path=sys.argv[2]
CH=['chr%d'%i for i in range(1,23)]+['chrX','chrY']; chi={c:i for i,c in enumerate(CH)}
rec={}   # read index -> [seq_len, n_loci(lines), plus, minus, chrom counts(list 24)]
for line in open(path):
    if line[0]=='@': continue
    p=line.split('\t',11); fl=int(p[1]); rid=p[0]; idx=int(rid.split('_')[1])
    r=rec.get(idx)
    if r is None: r=rec[idx]=[len(p[9]),0,0,0,[0]*24]
    if fl&4: continue
    r[1]+=1
    if fl&16: r[3]+=1
    else: r[2]+=1
    c=chi.get(p[2])
    if c is not None: r[4][c]+=1
json.dump({str(k):v for k,v in rec.items()},open(sys.argv[3],'w'))
print(name,len(rec),'reads')
