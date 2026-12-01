import json,csv,collections,numpy as np,math,os
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SP=ROOT+'/intermediate/'      # ext_*.jsonl (extract.py) and sam_*.json (sam_metrics.py)
KEY=ROOT+'/input/sequences/'   # shuffle key tables (the shuffles that were mapped)
CH=['chr%d'%i for i in range(1,23)]+['chrX','chrY']
CL=[248956422,242193529,198295559,190214555,181538259,170805979,159345973,145138636,138394717,133797422,135086622,133275309,114364328,107043718,101991189,90338345,83257441,80373285,58617616,64444167,46709983,50818468,156040895,57227415]
G=sum(CL); EXP=np.array(CL)/G
rng=np.random.default_rng(3)
def boot(v,n=1000):
    v=np.asarray(v,float)
    if len(v)==0: return [np.nan]*3
    m=v[rng.integers(0,len(v),(n,len(v)))].mean(1); return [float(v.mean()),float(np.percentile(m,2.5)),float(np.percentile(m,97.5))]
lbin=lambda L: L if L<=20 else (21 if L<=25 else 26)
BINS=[11,12,13,14,15,16,17,18,19,20,21,26]
OUT={}
for virus,pre in (('SC2','sc2'),('OC43','OC43')):
    R=[json.loads(l) for l in open(SP+f'ext_{pre}_inserts_11_to_34.jsonl')]
    key=list(csv.reader(open(KEY+f'{pre}_dinuc_key.tsv'),delimiter='\t'))[1:]
    assert len(key)==len(R) and all(k[1]==r['id'] for k,r in zip(key,R)), 'order mismatch'
    OUT[virus]={'n':len(R),'reps':{}}
    for k in (1,2,3):
        sam=json.load(open(SP+f'sam_{pre}_dinuc{k}.json'))
        try:
            T={int(json.loads(l)['id'].split('_')[1]):json.loads(l) for l in open(SP+f'ext_{pre}_dinuc{k}.jsonl')}
        except FileNotFoundError: T=None
        keep=[]; ident=capped=0
        for i,r in enumerate(R):
            s=sam[str(i)]
            if key[i][2]==key[i][3+k]: ident+=1; continue
            if r['n_loci']>=100000 or s[1]>=100000: capped+=1; continue
            keep.append(i)
        d={'kept':len(keep),'excluded_identical':ident,'excluded_capped':capped}
        # mapping rate by bin, loci medians
        mp=collections.defaultdict(lambda:[0,0,0]); loci_r=collections.defaultdict(list); loci_d=collections.defaultdict(list)
        for i in keep:
            r=R[i]; s=sam[str(i)]; b=lbin(r['len']); mp[b][0]+=1; mp[b][1]+=r['n_loci']>0; mp[b][2]+=s[1]>0
            loci_r[r['len']].append(r['n_loci']); loci_d[r['len']].append(s[1])
        d['map']={str(b):mp[b] for b in BINS}
        d['loci_med']={str(L):[float(np.median(loci_r[L])),float(np.median(loci_d[L]))] for L in range(11,17)}
        # strand (mapped inserts)
        sr=[R[i]['plus']/(R[i]['plus']+R[i]['minus']) for i in keep if R[i]['n_loci']>0]
        sd=[sam[str(i)][2]/(sam[str(i)][2]+sam[str(i)][3]) for i in keep if sam[str(i)][1]>0]
        d['strand']={'real':boot(sr),'dinuc':boot(sd)}
        # chromosome shares
        def cv(c):
            c=np.array(c,float); return c/c.sum() if c.sum()>0 else None
        vr=[cv([R[i]['chrom'].get(c,0) for c in CH]) for i in keep]; vr=np.array([x for x in vr if x is not None]).mean(0)
        vd=[cv(sam[str(i)][4]) for i in keep]; vd=np.array([x for x in vd if x is not None]).mean(0)
        d['chrom']={'real':vr.tolist(),'dinuc':vd.tolist(),'r_real':float(np.corrcoef(vr,EXP)[0,1]),'r_dinuc':float(np.corrcoef(vd,EXP)[0,1]),'r_real_vs_dinuc':float(np.corrcoef(vr,vd)[0,1])}
        # class / sense (annotated sets only), restricted to the same kept inserts
        if T is not None:
            kk=[i for i in keep if i in T]
            cr={c:boot([R[i]['cls'].get(c,0)/R[i]['uniq'] for i in kk if R[i]['n_loci']>0]) for c in '123456'}
            cd={c:boot([T[i]['cls'].get(c,0)/T[i]['uniq'] for i in kk if T[i]['n_loci']>0]) for c in '123456'}
            sr_=[R[i]['sense']/(R[i]['sense']+R[i]['antisense']) for i in kk if R[i]['n_loci']>0 and R[i]['sense']+R[i]['antisense']>0]
            sd_=[T[i]['sense']/(T[i]['sense']+T[i]['antisense']) for i in kk if T[i]['n_loci']>0 and T[i]['sense']+T[i]['antisense']>0]
            d['class']={'real':cr,'dinuc':cd}; d['sense']={'real':boot(sr_),'dinuc':boot(sd_)}
        OUT[virus]['reps'][k]=d
    print(f'\n===== {virus} (n={len(R)}) =====')
    for k,d in OUT[virus]['reps'].items():
        print(f' rep{k}: kept {d["kept"]} (excluded {d["excluded_identical"]} unchanged shuffles, {d["excluded_capped"]} capped)')
        print('   host-match % by length real/dinuc:',{b:(round(100*d['map'][b][1]/d['map'][b][0],1),round(100*d['map'][b][2]/d['map'][b][0],1)) for b in ('13','14','15','16','17','18','20')})
        print('   median loci L=11..16 real/dinuc:',{L:tuple(v) for L,v in d['loci_med'].items()})
        print('   + strand frac real %.4f [%.4f,%.4f]  dinuc %.4f [%.4f,%.4f]'%(*d['strand']['real'],*d['strand']['dinuc']), '| chrom r vs genome: real %.3f dinuc %.3f; real~dinuc %.4f'%(d['chrom']['r_real'],d['chrom']['r_dinuc'],d['chrom']['r_real_vs_dinuc']))
        if 'class' in d: print('   class real vs dinuc:',{c:(round(d['class']['real'][c][0],3),round(d['class']['dinuc'][c][0],3)) for c in '123456'},' sense real %.3f dinuc %.3f'%(d['sense']['real'][0],d['sense']['dinuc'][0]))
json.dump(OUT,open(ROOT+'/output/host_metrics_native_vs_dinuc.json','w'))
