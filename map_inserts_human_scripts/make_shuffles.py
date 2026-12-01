import json,random,collections,sys,os
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import prep_inserts as prep   # dinuc_shuffle() = Altschul-Erickson shuffle
SP=ROOT+'/intermediate/'          # ext_{sc2,OC43}_inserts_11_to_34.jsonl, made by extract.py from the native annotated TSVs
D=ROOT+'/intermediate/shuffles_regenerated/'   # compare with input/sequences/ (the files actually mapped)
os.makedirs(D+'seqs_to_map',exist_ok=True)
def dn(s): return collections.Counter(zip(s,s[1:]))
for virus,pre in (('SC2','sc2'),('OC43','OC43')):
    R=[json.loads(l) for l in open(SP+f'ext_{pre}_inserts_11_to_34.jsonl')]
    seqs=[(r['id'],r['seq'].upper()) for r in R]
    key=open(D+f'{pre}_dinuc_key.tsv','w'); key.write('index\treal_read_id\treal_seq\tlength\tshuffle1\tshuffle2\tshuffle3\n')
    shuf=[[],[],[]]; ident=[0,0,0]; bad=0
    for k in range(3):
        rng=random.Random(1000*k+7+(0 if virus=='SC2' else 500))
        for i,(rid,s) in enumerate(seqs):
            t=prep.dinuc_shuffle(s,rng)
            if dn(t)!=dn(s) or t[0]!=s[0] or t[-1]!=s[-1] or len(t)!=len(s): bad+=1
            ident[k]+=(t==s); shuf[k].append(t)
        with open(D+f'seqs_to_map/{pre}_dinuc{k+1}.fasta','w') as f:
            for i,t in enumerate(shuf[k]): f.write(f'>dinuc{k+1}_{i}\n{t}\n')
    for i,(rid,s) in enumerate(seqs): key.write(f'{i}\t{rid}\t{s}\t{len(s)}\t{shuf[0][i]}\t{shuf[1][i]}\t{shuf[2][i]}\n')
    key.close()
    L=collections.Counter(len(s) for _,s in seqs)
    print(virus,'inserts',len(seqs),'| replicate files written | shuffles failing dinucleotide/first/last/length check:',bad,'| identical to original per replicate:',ident, '(%.1f%%)'%(100*ident[0]/len(seqs)),'| lengths',min(L),'-',max(L))
    # composition check
    mono=lambda S: collections.Counter(''.join(S)); a=mono([s for _,s in seqs]); b=mono(shuf[0])
    print('   mononucleotide totals identical:',a==b,'| N-containing inserts:',sum(1 for _,s in seqs if 'N' in s))
