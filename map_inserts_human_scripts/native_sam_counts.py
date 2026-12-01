import sys,json,collections
c=collections.Counter(); unm=set()
for line in open(sys.argv[1]):
    if line[0]=='@': continue
    p=line.split('\t',3)
    if int(p[1])&4: unm.add(p[0])
    else: c[p[0]]+=1
json.dump({'lines':dict(c),'unmapped':list(unm)},open(sys.argv[2],'w')); print(sys.argv[1],len(c),'mapped reads;',len(unm),'unmapped')
