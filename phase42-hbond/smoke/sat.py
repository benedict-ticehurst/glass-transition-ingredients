import collections, sys
L=open(sys.argv[1]).read().split("\n")
i=[k for k,l in enumerate(L) if l.startswith("Atoms")][0]+2; typ={}
while L[i].strip():
    a=L[i].split(); typ[int(a[0])]=int(a[2]); i+=1
j=L.index("Bonds")+2; b2=[]
while j<len(L) and L[j].strip():
    a=L[j].split()
    if a[1]=="2": b2.append((int(a[2]),int(a[3])))
    j+=1
c=collections.Counter(x for b in b2 for x in b)
print(sys.argv[1],"site bonds",len(b2),"max/site",max([c[x] for x in c if typ[x]==3] or [0]),"max/bead",max([c[x] for x in c if typ[x]==1] or [0]),"types",collections.Counter(tuple(sorted((typ[a],typ[b]))) for a,b in b2))
