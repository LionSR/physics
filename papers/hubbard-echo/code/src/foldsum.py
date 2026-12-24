import sys,glob,re,math,numpy as np
from collections import defaultdict
d=defaultdict(dict);E={}
for f in glob.glob('fold6/*.npz'):
    L,fl,t,u,K,s,ns=re.search(r'L(\d+)_f(\d)_t([\d.]+)_u([\d.]+)_K(\d+)_(\d+)of(\d+)',f).groups();z=np.load(f);k=(int(L),int(fl),float(u),float(t));E[k]=z['empty'];d[k].setdefault(int(K),[]).append((z['tot'],int(z['count'])))
for k in sorted(d):
    n=k[0]**2;T=[E[k]]
    for K in range(1,9):
        if K not in d[k] or sum(c for _,c in d[k][K])!=math.comb(n,K): break
        T.append(sum(a for a,_ in d[k][K]))
    out=[];
    for K in range(len(T)):
        inc=sum((-1)**(K-b)*math.comb(n-b,K-b)*T[b] for b in range(K+1));out.append(inc+(out[-1] if out else 0))
    print(k,'Ms',' '.join('%.5f'%(o[0]/n) for o in out),'| S',' '.join('%.5f'%((o[0]/n)**2+o[1]/n**2) for o in out[2:]))
