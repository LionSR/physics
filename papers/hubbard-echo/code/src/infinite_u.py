"""Exact checks on 3x3 (one vacancy at the centre): operator identities of the echo and the limit of infinite repulsion."""
import itertools, numpy as np, scipy.sparse as sp
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply
L=3; N=L*L; rng=np.random.default_rng(1)
xy=[(x,y) for x in range(L) for y in range(L)]; idx={s:i for i,s in enumerate(xy)}
sub=np.array([(-1)**(x+y) for x,y in xy])            # +1 on A
layers=[]
for d in (0,1):
    for p in (0,1):
        layers.append([(idx[(x,y)],idx[(x+(d==0),y+(d==1))]) for x,y in xy if (x,y)[d]%2==p and (x,y)[d]+1<L])
def basis(k):
    st=[sum(1<<i for i in c) for c in itertools.combinations(range(N),k)]
    return st,{s:i for i,s in enumerate(st)}
def hop(b,amp):                                       # -sum amp c+_i c_j + h.c.
    st,ix=b; M=np.zeros((len(st),)*2,complex)
    for (i,j),a in amp.items():
        for s in st:
            if s>>j&1 and not s>>i&1:
                r=s^(1<<i)^(1<<j); lo,hi=min(i,j),max(i,j)
                sg=(-1)**bin((s>>(lo+1))&((1<<(hi-lo-1))-1)).count("1")
                M[ix[r],ix[s]]+=-a*sg; M[ix[s],ix[r]]+=-np.conj(a)*sg
    return M
v=idx[(1,1)]                                          # vacancy on A
up0=[i for i in range(N) if sub[i]>0 and i!=v]; dn0=[i for i in range(N) if sub[i]<0]
bu,bd=basis(len(up0)),basis(len(dn0))
occ=lambda b:np.array([[s>>i&1 for i in range(N)] for s in b[0]])
nu,nd=occ(bu),occ(bd)
A,B=sub>0,sub<0
Nd=nu@nd.T
flA=nd[:,A].sum(1)[None]-nu[:,A]@nd[:,A].T; flB=nu[:,B].sum(1)[:,None]-nu[:,B]@nd[:,B].T
Nf=flA+flB
G=(-1.)**(nu[:,B].sum(1)[:,None]+nd[:,B].sum(1)[None])
print("(-1)^Nd = (-1)^Ndown (-1)^Nf G :",np.array_equal((-1.)**Nd,(-1.)**len(dn0)*(-1.)**Nf*G))
Ms=((nu@sub)[:,None]-(nd@sub)[None])/N
psi0=np.zeros(Nd.shape,complex); psi0[bu[1][sum(1<<i for i in up0)],bd[1][sum(1<<i for i in dn0)]]=1
def circuit(amp,dt,phi,m,psi):
    g=[(expm(-1j*dt/2*hop(bu,{b:amp[b] for b in l})),expm(-1j*dt/2*hop(bd,{b:amp[b] for b in l}))) for l in layers]
    ap=lambda x,q:q[0]@x@q[1].T
    P=np.exp(-1j*phi*Nd)
    def S(x):
        for q in g:x=ap(x,q)
        return x
    def Sd(x):
        for q in g[::-1]:x=ap(x,(q[0].conj().T,q[1].conj().T))
        return x
    def St(x):
        for q in g[::-1]:x=ap(x,q)
        return x
    a=psi.copy()
    for _ in range(m):a=St(P*S(a))
    R=(-1.)**Nf*np.exp(-1j*(phi-np.pi)*Nd); b=S(psi)*1
    b=R*b
    for _ in range(m-1): b=R*S(G*Sd(b))
    b=G*Sd(b)*(-1.)**(len(dn0)*m)
    return a,b,S(psi)
amp={b:np.exp(2j*np.pi*rng.random()) for l in layers for b in l}
for phi in (0.7,np.pi,3.6):
    a,b,_=circuit(amp,.4,phi,3,psi0); print("folding identity, random flux, phi=%.2f: %.1e"%(phi,abs(a-b).max()))
amp={b:1. for l in layers for b in l}
# split hopping by change of Nd / Nf
Hk=sp.kron(sp.csr_matrix(hop(bu,amp)),sp.eye(len(bd[0])))+sp.kron(sp.eye(len(bu[0])),sp.csr_matrix(hop(bd,amp)))
c=Hk.tocoo(); c.eliminate_zeros(); d1=Nd.ravel()[c.row]-Nd.ravel()[c.col]; d2=Nf.ravel()[c.row]-Nf.ravel()[c.col]
print("(|dNd|,|dNf|) of hops:",sorted(set(zip(abs(d1).tolist(),abs(d2).tolist()))))
k=d1==0; T0=sp.csr_matrix((c.data[k],(c.row[k],c.col[k])),shape=Hk.shape)
obs=lambda x:((abs(x)**2*Ms).sum(),(abs(x)**2*Nd).sum()/N,(abs(x)**2*((1-nu[:,v])[:,None]*(1-nd[:,v])[None])).sum())
import csv,sys
rows=[]
for t in np.arange(0,2.401,.1):
    r=expm_multiply(-1j*t*T0,psi0.ravel()).reshape(Nd.shape) if t else psi0; rows.append(("infinite_U","",round(t,3))+obs(r))
    r,_,_=circuit(amp,t/48,0,48,psi0); rows.append(("free",48,round(t,3))+obs(r))
for dt in (.4,.2):
    for m in range(1,round(2.4/dt)+1): rows.append(("phase_pi_dt%.1f"%dt,m,round(m*dt,3))+obs(circuit(amp,dt,np.pi,m,psi0)[0]))
with open(sys.argv[1],"w",newline="") as f:
    w=csv.writer(f,lineterminator="\n"); w.writerow("source,steps,Jt,Ms,doublon,vacancy_at_start".split(","))
    for r in rows: w.writerow(list(r[:3])+["%.6f"%x for x in r[3:]])
