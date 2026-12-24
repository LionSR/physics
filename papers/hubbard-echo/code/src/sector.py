"""Independent fixed-(Ndown,Nup) propagation. No single-particle frame or projection."""
import numpy as np
from itertools import combinations

def basis(n,r):
    a=np.array([sum(1<<int(i) for i in sub) for sub in combinations(range(n),r)])
    x=(a[:,None]>>np.arange(n))&1
    return a, x.astype(float), {int(v):i for i,v in enumerate(a)}

def solve(c, support=None, signed=True, history=False):
    n=c.n
    a,x,loc=zip(*(basis(n,r) for r in c.filling))
    psi=np.zeros(tuple(map(len,a)),complex)
    for occ,amp in c.inputs():
        psi[tuple(idx[int(o@(1<<np.arange(n)))] for idx,o in zip(loc,occ))]=amp
    if support is None:
        phase=np.exp(-1j*c.phi*(x[0]@x[1].T))
    else:
        # Original physical particle basis: retained sites get the physical kick
        # and a spin phase, others the staggered reference only.
        active=np.zeros(n,bool); active[list(support)]=True
        d=np.where(active,1j*np.exp(.5j*c.phi),c.eta)
        u=np.where(active,-1j*np.exp(.5j*c.phi),c.eta)
        phase=np.exp(-1j*c.phi*(x[0][:,active]@x[1][:,active].T))
        phase*=np.outer((d**x[0]).prod(1),(u**x[1]).prod(1))
    moves={}
    def step(p,layers):
        for s,ls in enumerate(layers):
            for i,j,z,t in ls:
                if (s,i,j) not in moves:
                    ii=np.where((x[s][:,i]==1)&(x[s][:,j]==0))[0]
                    jj=np.array([loc[s][int(v)^(1<<i)^(1<<j)] for v in a[s][ii]],int)
                    sig=(-1.)**x[s][ii,min(i,j)+1:max(i,j)].sum(1) if signed else np.ones(len(ii))
                    moves[s,i,j]=(ii,jj,sig[:,None])
                ii,jj,sig=moves[s,i,j]
                left,right=p[ii],p[jj]
                w=np.sin(t)*z*sig
                p[ii]=np.cos(t)*left+w*right
                p[jj]=np.cos(t)*right-w.conj()*left
            p=np.ascontiguousarray(p.T)
        return p
    values=[]
    for k,(A,B) in enumerate(c.layers):
        psi=step(psi,A)
        psi*=phase
        psi=step(psi,B)
        if history or k==len(c.layers)-1:
            prob=abs(psi)**2
            assert abs(prob.sum()-1)<2e-11
            d,u=x
            cross=d.T@prob@u
            values.append(np.block([[d.T@(prob.sum(1)[:,None]*d),cross],[cross.T,u.T@(prob.sum(0)[:,None]*u)]]))
    return np.array(values) if history else values[-1]
