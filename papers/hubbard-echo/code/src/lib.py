import sys,struct,subprocess,os,itertools,math
import numpy as np
import protocol
def bonds_circuit(x,y,flux,m,t,u):
    occ,eta,_=protocol.initial(x,y);n=x*y
    H=protocol.half(x,y,flux,m,t)   # forward half sweep
    return n,occ.reshape(2,n),eta.astype(float),H,H.T.copy(),u*t/m
def reference(x,y,flux,m,t,u,kind,rounds=1):
    n,occ,eta,A,Bk,phi=bonds_circuit(x,y,flux,m,t,u)
    F=np.array([np.eye(n,dtype=complex)]*2);h=[];mean=[]
    for _ in range(m):
        F=A@F
        d=np.array([(abs(F[s])**2)@occ[s] for s in (0,1)])
        if kind=='neel': d=np.array([(eta<0),(eta>0)]).astype(float)
        if kind=='fold': d=np.array([(eta<0),(eta>0)])*(np.pi/phi)+(phi-np.pi)/(2*phi) # D frame, uniform phase immaterial
        mean.append(d);h.append(F.conj().transpose(0,2,1).copy());F=Bk@(np.exp(-1j*phi*d[::-1])[:,:,None]*F)
    return dict(n=n,m=m,phi=phi,occ=occ,eta=eta,mean=np.array(mean),h=np.array(h),F=F)
def tail_problem(r,t,A,Bk):
    """circuit cut just before pulse t: t pulses, read out after the next forward sweep"""
    F=np.array([r['h'][t,s].conj().T for s in (0,1)])
    q=dict(r);q.update(m=t,h=r['h'][:t],mean=r['mean'][:t],F=F);return q
def scf_reference(x,y,flux,m,t,u,K,run,start='tdhf'):
    """fields from the correlated densities of the same expansion, one pulse at a time"""
    n,occ,eta,A,Bk,phi=bonds_circuit(x,y,flux,m,t,u);mean=[]
    def build(mean):
        F=np.array([np.eye(n,dtype=complex)]*2);h=[];ms=[]
        for k in range(m):
            F=A@F;d=mean[k] if k<len(mean) else np.array([(abs(F[s])**2)@occ[s] for s in (0,1)])
            ms.append(d);h.append(F.conj().transpose(0,2,1).copy());F=Bk@(np.exp(-1j*phi*d[::-1])[:,:,None]*F)
        return dict(n=n,m=m,phi=phi,occ=occ,eta=eta,mean=np.array(ms),h=np.array(h),F=F)
    for k in range(m):
        r=build(mean)
        if k==0: mean.append(r['mean'][0]);continue
        e=run(tail_problem(r,k,A,Bk),min(K,n*k));mean.append(np.clip(e[-1][3:3+2*n].reshape(2,n),0,1))
    return build(mean)
def dump(r,f):
    with open(f,'wb') as o:
        o.write(struct.pack('iid',r['n'],r['m'],r['phi']))
        for k in ('occ','eta','mean'): o.write(np.ascontiguousarray(r[k],dtype=float).tobytes())
        o.write(np.ascontiguousarray(r['h'],dtype=complex).tobytes());o.write(np.ascontiguousarray(r['F'],dtype=complex).tobytes())
def dumpsets(S,f):
    S=np.asarray(S,dtype=np.int32)
    with open(f,'wb') as o:o.write(struct.pack('ii',S.shape[1],len(S)));o.write(S.tobytes())
def empty(r):
    n=r['n'];o=np.zeros(2*n+4);M=0;v=0
    for s in (0,1):
        G=(r['F'][s]*r['occ'][s])@r['F'][s].conj().T;x=np.diag(G).real;sg=(1 if s else -1)*r['eta'];o[3+s*n:3+s*n+n]=x;M+=sg@x;v+=x.sum()-sg@abs(G)**2@sg
    o[0]=M;o[1]=v;o[2]=o[3:3+n]@o[3+n:3+2*n];return o
def expand(vals,n):
    """vals[k]: array over all C(n,k) sets; returns cumulative estimates."""
    T=[v.sum(0) for v in vals];out=[]
    for k in range(len(T)):
        inc=sum((-1)**(k-b)*math.comb(n-b,k-b)*T[b] for b in range(k+1));out.append(inc+(out[-1] if out else 0))
    return np.array(out)

def site_events(S,n,m): return [[t*n+i for t in range(m) for i in A] for A in S]

def run_events(r,K,tag,dbl='0',verbose=False):
    n,N=r['n'],r['n']*r['m'];dump(r,tag+'.prob');T=[empty(r)[None]]
    for k in range(1,K+1):
        C=np.fromiter(itertools.chain.from_iterable(itertools.combinations(range(N),k)),np.int32).reshape(-1,k);dumpsets(C,tag+'.sets')
        o=subprocess.run([os.environ.get('KERN','./kern'),tag+'.prob',tag+'.sets',tag+'.out',dbl],check=True,capture_output=True,text=True).stdout.strip()
        T.append(np.fromfile(tag+'.out').reshape(-1,2*n+4));e=expand(T,N)
        if verbose: print(o);print(' k',k,'Ms %.6f S %.6f'%(e[-1,0]/n,(e[-1,0]/n)**2+e[-1,1]/n**2),flush=True)
    for q in ('.prob','.sets','.out'):os.remove(tag+q)
    return e
