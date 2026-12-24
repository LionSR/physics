"""Checks of the statements used in the paper: bipartite gauge, Q^2=1, orbital count, V trivial on Neel, V-1 table."""
from lib import *
for L in(4,6):
    for f in(0,1):
        for t in(.4,1.2):
            n,occ,eta,H,Bk,phi=bonds_circuit(L,L,f,3,t,8.);A=eta>0
            S=np.diag(np.where(A,1,1j)+0j)
            best=min((abs((s@H@s.conj().T).imag).max(),i) for i,s in enumerate((S,S.conj())));s=(S,S.conj())[best[1]];O=(s@H@s.conj().T).real;D=np.diag(eta)
            back=s@Bk@s.conj().T;Q=O@D@O.T;rk=[]
            for K in(3,6):
                I=np.random.default_rng(1).choice(n,K,False);X=np.concatenate([O[I],(Q@O)[I],(Q@Q@O)[I],(Q@Q@Q@O)[I]]);rk.append((K,np.linalg.matrix_rank(X,1e-9)))
            print(L,f,t,'imag %.0e'%best[0],'orth %.0e'%abs(O@O.T-np.eye(n)).max(),'backward=D O^T D %.0e'%abs(back-D@O.T@D).max(),'Q^2=1 %.0e'%abs(Q@Q-np.eye(n)).max(),'QO=OD %.0e'%abs(Q@O-O@D).max(),'rank',rk)
phi=3.2;d=phi-np.pi
for D in(1,-1):print('sublattice',D,{(a,b):np.round(D*(D**(a+b))*np.exp(1j*phi*a*b-.5j*d*(a+b)),3) for a in(0,1) for b in(0,1)})
