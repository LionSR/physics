"""Complete site expansion in the folded frame: every set of at most K sites, all pulses kept on it."""
import sys,time;from lib import *
L,flux,t,u,K,shard,ns=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6]),int(sys.argv[7])
r=reference(L,L,flux,3,t,u,'fold');n=L*L;os.makedirs('fold6',exist_ok=True);tag=f'fold6/tmp_{os.getpid()}';dump(r,tag+'.prob')
C=np.fromiter(itertools.chain.from_iterable(itertools.combinations(range(n),K)),np.int32).reshape(-1,K)
idx=np.random.default_rng(0).permutation(len(C))[shard::ns];S=C[idx];tot=np.zeros(2*n+4);t0=time.time() if 'time' in globals() else 0
for b in range(0,len(S),20000):
    s=S[b:b+20000];dumpsets(np.concatenate([s+k*n for k in range(3)],1),tag+'.sets')
    o=subprocess.run([os.environ['KERN'],tag+'.prob',tag+'.sets',tag+'.out','0'],check=True,capture_output=True,text=True).stdout.strip();tot+=np.fromfile(tag+'.out').reshape(-1,2*n+4).sum(0)
np.savez(f'fold6/L{L}_f{flux}_t{t:g}_u{u:g}_K{K}_{shard}of{ns}.npz',tot=tot,count=len(S),empty=empty(r));print(sys.argv[1:],o,flush=True)
for q in ('.prob','.sets','.out'):os.remove(tag+q)
