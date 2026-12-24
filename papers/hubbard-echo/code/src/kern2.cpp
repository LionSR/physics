// Exact auxiliary circuits with interactions kept on a site set A; the rest follows a Gaussian reference.
#include <complex>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <algorithm>
#include <map>
#include <mutex>
#include <memory>
#include <chrono>
#include <omp.h>
using namespace std; typedef complex<double> cd; typedef vector<cd> V;
#ifndef REAL
#define REAL double
#endif
typedef REAL R; typedef complex<R> cr;
struct Mat{int r=0,c=0;V a;Mat(){}Mat(int r,int c):r(r),c(c),a(r*(size_t)c){}cd&operator()(int i,int j){return a[i*(size_t)c+j];}cd operator()(int i,int j)const{return a[i*(size_t)c+j];}};
static Mat dag(const Mat&x){Mat y(x.c,x.r);for(int i=0;i<x.r;i++)for(int j=0;j<x.c;j++)y(j,i)=conj(x(i,j));return y;}
static Mat mul(const Mat&x,const Mat&y){Mat z(x.r,y.c);for(int i=0;i<x.r;i++)for(int k=0;k<x.c;k++){cd t=x(i,k);if(t!=0.)for(int j=0;j<y.c;j++)z(i,j)+=t*y(k,j);}return z;}
// pivoted Gram-Schmidt on columns, appended to an existing orthonormal set q
static void gs(vector<V>&q,vector<V> w,double tol,int maxadd=1<<30){
  int n=w.empty()?0:w[0].size();
  auto proj=[&](V&x){for(auto&u:q){cd s=0;for(int i=0;i<n;i++)s+=conj(u[i])*x[i];for(int i=0;i<n;i++)x[i]-=s*u[i];}};
  for(auto&x:w)proj(x);
  while(maxadd-->0){int b=-1;double bn=0;for(int k=0;k<(int)w.size();k++){double s=0;for(auto z:w[k])s+=norm(z);if(s>bn)bn=s,b=k;}
    if(b<0||bn<tol*tol)break;V x=w[b];double s=sqrt(bn);for(auto&z:x)z/=s;proj(x);s=0;for(auto z:x)s+=norm(z);s=sqrt(s);for(auto&z:x)z/=s;q.push_back(x);
    for(auto&y:w){cd t=0;for(int i=0;i<n;i++)t+=conj(x[i])*y[i];for(int i=0;i<n;i++)y[i]-=t*x[i];}}}
struct Sec{int d,r,D;vector<unsigned>s;vector<int>loc;vector<vector<pair<int,int>>>adj;
  Sec(int d,int r):d(d),r(r),loc(1u<<d,-1){for(unsigned x=0;x<(1u<<d);x++)if(__builtin_popcount(x)==r){loc[x]=s.size();s.push_back(x);}D=s.size();
    adj.resize(max(d-1,0));for(int i=0;i+1<d;i++)for(int k=0;k<D;k++)if((s[k]>>i&1)&&!(s[k]>>(i+1)&1))adj[i].push_back({k,loc[s[k]^(3u<<i)]});}};
static map<pair<int,int>,shared_ptr<Sec>>cache;static mutex mu;
static Sec&sec(int d,int r){lock_guard<mutex>g(mu);auto&p=cache[{d,r}];if(!p)p=make_shared<Sec>(d,r);return*p;}
typedef vector<cr> S;
struct G{int i;double c;cd s;};
static void rotate(S&p,Sec&a,int nc,const vector<G>&g){
  int B=max(16,min(nc,(int)(400000/(a.D*sizeof(cr))+1)));
  for(int b=0;b<nc;b+=B){int e=min(nc,b+B),L=2*(e-b);
    for(auto&z:g){R c=z.c,sr=z.s.real(),si=z.s.imag();
      for(auto&w:a.adj[z.i]){R*__restrict x=(R*)&p[w.first*(size_t)nc+b];R*__restrict y=(R*)&p[w.second*(size_t)nc+b];
        #pragma omp simd
        for(int q=0;q<L;q+=2){R xr=x[q],xi=x[q+1],yr=y[q],yi=y[q+1];x[q]=c*xr+sr*yr-si*yi;x[q+1]=c*xi+sr*yi+si*yr;y[q]=c*yr-sr*xr-si*xi;y[q+1]=c*yi-sr*xi+si*xr;}}}}
}
static S transpose(const S&p,int r,int c){S q(p.size());const int B=32;for(int i=0;i<r;i+=B)for(int j=0;j<c;j+=B)for(int a=i;a<min(r,i+B);a++)for(int b=j;b<min(c,j+B);b++)q[b*(size_t)r+a]=p[a*(size_t)c+b];return q;}
// out += sum m_ab t+_a t_b acting on rows
static S onebody(const S&p,Sec&a,int nc,const Mat&m){S q(p.size());for(int k=0;k<a.D;k++)for(int b=0;b<a.d;b++)if(a.s[k]>>b&1){unsigned z=a.s[k]^(1u<<b);int sg=__builtin_popcount(a.s[k]&((1u<<b)-1));
   for(int c=0;c<a.d;c++)if(!(z>>c&1)){cd v=m(c,b)*(((sg+__builtin_popcount(z&((1u<<c)-1)))&1)?-1.:1.);if(abs(v)<1e-14)continue;R vr=v.real(),vi=v.imag();const R*x=(const R*)&p[k*(size_t)nc];R*y=(R*)&q[a.loc[z|(1u<<c)]*(size_t)nc];
     #pragma omp simd
     for(int l=0;l<2*nc;l+=2){y[l]+=vr*x[l]-vi*x[l+1];y[l+1]+=vr*x[l+1]+vi*x[l];}}}return q;}
static cd dot(const S&x,const S&y){double a=0,b=0;const R*u=(const R*)x.data(),*v=(const R*)y.data();
  #pragma omp simd reduction(+:a,b)
  for(size_t i=0;i<2*x.size();i+=2){a+=(double)u[i]*v[i]+(double)u[i+1]*v[i+1];b+=(double)u[i]*v[i+1]-(double)u[i+1]*v[i];}return{a,b};}
// row density matrix rho_kl = sum_c conj(p_kc) p_lc -> one-body gamma_ab=<t+_a t_b>
static Mat rdm(const S&p,Sec&a,int nc){Mat g(a.d,a.d);for(int k=0;k<a.D;k++)for(int b=0;b<a.d;b++)if(a.s[k]>>b&1){unsigned z=a.s[k]^(1u<<b);int sg=__builtin_popcount(a.s[k]&((1u<<b)-1));
  for(int c=b;c<a.d;c++)if(!(z>>c&1)){int l=a.loc[z|(1u<<c)];double x=0,y=0;const R*u=(const R*)&p[l*(size_t)nc],*v=(const R*)&p[k*(size_t)nc];
    #pragma omp simd reduction(+:x,y)
    for(int q=0;q<2*nc;q+=2){x+=(double)u[q]*v[q]+(double)u[q+1]*v[q+1];y+=(double)u[q]*v[q+1]-(double)u[q+1]*v[q];}
    g(c,b)+=cd(x,y)*(((sg+__builtin_popcount(z&((1u<<c)-1)))&1)?-1.:1.);}}
  for(int b=0;b<a.d;b++)for(int c=b+1;c<a.d;c++)g(b,c)=conj(g(c,b));return g;}
struct Prob{int n,m;double phi;vector<double>occ,eta,mean;vector<Mat>h,F;} P;
static double TOL=1e-9;
struct Spin{int d,r;vector<vector<G>>U;Mat W,C;};
typedef vector<vector<int>> Ev;static Spin prep(int s,const Ev&E){int n=P.n,m=P.m;vector<V>o,v,q;vector<V>wo,wv;
  for(int t=0;t<m;t++)for(int i:E[t]){V x(n),y(n);for(int k=0;k<n;k++)(P.occ[s*n+k]>.5?x:y)[k]=P.h[2*t+s](k,i);wo.push_back(x);wv.push_back(y);}
  gs(o,wo,TOL);gs(v,wv,TOL);Spin z;z.r=o.size();q=o;for(auto&x:v)q.push_back(x);z.d=q.size();int d=z.d;
  Mat Td(d,n);for(int a=0;a<d;a++)for(int k=0;k<n;k++)Td(a,k)=conj(q[a][k]);
  Mat Bd(d,d);for(int a=0;a<d;a++)Bd(a,a)=1; // Bd = B^dagger, rows are current basis vectors
  for(int t=0;t<m;t++){const auto&A=E[t];int K=A.size();vector<G>g;if(K){Mat b(d,K);for(int k=0;k<K;k++)for(int a=0;a<d;a++)for(int l=0;l<n;l++)b(a,k)+=Td(a,l)*P.h[2*t+s](l,A[k]);
      Mat x=mul(Bd,b);
      for(int j=0;j<K;j++)for(int i=d-1;i>j;i--){cd u=x(i-1,j),v=x(i,j);if(abs(v)<1e-15)continue;double nn=sqrt(norm(u)+norm(v)),au=abs(u);cd ph=au>1e-100?u/au:cd(1); /* |u|^2 underflows below 1e-154, u/|u| is then not a phase */ double c=au/nn;cd sn=ph*conj(v)/nn;
        for(int k=0;k<K;k++){cd p=x(i-1,k),q=x(i,k);x(i-1,k)=c*p+sn*q;x(i,k)=-conj(sn)*p+c*q;}
        for(int k=0;k<d;k++){cd p=Bd(i-1,k),q=Bd(i,k);Bd(i-1,k)=c*p+sn*q;Bd(i,k)=-conj(sn)*p+c*q;}g.push_back({i-1,c,sn});}}
    z.U.push_back(g);}
  Mat prev=dag(Bd);
  z.W=mul(mul(P.F[s],dag(Td)),prev);
  Mat c(n,n);for(int i=0;i<n;i++){if(P.occ[s*n+i]>.5)c(i,i)+=1;for(int j=0;j<n;j++)for(int a=0;a<z.r;a++)c(i,j)-=q[a][i]*conj(q[a][j]);}
  Mat X=mul(mul(P.F[s],c),dag(P.F[s]));z.C=Mat(n,n);for(int i=0;i<n;i++)for(int j=0;j<n;j++)z.C(i,j)=X(j,i); // <a+_i a_j>
  return z;}
static double wickN(const Mat&G,const vector<double>&s){double a=0,b=0;int n=G.r;for(int i=0;i<n;i++){a+=s[i]*G(i,i).real();for(int j=0;j<n;j++)b+=s[i]*s[j]*norm(G(i,j));}return a*a-b;}
// out: M, Var(M), D total, n[2N], cost dims
static void run(const vector<int>&ev,double*out,bool dbl){int n=P.n;Ev E(P.m);for(int e:ev)E[e/n].push_back(e%n);Spin z[2]={prep(0,E),prep(1,E)};Sec&a=sec(z[0].d,z[0].r),&b=sec(z[1].d,z[1].r);
  S p(a.D*(size_t)b.D);p[a.loc[(1u<<z[0].r)-1]*(size_t)b.D+b.loc[(1u<<z[1].r)-1]]=1;
  for(int t=0;t<P.m;t++){const auto&A=E[t];int K=A.size();if(!K)continue;unsigned mask=(1u<<K)-1;rotate(p,a,b.D,z[0].U[t]);p=transpose(p,a.D,b.D);rotate(p,b,a.D,z[1].U[t]);p=transpose(p,b.D,a.D);
    vector<cd>pd(1<<K,1),pu(1<<K,1);for(unsigned x=0;x<=mask;x++)for(int l=0;l<K;l++)if(x>>l&1){pd[x]*=polar(1.,P.phi*P.mean[(2*t+1)*n+A[l]]);pu[x]*=polar(1.,P.phi*P.mean[2*t*n+A[l]]);}
    vector<cd>ov(K+1);for(int k=0;k<=K;k++)ov[k]=polar(1.,-P.phi*k);
    vector<cr>tb(1<<K);vector<unsigned>ml(b.D);for(int j=0;j<b.D;j++)ml[j]=b.s[j]&mask;
    for(int i=0;i<a.D;i++){unsigned x=a.s[i]&mask;for(unsigned y=0;y<=mask;y++)tb[y]=cr(pd[x]*pu[y]*ov[__builtin_popcount(x&y)]);cr*w=&p[i*(size_t)b.D];for(int j=0;j<b.D;j++)w[j]=cr(w[j].real()*tb[ml[j]].real()-w[j].imag()*tb[ml[j]].imag(),w[j].real()*tb[ml[j]].imag()+w[j].imag()*tb[ml[j]].real());}}
  S pt=transpose(p,a.D,b.D);double M=0,X2=0,meanA[2],coreA[2];S act[2];
  for(int s=0;s<2;s++){Sec&q=s?b:a;const S&w=s?pt:p;int nc=s?a.D:b.D;const Mat&W=z[s].W;Mat g=rdm(w,q,nc);
    Mat Wc(n,q.d);for(int i=0;i<n;i++)for(int k=0;k<q.d;k++)Wc(i,k)=conj(W(i,k));Mat Gc=mul(mul(Wc,g),dag(Wc));Mat Gt=Gc;for(size_t i=0;i<Gt.a.size();i++)Gt.a[i]+=z[s].C.a[i];
    vector<double>sg(n);for(int i=0;i<n;i++)sg[i]=(s?1:-1)*P.eta[i];
    Mat sW=W;for(int i=0;i<n;i++)for(int k=0;k<q.d;k++)sW(i,k)*=sg[i];Mat mm=mul(dag(W),sW);
    double tr=0;meanA[s]=coreA[s]=0;for(int i=0;i<n;i++){out[3+s*n+i]=Gt(i,i).real();M+=sg[i]*Gt(i,i).real();tr+=Gt(i,i).real();meanA[s]+=sg[i]*Gc(i,i).real();coreA[s]+=sg[i]*z[s].C(i,i).real();}
    act[s]=onebody(w,q,nc,mm);Mat m2=mul(mm,mm);double sq=0;for(int i=0;i<q.d;i++)for(int j=0;j<q.d;j++)sq+=(m2(i,j)*g(i,j)).real();
    X2+=dot(act[s],act[s]).real()-sq-wickN(Gc,sg)+wickN(Gt,sg)+tr;}
  act[1]=transpose(act[1],b.D,a.D);X2+=2*(dot(act[0],act[1]).real()+coreA[1]*meanA[0]+coreA[0]*meanA[1]+coreA[0]*coreA[1]);
  out[0]=M;out[1]=X2-M*M;out[2]=0;double nr=dot(p,p).real();if(fabs(nr-1)>(sizeof(R)==8?1e-9:1e-4)){fprintf(stderr,"norm %g\n",nr);exit(4);}
  if(dbl){double D=0;for(int i=0;i<n;i++){double cdn=z[0].C(i,i).real(),cup=z[1].C(i,i).real();double nd=out[3+i]-cdn,nu=out[3+n+i]-cup,j=0;
      if(a.r&&b.r){Sec&a1=sec(a.d,a.r-1),&b1=sec(b.d,b.r-1);S q(a1.D*(size_t)b.D);
      for(int k=0;k<a.D;k++)for(int c=0;c<a.d;c++)if(a.s[k]>>c&1){cd v=z[0].W(i,c)*((__builtin_popcount(a.s[k]&((1u<<c)-1))&1)?-1.:1.);R vr=v.real(),vi=v.imag();const R*x=(const R*)&p[k*(size_t)b.D];R*y=(R*)&q[a1.loc[a.s[k]^(1u<<c)]*(size_t)b.D];
        #pragma omp simd
        for(int l=0;l<2*b.D;l+=2){y[l]+=vr*x[l]-vi*x[l+1];y[l+1]+=vr*x[l+1]+vi*x[l];}}
      q=transpose(q,a1.D,b.D);S e(b1.D*(size_t)a1.D);
      for(int k=0;k<b.D;k++)for(int c=0;c<b.d;c++)if(b.s[k]>>c&1){cd v=z[1].W(i,c)*((__builtin_popcount(b.s[k]&((1u<<c)-1))&1)?-1.:1.);R vr=v.real(),vi=v.imag();const R*x=(const R*)&q[k*(size_t)a1.D];R*y=(R*)&e[b1.loc[b.s[k]^(1u<<c)]*(size_t)a1.D];
        #pragma omp simd
        for(int l=0;l<2*a1.D;l+=2){y[l]+=vr*x[l]-vi*x[l+1];y[l+1]+=vr*x[l+1]+vi*x[l];}}
      j=dot(e,e).real();}
      D+=j+cdn*nu+cup*nd+cdn*cup;}out[2]=D;}
  out[3+2*n]=a.D*(double)b.D;}
int main(int c,char**v){ // kern problem.bin sets.bin(int32 K, count, sites...) out.bin dbl
  FILE*f=fopen(v[1],"rb");int hd[2];if(fread(hd,4,2,f)!=2)return 1;P.n=hd[0];P.m=hd[1];int n=P.n;auto rd=[&](void*x,size_t b){if(fread(x,1,b,f)!=b)exit(1);};rd(&P.phi,8);
  P.occ.resize(2*n);P.eta.resize(n);P.mean.resize(2*n*P.m);rd(P.occ.data(),16*n);rd(P.eta.data(),8*n);rd(P.mean.data(),16*n*P.m);
  P.h.assign(2*P.m,Mat(n,n));for(auto&x:P.h)rd(x.a.data(),16*(size_t)n*n);P.F.assign(2,Mat(n,n));for(auto&x:P.F)rd(x.a.data(),16*(size_t)n*n);fclose(f);
  if(getenv("DIRTOL"))TOL=atof(getenv("DIRTOL"));
  f=fopen(v[2],"rb");int K,cnt;rd(&K,4);rd(&cnt,4);vector<int>st((size_t)K*cnt);rd(st.data(),4*st.size());fclose(f);int w=2*n+4;vector<double>o((size_t)w*cnt);bool dbl=atoi(v[4]);
  auto t0=chrono::steady_clock::now();
  #pragma omp parallel for schedule(dynamic,1)
  for(int i=0;i<cnt;i++)run(vector<int>(st.begin()+(size_t)i*K,st.begin()+(size_t)(i+1)*K),&o[(size_t)i*w],dbl);
  double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
  f=fopen(v[3],"wb");fwrite(o.data(),8,o.size(),f);fclose(f);printf("K=%d sets=%d wall=%.2f core-s/set=%.4f\n",K,cnt,el,el*omp_get_max_threads()/cnt);}
