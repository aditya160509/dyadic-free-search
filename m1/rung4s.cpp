// Delta-scored adversary: minimise W2*(#dyadic 2-rung) + (#dyadic 4-rung) over rung permutations pi of two n-cycles.
#include <vector>
#include <algorithm>
#include <numeric>
#include <random>
#include <cstdio>
#include <cstdlib>
#include <ctime>
using namespace std;
int n; vector<int> pi;
static inline bool dy(int L){return L>=4 && (L&(L-1))==0;}
vector<int> pre; int S=0; // prefix count of switch sites on top rail positions [0,x)
static inline int sites(int x,int y){return pre[y]-pre[x];} // sites in [x,y), x<=y
static inline bool dyw(int L,int k){for(int t=0;t<=k;t++)if(dy(L+t))return true;return false;}
static inline int quad(int i,int j,int k,int l){ // i<j<k<l top positions (rung ids = top positions)
  int r[4]={i,j,k,l};
  int tl[2]={(r[1]-r[0])+(r[3]-r[2]),(r[2]-r[1])+(n-r[3]+r[0])}; int tk[2]={sites(r[0],r[1])+sites(r[2],r[3]), sites(r[1],r[2])+(S-sites(0,r[3]))+sites(0,r[0])}; int tp[2]={1,3};
  int idx[4]={0,1,2,3}; sort(idx,idx+4,[&](int x,int y){return pi[r[x]]<pi[r[y]];});
  int p[4]; for(int t=0;t<4;t++)p[t]=pi[r[idx[t]]];
  int bl[2]={(p[1]-p[0])+(p[3]-p[2]),(p[2]-p[1])+(n-p[3]+p[0])};
  auto partner0=[&](int a,int b,int c,int d){return a==0?b:b==0?a:c==0?d:c;};
  int bp[2]={partner0(idx[0],idx[1],idx[2],idx[3]),partner0(idx[1],idx[2],idx[3],idx[0])};
  int c=0; for(int s=0;s<2;s++)for(int q=0;q<2;q++) if(tp[s]!=bp[q]&&dyw(4+tl[s]+bl[q],tk[s]))c++; return c;}
static inline int pair2(int i,int j){int d=abs(j-i),e=abs(pi[i]-pi[j]),c=0;int k1=sites(min(i,j),max(i,j));int ks[2]={k1,S-k1};int us[2]={d,n-d};for(int x=0;x<2;x++)for(int v:{e,n-e})if(dyw(2+us[x]+v,ks[x]))c++;return c;}
#include "quadall.h"
long long W2;
long long involving(int a,int b){ // all 2- and 4-sets containing a or b
  long long s=0; vector<int> o; for(int x=0;x<n;x++) if(x!=a&&x!=b) o.push_back(x);
  for(int x=0;x<n;x++){ if(x!=a) s+=W2*pair2(min(a,x),max(a,x)); if(x!=b&&x!=a) s+=W2*pair2(min(b,x),max(b,x)); }
  int m=o.size();
  auto q4=[&](int w,int x,int y,int z){int v[4]={w,x,y,z};sort(v,v+4);return quad(v[0],v[1],v[2],v[3]);};
  for(int i=0;i<m;i++)for(int j=i+1;j<m;j++){ s+=q4(a,b,o[i],o[j]);
    for(int k=j+1;k<m;k++){ s+=q4(a,o[i],o[j],o[k]); s+=q4(b,o[i],o[j],o[k]); } }
  return s;}
long long total(long long &c2,long long &c4){c2=c4=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){c2+=pair2(i,j);
  for(int k=j+1;k<n;k++)for(int l=k+1;l<n;l++)c4+=quad(i,j,k,l);} return W2*c2+c4;}
int main(int argc,char**argv){ n=atoi(argv[1]); long long iters=atoll(argv[2]); unsigned seed=atoi(argv[3]); W2=atoll(argv[4]);
 mt19937 R(seed); S=getenv("SITES")?atoi(getenv("SITES")):0; {vector<int> mark(n,0); for(int t=0;t<S;t++) mark[(long long)t*n/S]=1; pre.assign(n+1,0); for(int x=0;x<n;x++) pre[x+1]=pre[x]+mark[x];} S=pre[n]; fprintf(stderr,"sites=%d\n",S); pi.resize(n); iota(pi.begin(),pi.end(),0); shuffle(pi.begin(),pi.end(),R);
 if(getenv("INIT")){ // CRT-like start: pi(i)=a*i mod n with a*a==1 mod n, a!=+-1 (falls back to any unit a)
  int a=0; for(int c=2;c<n-1&&!a;c++) if(1LL*c*c%n==1) a=c; for(int c=2;c<n-1&&!a;c++) if(std::gcd(c,n)==1) a=c;
  for(int i=0;i<n;i++) pi[i]=(int)(1LL*a*i%n); fprintf(stderr,"init a=%d\n",a); }
 long long c2,c4; long long s=total(c2,c4);
 time_t T0=time(0); double TL=getenv("TL")?atof(getenv("TL")):100;
 for(long long it=0;it<iters && s>0 && difftime(time(0),T0)<TL;it++){ int a=R()%n,b=R()%n; if(a==b)continue;
   long long before=involving(a,b); swap(pi[a],pi[b]); long long after=involving(a,b);
   if(after<=before) s+=after-before; else swap(pi[a],pi[b]); }
 total(c2,c4); long long ca=0; for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++)for(int l=k+1;l<n;l++)ca+=quadall(i,j,k,l);
 printf("n=%d seed=%u W2=%lld -> dyadic 2-rung=%lld 4-rung=%lld of %lld 4-rung cycles (%.2f per 4-set)\n",n,seed,W2,c2,c4,ca,ca/(n*(n-1.)*(n-2)*(n-3)/24));
 if(c4==0||getenv("PRINT")){printf("pi:");for(int x:pi)printf(" %d",x);printf("\n");}
}
