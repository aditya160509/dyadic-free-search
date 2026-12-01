// Degree-sequence search, using grouped counts of equivalent future vertices.
// --labeled disables symmetry reduction. DFS detects a new dyadic cycle.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
using namespace std;
int n,p,rem[64]; uint64_t adj[64]; unsigned long long cnt=0; bool labeled;
bool path(int u,int v,int l,uint64_t seen){if(!l)return u==v;if(u==v)return false; uint64_t m=adj[u]&~seen;while(m){int w=__builtin_ctzll(m);m&=m-1;if(path(w,v,l-1,seen|(1ull<<w)))return true;}return false;}
int LIM=1<<30;
bool legal(int u,int v){for(int l=3;l<n&&l<LIM;l=2*l+1)if(path(u,v,l,1ull<<u))return false;return true;}
void dfs();
void choose(int u,const vector<vector<int>>&g,int i,int k){if(!k){dfs();return;}if(i==(int)g.size())return;int left=0;for(int j=i;j<(int)g.size();j++)left+=g[j].size();if(left<k)return;choose(u,g,i+1,k);vector<int> added;for(int v:g[i]){if((int)added.size()==k||!legal(u,v))break;adj[u]|=1ull<<v;adj[v]|=1ull<<u;rem[u]--;rem[v]--;added.push_back(v);choose(u,g,i+1,k-added.size());}for(int v:added){adj[u]^=1ull<<v;adj[v]^=1ull<<u;rem[u]++;rem[v]++;}}
void dfs(){int u=0;while(u<n&&!rem[u])u++;if(u==n){cnt++;for(int i=0;i<n;i++)printf("%llu%c",(unsigned long long)adj[i],i==n-1?'\n':' ');return;}int avail=0;for(int v=u+1;v<n;v++)if(rem[v])avail++;if(avail<rem[u])return;for(int v=u+1;v<n;v++)if(rem[v]>avail)return;vector<vector<int>> groups;for(int v=u+1;v<n;v++)if(rem[v]){bool found=false;if(!labeled&&v>=p)for(auto &g:groups)if(g[0]>=p&&adj[g[0]]==adj[v]&&rem[g[0]]==rem[v]){g.push_back(v);found=true;break;}if(!found)groups.push_back({v});}choose(u,groups,0,rem[u]);}
int main(int argc,char**argv){if(argc<3)return 2;n=atoi(argv[1]);p=atoi(argv[2]);labeled=argc>3; if(getenv("LIM"))LIM=atoi(getenv("LIM"));if(n>62||n<p||p<0||p>4)return 2;for(int i=0;i<n;i++)rem[i]=i<p?2:3;dfs();fprintf(stderr,"n=%d p=%d leaves=%llu\n",n,p,cnt);}
