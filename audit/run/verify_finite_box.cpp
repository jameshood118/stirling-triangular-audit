// Independent enumeration of a box, using left pairs in hash buckets,
// unlike the original right-pair implementation.
#include <cassert>
#include <fstream>
#include <iostream>
#include <vector>
#include <array>
#include <set>
#include <numeric>
#include <algorithm>
using namespace std;
using Vec=array<int,4>;
struct Table{ int p,N; Vec b; vector<int> T; vector<char> yes; };
int mod(long long n,int N){int r=n%N;return r<0?r+N:r;}
int dot(const Vec &a,const Vec&b,int N){long long n=0;for(int i=0;i<4;++i)n+=(long long)a[i]*b[i];return mod(n,N);}
int main(int argc,char**argv){
 assert(argc==3);ifstream in(argv[1]);int r=stoi(argv[2]);assert(r>=4&&r<=500);
 int n;in>>n;assert(n==13);vector<Table>T(n);
 for(auto &t:T){int npts,chk;in>>t.p>>t.N;for(auto &b:t.b)in>>b;in>>npts>>chk;t.yes.assign(t.N,0);long long sum=0;
  for(int j=0;j<npts;++j){int a;in>>a;assert(a>=0&&a<t.N&&!t.yes[a]);t.T.push_back(a);t.yes[a]=1;sum+=a;}assert(sum%t.N==chk);}
 assert(in.good());
 set<Vec> observed;
 // Use a different direction of join, and reordered remaining primes.
 auto &v=T[0];vector<vector<pair<int,int>>> left(v.N);
 for(int a=-r;a<=r;++a)for(int b=-r;b<=r;++b)
  left[mod((long long)v.b[0]*a+(long long)v.b[1]*b,v.N)].push_back({a,b});
 long long first=0;
 for(int c=-r;c<=r;++c)for(int d=-r;d<=r;++d){
  int u=mod((long long)v.b[2]*c+(long long)v.b[3]*d,v.N);
  for(int t:v.T)for(auto [a,b]:left[mod(t-u,v.N)]){
   ++first;Vec w={a,b,c,d};bool ok=true;
   // Same constraints, but stronger condition first then reverse rest.
   if(!T[1].yes[dot(w,T[1].b,T[1].N)])continue;
   for(int j=n-1;j>=2;--j)if(!T[j].yes[dot(w,T[j].b,T[j].N)]){ok=false;break;}
   if(ok)assert(observed.insert(w).second);
  }
 }
 cout<<"box radius "<<r<<"; total "<<(long long)(2*r+1)*(2*r+1)*(2*r+1)*(2*r+1)<<"; first-prime hits "<<first<<"\n";
 for(auto &w:observed){for(int a:w)cout<<a<<" ";cout<<"\n";}
 cout<<"survivors "<<observed.size()<<"\n";assert(observed.size()==22);
}
