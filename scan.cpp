// Distinguishing normalized character values of S_n.
// g++ -O3 -std=c++20 -march=native scan.cpp -o scan
#include <array>
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <sstream>
#include <numeric>
using namespace std;
using U=uint64_t;
using B=__uint128_t;
constexpr int MAX=86;
constexpr U M=(U(1)<<61)-1;
inline U red(U a){return a>=M?a-M:a;}
inline U mul(U a,U b){B p=B(a)*b;return red((U(p)&M)+U(p>>61));}
U inv(U x){U y=1;assert(x);for(U k=M-2;k;k>>=1,x=mul(x,x))if(k&1)y=mul(y,x);return y;}
inline int pc(B v){return popcount(U(v))+popcount(U(v>>64));}
inline int tz(B v){return U(v)?countr_zero(U(v)):64+countr_zero(U(v>>64));}
inline U mix(U v){v^=v>>30;v*=0xbf58476d1ce4e5b9ULL;v^=v>>27;v*=0x94d049bb133111ebULL;return v^(v>>31);}
int part[MAX+1][MAX+1];
struct Level{
 vector<B> bits;
 vector<int> index;
 vector<U> dim;
 size_t mask;
 void rec(int n,int m,B b){
  if(!n){bits.push_back(b);return;}
  for(int a=1;a<=min(n,m);++a) rec(n-a,a,(b<<1)|(B(1)<<a));
 }
 void init(int n){
  int N=part[n][n];bits.reserve(N);rec(n,n,0);
  assert(int(bits.size())==N);
  mask=bit_ceil(size_t(N+N/2+1))-1;
  index.assign(mask+1,-1);dim.resize(N);
  for(int i=0;i<N;i++){
   B b=bits[i];size_t h=mix(U(b)^mix(U(b>>64)))&mask;
   while(index[h]!=-1){assert(bits[index[h]]!=b);h=(h+1)&mask;}index[h]=i;
  }
 }
 inline int locate(B b)const{
  size_t h=mix(U(b)^mix(U(b>>64)))&mask;
  for(;;h=(h+1)&mask){int i=index[h];assert(i>=0);if(bits[i]==b)return i;}
 }
};
Level L[MAX+1];
// Move a bead left by k to a vacancy and delete initial occupied positions.
// A jump over h occupied positions contributes sign (-1)^h.
inline U mn(B b,int k,const Level& lower,const vector<U>& ch){
 B moves=(b>>k)&~b;
 U sum=0;
 while(moves){
  B d=moves&-moves;moves^=d;
  B c=d<<k;B after=b^d^c;after>>=tz(~after);
  U w=ch[lower.locate(after)];
  bool negative=pc(b&(c-d))&1;
  sum=red(sum+(negative?M-w:w));
 }
 return sum;
}
void ensure_level(int n){
 if(!L[n].bits.empty())return;
 if(n)ensure_level(n-1);
 auto& l=L[n]; l.init(n);
 U s=0;
 for(int i=0;i<int(l.bits.size());++i){
  U u=n?mn(l.bits[i],1,L[n-1],L[n-1].dim):1;
  assert(u);l.dim[i]=u;s=red(s+mul(u,u));
 }
 U f=1;for(int i=2;i<=n;i++)f=mul(f,i);assert(s==f);
}
void display(B b,ostream& o){
 int h=pc(b);vector<int>a;
 while(b){a.push_back(tz(b));b=(b&(b-1))>>1;}
 assert(int(a.size())==h);reverse(a.begin(),a.end());for(int i:a)o<<i<<',';
}
struct Tester{
 int n,N,rem;
 vector<U> coeff,ids;
 vector<uint8_t> unfound;
 vector<int> keys;
 vector<U> norm;
 size_t mask;
 int zeros=0;
 Tester(int n):n(n){
  ensure_level(n);N=L[n].bits.size();rem=N;
  mask=bit_ceil(size_t(N+N/2+1))-1;
  keys.resize(mask+1);norm.resize(N);unfound.assign(N,1);coeff.resize(N);ids.resize(N);
  U total=1;
  for(int i=0;i<N;++i){coeff[i]=total;total=mul(total,L[n].dim[i]);}
  total=inv(total);
  for(int i=N-1;i>=0;--i){coeff[i]=mul(coeff[i],total);total=mul(total,L[n].dim[i]);}
  assert(total==1);
 }
 int test(vector<int> shape,bool save=false){
  int k=accumulate(shape.begin(),shape.end(),0); if(k>n)return 0;
  sort(shape.rbegin(),shape.rend());
  vector<int> multiplicity(n+1,0);
  U expected=1;
  for(int t:shape){assert(t>1 && t<=n);expected=mul(expected,t*++multiplicity[t]);}
  for(int i=1;i<=n-k;i++)expected=mul(expected,i);
  int u=n-k;
  vector<U> ch,temp;
  const vector<U>* prev=&L[u].dim;
  while(shape.size()>1){
   int a=shape.back();shape.pop_back();
   temp.resize(L[u+a].bits.size());
   for(size_t i=0;i<temp.size();++i)temp[i]=mn(L[u+a].bits[i],a,L[u],*prev);
   ch.swap(temp);prev=&ch;u+=a;
  }
  fill(keys.begin(),keys.end(),-1);
  U sum=0;int a=shape.empty()?0:shape[0];
  for(int i=0;i<N;i++){
   U z=a?mn(L[n].bits[i],a,L[u],*prev):L[n].dim[i];
   sum=red(sum+mul(z,z));
   U w=norm[i]=mul(z,coeff[i]);
   size_t h=mix(w)&mask;
   while(keys[h]!=-1 && norm[keys[h]>>1]!=w)h=(h+1)&mask;
   if(keys[h]==-1)keys[h]=2*i;else keys[h]|=1;
   ids[i]=h;
  }
  assert(sum==expected);
  int count=0;
  for(int i=0;i<N;i++)if(unfound[i]&&keys[ids[i]]==2*i){
   ++count;if(save){unfound[i]=0;--rem;}
  }
  return count;
 }
};
vector<vector<int>> candidates(int n){
 vector<vector<int>> C;
 if(n<2)C.push_back({});
 C.insert(C.end(),{{10,7},{12,5},{8,9},{6,3},{14,11},{4,7},{2,9},{2,2,3},{8,6},{4,4},{3,5},{6,5},{2,3},{8,7},{4,5},{3,3},{7,7},{8,4,3},{5,7},{2,2},{4,2},{10,4},{3,3,5},{6,6},{4,4,3},{2,5},{6,7},{10,9},{4,3},{3},{5},{7},{2},{4},{6},{8},{2,2,2,3},{2,3,5},{12,7},{10,5},{14,7},{10,11},{8,5},{2,3,3},{4,3,3},{6,9},{16,7},{18,9},{8,11},{6,11},{4,11},{12,9},{14,9},{16,11},{10,3},{8,3},{14,3},{12,3},{10,6},{2,2,7},{2,2,9},{4,4,5},{8,8},{4,2,5},{6,4,3},{3,3,7},{10,10},{2,2,2,2}});
 for(int i:{10,14,8,12,6,16,4,18,2,20,22,24,26,28,30})
  for(int j:{7,5,9,3,11,13,15,17,19,21,23,25,27,29,31})
   if(i+j<=n)C.push_back({i,j});
 for(int i=2;i<=n;i+=2)C.push_back({i});
 for(int i=3;i<=n;i+=2)C.push_back({i});
 for(int i=2;i*i<=4*n;i+=2)
  for(int j=3;j*j<=5*n;j+=2)
   for(int r=2;r<=8;r++)if(i+j*r<=n){
    vector<int> c(r,j);c.push_back(i);C.push_back(c);
   }
 return C;
}
int main(int argc,char** argv){
 for(int j=0;j<=MAX;j++)part[0][j]=1;
 for(int i=1;i<=MAX;i++)for(int j=1;j<=MAX;j++)part[i][j]=part[i][j-1]+(i>=j?part[i-j][j]:0);
 int lo=atoi(argv[1]),hi=atoi(argv[2]);assert(lo>=0&&hi<=MAX);
 for(int n=lo;n<=hi;++n){
  Tester T(n);vector<vector<int>> C=candidates(n);int count=0;
  if(argc>=4){
   C.clear();ifstream in(argv[3]);string s;
   while(getline(in,s)){istringstream l(s);int a; l>>a;if(a!=n)continue;
    vector<int> c;while(l>>a && a>1)c.push_back(a);C.push_back(c);}
  }
  for(auto c:C){
   if(!T.rem)break;
   if(accumulate(c.begin(),c.end(),0)>n) continue;
   ++count;
   int gain=T.test(c,true);
   if(gain){
    cout<<n;for(int a:c)cout<<' '<<a;cout<<" 0 "<<gain<<' '<<T.rem<<endl;
   }
  }
  cerr<<n<<" partitions "<<T.N<<" remaining "<<T.rem<<" tested "<<count<<endl;
  if(T.rem){
   for(int i=0,c=0;i<T.N &&c<15;i++)if(T.unfound[i]){display(L[n].bits[i],cerr);cerr<<' ';c++;}
   cerr<<endl;
  }
 }
}
