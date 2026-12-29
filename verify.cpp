// Distinguishing normalized character values of S_n.
// g++ -O3 -std=c++20 -march=native verify.cpp -o verify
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
constexpr int MAX=72;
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
 int test(vector<int> shape,bool save=true){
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

#ifdef NDEBUG
#error Assertions are needed for verification
#endif
int main(int argc,char** argv){
 int lo=argc>1?atoi(argv[1]):0,hi=argc>2?atoi(argv[2]):MAX;
 assert(0<=lo && lo<=hi && hi<=MAX);
 for(int j=0;j<=MAX;j++)part[0][j]=1;
 for(int i=1;i<=MAX;i++)for(int j=1;j<=MAX;j++)
   part[i][j]=part[i][j-1]+(i>=j?part[i-j][j]:0);
 for(int n=lo;n<=hi;++n){
  Tester T(n);
  ifstream in("classes.txt");assert(in);
  string s;int nc=0;
  while(getline(in,s)){
   istringstream l(s);
   int h,a,gain,left;
   l>>h;assert(l);if(h!=n)continue;
   vector<int> c;
   while(l>>a && a>1)c.push_back(a);
   l>>gain>>left;assert(l&&a==0&&gain>0);
   assert(T.test(c)==gain && T.rem==left);
   ++nc;
  }
  assert(T.rem==0);
  cout<<n<<" partitions "<<T.N<<" classes "<<nc<<" PASS"<<endl;
 }
}
