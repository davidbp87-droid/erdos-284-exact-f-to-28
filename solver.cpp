#include <bits/stdc++.h>
using namespace std;
typedef unsigned __int128 i128;
struct __mpz_struct{int _mp_alloc; int _mp_size; void* _mp_d;};
typedef __mpz_struct mpz_t[1];
extern "C"{ void __gmpz_init(mpz_t); void __gmpz_clear(mpz_t); void __gmpz_import(mpz_t,size_t,int,size_t,int,size_t,const void*); int __gmpz_invert(mpz_t,const mpz_t,const mpz_t); void* __gmpz_export(void*,size_t*,int,size_t,int,size_t,const mpz_t); }
static i128 invmod128(i128 a,i128 mod){
  mpz_t ma,mm,mi; __gmpz_init(ma);__gmpz_init(mm);__gmpz_init(mi);
  unsigned long long ab[2]={(unsigned long long)a,(unsigned long long)(a>>64)};
  unsigned long long mb[2]={(unsigned long long)mod,(unsigned long long)(mod>>64)};
  __gmpz_import(ma,2,-1,8,0,0,ab); __gmpz_import(mm,2,-1,8,0,0,mb);
  int ok=__gmpz_invert(mi,ma,mm);
  i128 r=0; if(ok){ unsigned long long ob[2]={0,0}; size_t cnt=0; __gmpz_export(ob,&cnt,-1,8,0,0,mi); r=((i128)ob[1]<<64)|ob[0]; }
  __gmpz_clear(ma);__gmpz_clear(mm);__gmpz_clear(mi); return r;
}

i128 igcd(i128 a,i128 b){ while(b){i128 r=a%b;a=b;b=r;} return a; }
string tostr(i128 x){ if(x==0)return "0"; string s; while(x){int d=int(x%10);s.push_back('0'+d);x/=10;} reverse(s.begin(),s.end()); return s; }

typedef unsigned __int128 u128;
u128 mulmod(u128 a,u128 b,u128 mod){ u128 r=0; a%=mod; while(b){ if(b&1){ r+=a; if(r>=mod)r-=mod; } a<<=1; if(a>=mod)a-=mod; b>>=1; } return r; }
u128 powmod(u128 a,u128 e,u128 mod){ u128 r=1%mod; while(e){ if(e&1)r=mulmod(r,a,mod); a=mulmod(a,a,mod); e>>=1;} return r; }
bool isPrime128(u128 n){
  if(n<2)return false;
  for(u128 p:{2,3,5,7,11,13,17,19,23,29,31,37}){ if(n==p)return true; if(n%p==0)return false; }
  u128 d=n-1; int s=0; while((d&1)==0){d>>=1;++s;}
  // deterministic for <2^128: known set of bases
  for(u128 a:{2,3,5,7,11,13,17,19,23,29,31,37}){
    u128 x=powmod(a,d,n); if(x==1||x==n-1)continue; bool comp=true;
    for(int r=1;r<s;++r){ x=mulmod(x,x,n); if(x==n-1){comp=false;break;} }
    if(comp)return false;
  }
  return true;
}
u128 ugcd(u128 a,u128 b){ while(b){u128 r=a%b;a=b;b=r;} return a; }
mt19937_64 prng(88172645463325252ULL);
u128 pollard(u128 n){
  if(n%2==0)return 2; if(n%3==0)return 3;
  u128 c=(u128)(prng()%(unsigned long long)1000000)+1;
  u128 x=(u128)(prng()%(unsigned long long)1000000);
  u128 y=x; u128 d=1;
  auto f=[&](u128 v){ return (mulmod(v,v,n)+c)%n; };
  while(d==1){ x=f(x); y=f(f(y)); d=ugcd(x>y?x-y:y-x,n); }
  if(d==n) return pollard(n);
  return d;
}
void factorRec(u128 n,map<u128,int>&mp){
  if(n==1)return; if(isPrime128(n)){mp[n]++;return;}
  u128 d=pollard(n); factorRec(d,mp); factorRec(n/d,mp);
}
long long nodes=0; long long LIMIT=4000000000LL; mt19937_64 rng(1); double PEN=-1;
vector<string> cur,sol;
const i128 DLIM = (i128)1<<120;
bool dfs(i128 n,i128 d,int left,long long start){
  if(++nodes>LIMIT) throw runtime_error("limit");
  if(left==1){ if(n==1 && d>=start){sol=cur;sol.push_back(tostr(d));return true;} return false; }
  if(left==2){
    long long lo=max(start,(long long)(d/n)+1);
    i128 hiB=(2*d)/n; if(hiB> (i128)4000000000LL) throw runtime_error("overflow-divs");
    long long hi=(long long)hiB;
    if(hi-lo>20000){
      // divisor method for large range: (a x-b)(a y-b)=b^2
      i128 a=n,b=d; vector<pair<i128,int>> fac; i128 tmp=b;
      static vector<int> primes=[](){vector<int>ps; vector<bool>is(1001,true); for(int i=2;i<=1000;++i) if(is[i]){ps.push_back(i); for(int j=i*i;j<=1000;j+=i)is[j]=false;} return ps;}();
      for(int p:primes){ if(tmp==1)break; if(tmp%p==0){int e=0;while(tmp%p==0){tmp/=p;++e;} fac.push_back({(i128)p,e});} }
      bool fallback=false;
      if(tmp>1){ map<u128,int> mp; factorRec((u128)tmp,mp); for(auto&kv:mp) fac.push_back({(i128)kv.first,kv.second}); }
      if(!fallback){
        // estimate divisor count of b^2
        long double est=1; for(auto&pe:fac) est*= (2*pe.second+1);
        if(est<=500000){
          vector<i128> divs={1};
          for(auto&pe:fac){ vector<i128> nd; i128 pw=1;
            for(int e=0;e<=2*pe.second;++e){ for(auto dv:divs){ i128 v=dv*pw; if(v<b) nd.push_back(v); } pw*=pe.first; }
            divs.swap(nd); }
          for(i128 t:divs){ if((b+t)%a!=0)continue; i128 x=(b+t)/a; if(x<start)continue; i128 den=a*x-b; i128 y=(b*x)/den; if(y>x){sol=cur;sol.push_back(tostr(x));sol.push_back(tostr(y));return true;} }
          return false;
        }
        // meet in the middle over prime factors
        vector<pair<i128,int>> f1,f2; long double e1=1,e2=1;
        for(auto&pe:fac){ if(e1<=e2){f1.push_back(pe);e1*=2*pe.second+1;}else{f2.push_back(pe);e2*=2*pe.second+1;} }
        auto gen=[&](vector<pair<i128,int>>&ff){
          vector<i128> divs={1};
          for(auto&pe:ff){ vector<i128> nd; i128 pw=1;
            for(int e=0;e<=2*pe.second;++e){ for(auto dv:divs){ __uint128_t v=(__uint128_t)dv*pw; if(v<b) nd.push_back((i128)v); } if(pw>b/pe.first) break; pw*=pe.first; }
            divs.swap(nd); }
          return divs;
        };
        if(PEN>=0) throw runtime_error("overflow-divs");
        if(e1>500000||e2>500000) throw runtime_error("overflow-divs");
        vector<i128> d1=gen(f1), d2=gen(f2);
        struct H{ size_t operator()(const i128&x)const{ return (size_t)(x^(x>>64)); } };
        unordered_map<i128,vector<i128>,H> bymod;
        for(i128 t2:d2) bymod[t2%a].push_back(t2);
        // need t1*t2 = -b (mod a), t1*t2<b
        for(i128 t1:d1){
          if(t1>=b) continue;
          i128 g=igcd(t1%a,a);
          i128 rhs=(a-b%a)%a;
          if(rhs%g!=0) continue;
          i128 am=a/g;
          i128 inv = (am==1)?0:invmod128((t1/g)%am,am);
          i128 r0 = mulmod(rhs/g,inv,am);
          for(i128 j=0;j<g;++j){
            i128 res=r0+j*am;
            auto it=bymod.find(res); if(it==bymod.end()) continue;
            for(i128 t2:it->second){
              if(t2>=b/t1) continue;
              i128 t=t1*t2;
              if((b+t)%a!=0) continue;
              i128 x=(b+t)/a; if(x<start)continue; i128 den=a*x-b; i128 y=(b*x)/den;
              if(y>x){sol=cur;sol.push_back(tostr(x));sol.push_back(tostr(y));return true;}
            }
          }
        }
        return false;
      }
      throw runtime_error("overflow-divs");
    }
    for(long long x=lo;x<=hi;++x){
      i128 den=n*x-d; if(den<=0) continue;
      i128 num=d*x;
      if(num%den==0){ i128 y=num/den; if(y>x){sol=cur;sol.push_back(to_string(x));sol.push_back(tostr(y));return true;} }
    }
    return false;
  }
  long long lo=max(start,(long long)(d/n)+1);
  long long hi=(long long)(((i128)left*d)/n);
  double remd=(double)n/(double)d;
  vector<long long> cand;
  for(long long dd=lo;dd<=hi;++dd){
    double maxsum=1.0/dd+log((double)(dd+left-1)/dd);
    if(maxsum<remd-1e-12) break;
    cand.push_back(dd);
  }
  if(PEN>=0){
    vector<pair<double,long long>> keyed; uniform_real_distribution<double> unif(0,1);
    for(auto dd:cand) keyed.push_back({unif(rng)+PEN*(dd-lo),dd});
    sort(keyed.begin(),keyed.end()); cand.clear(); for(auto&p:keyed)cand.push_back(p.second);
  }
  for(long long dd:cand){
    if(d>DLIM/dd) throw runtime_error("overflow-divs");
    i128 nn=n*dd-d, nd=d*dd; i128 g=igcd(nn,nd); nn/=g; nd/=g;
    cur.push_back(to_string(dd));
    if(dfs(nn,nd,left-1,dd+1)) return true;
    cur.pop_back();
  }
  return false;
}
int main(int argc,char**argv){
  int k=atoi(argv[1]); int m=atoi(argv[2]); string mode=argv[3];
  if(mode=="exh"){ PEN=-1; LIMIT=atoll(argv[4]); nodes=0;
    auto t0=chrono::steady_clock::now(); bool ok=false; string err;
    try{ ok=dfs(1,1,k,m); }catch(exception&e){err=e.what();}
    double t=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    printf("%s nodes=%lld t=%.2f %s",err.size()?"LIMIT":(ok?"YES":"NO"),nodes,t,err.c_str());
    if(ok){printf(" sol:"); for(auto&x:sol)printf(" %s",x.c_str());}
    printf("\n"); return 0;
  }
  int restarts=atoi(argv[4]); LIMIT=atoll(argv[5]); PEN=atof(argv[6]); rng.seed(atoll(argv[7]));
  long long tot=0;
  for(int r=0;r<restarts;++r){
    nodes=0;cur.clear();sol.clear(); bool ok=false; string err;
    try{ ok=dfs(1,1,k,m); }catch(exception&e){err=e.what();}
    tot+=nodes;
    if(ok){ printf("YES restart=%d nodes=%lld sol:",r,tot); for(auto&x:sol)printf(" %s",x.c_str()); printf("\n"); return 0; }
    if(!err.size()){ printf("NO nodes=%lld\n",tot); return 0; }
    
  }
  printf("UNKNOWN nodes=%lld\n",tot); return 0;
}
