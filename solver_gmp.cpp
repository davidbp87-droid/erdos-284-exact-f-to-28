#include <bits/stdc++.h>
using namespace std;
// Minimal GMP declarations (libgmp present, headers absent)
struct __mpz_struct{int _mp_alloc; int _mp_size; void* _mp_d;};
typedef __mpz_struct mpz_t[1];
extern "C"{
void __gmpz_init(mpz_t); void __gmpz_clear(mpz_t);
void __gmpz_set(mpz_t,const mpz_t); void __gmpz_set_si(mpz_t,long);
void __gmpz_add(mpz_t,const mpz_t,const mpz_t); void __gmpz_sub(mpz_t,const mpz_t,const mpz_t);
void __gmpz_mul(mpz_t,const mpz_t,const mpz_t); void __gmpz_mul_si(mpz_t,const mpz_t,long);
void __gmpz_tdiv_q(mpz_t,const mpz_t,const mpz_t); void __gmpz_tdiv_r(mpz_t,const mpz_t,const mpz_t);
void __gmpz_gcd(mpz_t,const mpz_t,const mpz_t); void __gmpz_divexact(mpz_t,const mpz_t,const mpz_t);
int __gmpz_cmp(const mpz_t,const mpz_t); int __gmpz_cmp_si(const mpz_t,long);
long __gmpz_get_si(const mpz_t); int __gmpz_fits_slong_p(const mpz_t); double __gmpz_get_d(const mpz_t);
char* __gmpz_get_str(char*,int,const mpz_t);
}
struct Big{
  mpz_t v; Big(){__gmpz_init(v);} Big(long x){__gmpz_init(v);__gmpz_set_si(v,x);}
  Big(const Big&o){__gmpz_init(v);__gmpz_set(v,o.v);}
  Big(Big&&o){__gmpz_init(v);__gmpz_set(v,o.v);}
  Big&operator=(const Big&o){__gmpz_set(v,o.v);return *this;}
  ~Big(){__gmpz_clear(v);}
};
Big operator+(const Big&a,const Big&b){Big r;__gmpz_add(r.v,a.v,b.v);return r;}
Big operator-(const Big&a,const Big&b){Big r;__gmpz_sub(r.v,a.v,b.v);return r;}
Big operator*(const Big&a,const Big&b){Big r;__gmpz_mul(r.v,a.v,b.v);return r;}
Big operator*(const Big&a,long b){Big r;__gmpz_mul_si(r.v,a.v,b);return r;}
Big tdiv(const Big&a,const Big&b){Big r;__gmpz_tdiv_q(r.v,a.v,b.v);return r;}
Big tmod(const Big&a,const Big&b){Big r;__gmpz_tdiv_r(r.v,a.v,b.v);return r;}
int cmp(const Big&a,const Big&b){return __gmpz_cmp(a.v,b.v);}
int cmp_si(const Big&a,long b){return __gmpz_cmp_si(a.v,b);}
string tostr(const Big&a){ char* s=__gmpz_get_str(nullptr,10,a.v); string r=s; free(s); return r; }
struct Frac{ Big n,d; Frac(long n_=0,long d_=1):n(n_),d(d_){} Frac(Big n_,Big d_):n(n_),d(d_){ Big g; __gmpz_gcd(g.v,n.v,d.v); if(cmp_si(g,1)>0){ Big nn,dd; __gmpz_divexact(nn.v,n.v,g.v); __gmpz_divexact(dd.v,d.v,g.v); n=nn; d=dd; } } };
long long nodes=0; long long LIMIT=2000000000LL; mt19937_64 rng(12345); double PEN=0.5;
vector<string> cur,sol;
bool dfs(Frac rem,int left,long long start){
  if(++nodes>LIMIT) throw runtime_error("limit");
  if(left==1){ if(cmp_si(rem.n,1)==0 && cmp_si(rem.d,start)>=0){ sol=cur; sol.push_back(tostr(rem.d)); return true;} return false; }
  if(left==2){
    Big loB=tdiv(rem.d,rem.n); loB=loB+Big(1);
    long long lo = __gmpz_fits_slong_p(loB.v)? max<long long>(start,__gmpz_get_si(loB.v)) : start;
    if(!__gmpz_fits_slong_p(loB.v)) return false; // x astronomically large: not in our regime, flag via nodes? 
    Big hiB=tdiv(rem.d*2,rem.n);
    if(!__gmpz_fits_slong_p(hiB.v)) throw runtime_error("left2 hi overflow");
    long long hi=__gmpz_get_si(hiB.v);
    for(long long x=lo;x<=hi;++x){
      Big den=rem.n*x-rem.d; if(cmp_si(den,0)<=0) continue;
      Big num=rem.d*x;
      if(cmp_si(tmod(num,den),0)==0){ Big y=tdiv(num,den); if(cmp_si(y,x)>0){ sol=cur; sol.push_back(to_string(x)); sol.push_back(tostr(y)); return true; } }
    }
    return false;
  }
  Big loB=tdiv(rem.d,rem.n); long long lo=max<long long>(start,__gmpz_get_si(loB.v)+1);
  Big hiB=tdiv(rem.d*left,rem.n); long long hi=__gmpz_get_si(hiB.v);
  double remd=__gmpz_get_d(rem.n.v)/__gmpz_get_d(rem.d.v);
  vector<long long> cand;
  for(long long d=lo;d<=hi;++d){
    double maxsum=1.0/d+log((double)(d+left-1)/d);
    if(maxsum<remd-1e-12) break;
    cand.push_back(d);
  }
  if(PEN>=0){
    vector<pair<double,long long>> keyed;
    uniform_real_distribution<double> unif(0,1);
    for(auto d:cand) keyed.push_back({unif(rng)+PEN*(d-lo),d});
    sort(keyed.begin(),keyed.end());
    cand.clear(); for(auto&p:keyed)cand.push_back(p.second);
  }
  for(long long d:cand){
    Frac nr(rem.n*d-rem.d, rem.d*d);
    cur.push_back(to_string(d));
    if(dfs(nr,left-1,d+1)) return true;
    cur.pop_back();
  }
  return false;
}
int main(int argc,char**argv){
  int k=atoi(argv[1]); int m=atoi(argv[2]); string mode=argv[3];
  if(mode=="exh"){ PEN=-1; LIMIT=atoll(argv[4]); nodes=0;cur.clear();sol.clear();
    auto t0=chrono::steady_clock::now(); bool ok=false; string err;
    try{ ok=dfs(Frac(1,1),k,m); }catch(exception&e){err=e.what();}
    double t=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    printf("%s nodes=%lld t=%.2f %s",err.size()?"LIMIT":(ok?"YES":"NO"),nodes,t,err.c_str());
    if(ok){printf(" sol:"); for(auto&x:sol)printf(" %s",x.c_str());}
    printf("\n"); return 0;
  }
  int restarts=atoi(argv[4]); LIMIT=atoll(argv[5]); PEN=atof(argv[6]); rng.seed(atoll(argv[7]));
  long long tot=0;
  for(int r=0;r<restarts;++r){
    nodes=0;cur.clear();sol.clear(); bool ok=false; string err;
    try{ ok=dfs(Frac(1,1),k,m); }catch(exception&e){err=e.what();}
    tot+=nodes;
    if(ok){ printf("YES restart=%d nodes=%lld sol:",r,tot); for(auto&x:sol)printf(" %s",x.c_str()); printf("\n"); return 0; }
    if(!err.size()){ printf("NO nodes=%lld\n",tot); return 0; }
  }
  printf("UNKNOWN nodes=%lld\n",tot); return 0;
}
