// Exact label randomization in PHR4. Statistics are computed on the 9 of 36 highest-rated marks.
#include <cstdint>
#include <algorithm>
#include <cmath>
#include <limits>
#ifdef _WIN32
#define EXPORT extern "C" __declspec(dllexport)
#else
#define EXPORT extern "C"
#endif
constexpr int N=36,K=9;
struct Enumerator {
  const double* d;
  const double* ref;
  int pick[K];
  uint64_t n,counts[5];
  double sums[5];
  void visit(int h,int start) {
    if (h<K) {
      for (int i=start;i<=N-K+h;i++) { pick[h]=i;visit(h+1,i+1); }
      return;
    }
    double nn[K],pairs[3]={0.,0.,0.};
    std::fill(nn,nn+K,std::numeric_limits<double>::infinity());
    for (int i=0;i<K;i++) {
      const double* row=d+pick[i]*N;
      for (int j=i+1;j<K;j++) {
        double s=row[pick[j]];
        nn[i]=std::min(nn[i],s);nn[j]=std::min(nn[j],s);
        pairs[0]+=s<=.25; pairs[1]+=s<=1.; pairs[2]+=s<=5.;
      }
    }
    double sum=0.;
    for (int i=0;i<K;i++) sum+=nn[i];
    std::sort(nn,nn+K);
    double stat[5]={-sum/K,-nn[K/2],pairs[0],pairs[1],pairs[2]};
    for(int j=0;j<5;j++){sums[j]+=stat[j];counts[j]+=stat[j]>=ref[j]-1.e-8;}
    n++;
  }
};
EXPORT void enumeration(const double* d,const double* ref,double* out) {
  Enumerator a={};
  a.d=d;a.ref=ref;
  a.visit(0,0);
  out[0]=double(a.n);
  for (int i=0;i<5;i++){out[1+i]=double(a.counts[i]);out[6+i]=a.sums[i]/a.n;}
}
