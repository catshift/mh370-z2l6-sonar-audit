// Bilinear elevation profiles at fixed metric intervals in a locally scaled Mercator grid.
// Return vertical offset (m) at receiver above bottom needed to see a seabed point.
#include <algorithm>
#include <cmath>
#include <limits>
#ifdef _WIN32
#define EXPOSE extern "C" __declspec(dllexport)
#else
#define EXPOSE extern "C"
#endif
static inline double z(const float* q, int w,double y,double x){
    int i=int(y),j=int(x);
    double v=y-i,u=x-j;
    auto a=q+w*i+j;
    return ((1-u)*a[0]+u*a[1])*(1-v)+((1-u)*a[w]+u*a[w+1])*v;
}
EXPOSE void rays(int nr,int nc,int w,int na,int ns,int nd,const float* q,const double* x,const double* y,
        const double* dx,const double* dy,const int* steps,float* res){
    // The caller guarantees an adequate buffer on each side.
    #pragma omp parallel for schedule(static) num_threads(8)
    for(int i=0;i<nr;i++)for(int j=0;j<nc;j++){
        double a=y[i],b=x[j];
        double start=z(q,w,a,b);
        for(int k=0;k<na;k++){
            double u=dx[i*na+k],v=dy[i*na+k];
            int target=0;
            double maxrise=-1e30;
            bool valid=std::isfinite(start);
            for(int t=1;t<=ns;t++){
                double dz=z(q,w,a+t*v,b+t*u)-start;
                if(!std::isfinite(dz))valid=false;
                if(t==steps[target]){
                    res[((target*na+k)*nr+i)*nc+j]=valid ? float(t*maxrise-dz) : std::numeric_limits<float>::quiet_NaN();
                    if(++target==nd)break;
                }
                maxrise=std::max(maxrise,dz/t);
            }
        }
    }
}
