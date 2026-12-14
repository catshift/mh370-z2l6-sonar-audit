// Side view, 12.5 m spacing, 600:50:1000 m horizontal distances, target 0/2/5/10 m above the bed.
#include <cmath>
#include <algorithm>
#include <cstdint>
#ifdef _WIN32
#define EXPOSE extern "C" __declspec(dllexport)
#else
#define EXPOSE extern "C"
#endif
static inline double value(const float* z, int w,double y,double x){
    int j=int(y),i=int(x);
    double v=y-j,u=x-i;
    auto a=z+w*j+i;
    return (a[0]*(1-u)+a[1]*u)*(1-v)+(a[w]*(1-u)+a[w+1]*u)*v;
}
inline uint8_t level(double h){return uint8_t((h>100.)+(h>125.)+(h>150.)+(h>200.));}
EXPOSE void inspect(int nr,int nc,int w,const float* z,const double* x,const double* y,const double* dx,const double* dy,uint8_t* res){
    const double target[4]={0.,2.,5.,10.};
    #pragma omp parallel for num_threads(8) schedule(static)
    for(int j=0;j<nr;j++)for(int i=0;i<nc;i++){
        double x0=x[i],y0=y[j],z0=value(z,w,y0,x0);
        for(int side=0;side<2;side++){
            double e=dx[j]*(side?-1.:1.),n=dy[j]*(side?-1.:1.);
            bool good=std::isfinite(z0);
            double high[4]={-1e9,-1e9,-1e9,-1e9};
            for(int t=1;t<=80;t++){
                double dz=value(z,w,y0+n*t,x0+e*t)-z0;
                if(!std::isfinite(dz))good=false;
                if(t>=48&&t%4==0){
                    int k=side*9+(t-48)/4;
                    for(int h=0;h<4;h++){
                        res[((k*4+h)*nr+j)*nc+i]=good?level(t*high[h]-dz+target[h]):255;
                    }
                }
                for(int h=0;h<4;h++)high[h]=std::max(high[h],(dz-target[h])/t);
            }
        }
    }
}
