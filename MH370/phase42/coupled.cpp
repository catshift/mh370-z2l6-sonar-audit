// Paired surface advection. Each particle has one-step per-axis variance 2K dt, including correlated cases.
// Inputs use degrees, days since first noon, m/s, and metres.
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <limits>
#include <omp.h>
#ifdef _WIN32
#define EXPORT extern "C" __declspec(dllexport)
#else
#define EXPORT extern "C"
#endif
using U=std::uint64_t;
constexpr double rad=0.017453292519943295;
constexpr double tau=6.283185307179586;
constexpr double metre=111195.;
inline U mix(U z){
    z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
    z=(z^(z>>27))*0x94d049bb133111ebULL;
    return z^(z>>31);
}
struct Generator{
    U seed;
    double unit(){seed+=0x9e3779b97f4a7c15ULL;return ((mix(seed)>>12)+0.5)*0x1.0p-52;}
    void normal(double& a,double& b){
        double l=std::sqrt(-2*std::log(unit())),t=tau*unit();
        a=l*std::cos(t);b=l*std::sin(t);
    }
};
struct Field {
    const float* p;
    int nt,ny,nx;
    double y0,iy,x0,ix,dt;
    bool sample(double x,double y,double t,double& u,double& v)const{
        x=(x-x0)*ix;y=(y-y0)*iy;t=t*dt;
        if(!(x>=0&&y>=0&&t>=0&&x<=nx-1&&y<=ny-1&&t<=nt-1))return false;
        int i=std::min(int(x),nx-2),j=std::min(int(y),ny-2),h=std::min(int(t),nt-2);
        double a=x-i,b=y-j,c=t-h;
        const int sy=nx*2,st=sy*ny;
        const float* g=p+i*2+sy*j+st*h;
        double k[2];
        for(int l=0;l<2;l++){
            auto q=g+l;
            double s0=q[0]*(1-a)+q[2]*a,s1=q[sy]*(1-a)+q[sy+2]*a;
            q+=st;
            double s2=q[0]*(1-a)+q[2]*a,s3=q[sy]*(1-a)+q[sy+2]*a;
            k[l]=(1-c)*(s0*(1-b)+s1*b)+c*(s2*(1-b)+s3*b);
        }
        u=k[0];v=k[1];
        return std::isfinite(u+v);
    }
    bool advance(double& x,double& y,double t,double h,double r,double s)const{
        double u,v,step=h*86400/metre;
        if(!sample(x,y,t,u,v))return false;
        double xx=x+step*.5*u/std::cos(y*rad),yy=y+step*.5*v;
        if(!sample(xx,yy,t+.5*h,u,v))return false;
        x+=(step*u+r/metre)/std::cos(yy*rad);
        y+=step*v+s/metre;
        return x>=x0&&x<=x0+(nx-1)/ix&&y>=y0&&y<=y0+(ny-1)/iy;
    }
};
// Experiment record: x1,y1,x2,y2,start,K,L,form,seed key,jitter (full width, degrees).
EXPORT void paired(int rows,int n,int steps,int jobs,U seed,const float* p,const double* config,const double* experiments,double* out){
    Field field{p,int(config[0]),int(config[1]),int(config[2]),config[3],config[4],config[5],config[6],config[7]};
    const double h=config[8];
    #pragma omp parallel for schedule(static) num_threads(jobs)
    for(int k=0;k<rows*n;k++){
        int j=k/n,i=k%n;
        auto q=experiments+10*j;
        Generator g{mix(seed^mix(U(q[8]))^mix(U(i)+0x9e3779b97f4a7c15ULL))};
        double x=q[0]+(g.unit()-.5)*q[9],y=q[1]+(g.unit()-.5)*q[9];
        double a=q[2]+(g.unit()-.5)*q[9],b=q[3]+(g.unit()-.5)*q[9];
        double scale=std::sqrt(2*q[5]*86400*h),L=q[6];
        bool good=true;
        for(int s=0;s<steps;s++){
            double t=q[4]+s*h;
            double r=0,m=1;
            if(L>0){
                double e=(a-x)*std::cos(.5*(b+y)*rad),f=b-y;
                double z=(e*e+f*f)*metre*metre/(L*L);
                r=std::exp(q[7]==1?-std::sqrt(z):-.5*z);
                m=std::sqrt(std::max(0.,1-r*r));
            }
            double u,v,w,l;
            g.normal(u,v);g.normal(w,l);
            if(!field.advance(x,y,t,h,scale*u,scale*v)||!field.advance(a,b,t,h,scale*(r*u+m*w),scale*(r*v+m*l))){
                good=false;break;
            }
        }
        auto row=out+k*4;
        if(good){row[0]=x;row[1]=y;row[2]=a;row[3]=b;}
        else for(int t=0;t<4;t++)row[t]=std::numeric_limits<double>::quiet_NaN();
    }
}
