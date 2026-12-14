// Lagrangian midpoint advection on a sphere. Units: degrees, UTC days from 2014-03-08, m/s, m^2/s.
#include <cmath>
#include <cstdint>
#include <algorithm>
#include <vector>
#include <limits>
#include <omp.h>
#ifdef _WIN32
#define EXPORT extern "C" __declspec(dllexport)
#else
#define EXPORT extern "C"
#endif
constexpr double RAD=0.01745329251994329577;
constexpr double METRES=111195.;
constexpr double SCALE=3.051851e-4;
constexpr double TWO_PI=6.283185307179586;
using U64=std::uint64_t;
using Cell=std::uint8_t;
using Value=std::int16_t;
struct Coord{int i; double f;};
inline Coord fraction(double u,int n) {
    double z=std::min(n-1.,std::max(0.,u));
    int i=std::min(n-2,(int)z);
    return {i,z-i};
}
template<int K>struct Grid{
    const Value* data;
    int nt,ny,nx;
    double t,it,y,iy,x,ix;
    Grid(const Value *d,const double *q):data(d),nt(int(q[0])),ny(int(q[1])),nx(int(q[2])),
        t(q[3]),it(q[4]),y(q[5]),iy(q[6]),x(q[7]),ix(q[8]){}
    void sample(double lon,double lat,double day,double* out)const{
        Coord a=fraction((lon-x)*ix,nx),b=fraction((lat-y)*iy,ny),c=fraction((day-t)*it,nt);
        const int sy=nx*K,st=sy*ny;
        const Value* p=data+(a.i+b.i*nx+c.i*nx*ny)*K;
        for(int k=0;k<K;k++){
            const Value* q=p+k;
            double z0=q[0]+a.f*(q[K]-q[0]),z1=q[sy]+a.f*(q[sy+K]-q[sy]);
            q+=st;
            double z2=q[0]+a.f*(q[K]-q[0]),z3=q[sy]+a.f*(q[sy+K]-q[sy]);
            out[k]=(1.-c.f)*(z0+b.f*(z1-z0))+c.f*(z2+b.f*(z3-z2));
        }
    }
};
struct Rect{
    double minX,minY,maxX,maxY;
    int check(double x,double y)const{
        if(x<minX)return -1;
        if(x>maxX)return -2;
        if(y<minY)return -3;
        if(y>maxY)return -4;
        return 0;
    }
};
struct Shore{
    const Cell* coast;const Cell* near;
    int nx,ny,scale,nc;
    double x,y;
    Shore(const Cell* c,const Cell* n,const double* q):coast(c),near(n),nx((int)q[0]),ny((int)q[1]),scale((int)q[2]),nc((int)q[3]),x(q[4]),y(q[5]){}
    int code(double xx,double yy)const{
        int i=(int)((xx-x)*scale),j=(int)((yy-y)*scale);
        if(i<0||i>=nx||j<0||j>=ny)return 0;
        return coast[j*nx+i];
    }
    int segment(double xx,double yy,double dx,double dy,double& weight)const{
        double span=std::max(std::abs(dx),std::abs(dy));
        if(span<=.1999 && near[(int)((yy-y)*10)*nc+(int)((xx-x)*10)]==0)return 0;
        int n=1+int(2.*scale*span);
        for(int j=1;j<=n;j++){
            double w=double(j)/n;
            int c=code(xx+w*dx,yy+w*dy);
            if(c>0){weight=w;return c;}
        }
        return 0;
    }
};
struct Flow{
    Grid<2> water;
    Grid<4> wind;
    Rect bounds;
    Flow(const Value* c,const Value* a,const double* q):water(c,q),wind(a,q+9),
        bounds{q[18],q[19],q[20],q[21]}{}
    // p = current scale, wind east+north multipliers, wind-unit multipliers, wave multipliers.
    void rate(double x,double y,double t,const double* p,double &u,double&v)const{
        double a[2],b[4];
        water.sample(x,y,t,a);
        u=a[0]*SCALE*p[0];v=a[1]*SCALE*p[0];
        if(p[1]==0. && p[2]==0. && p[3]==0. && p[4]==0. && p[5]==0. && p[6]==0.)return;
        wind.sample(x,y,t,b);
        double wx=b[2]*.1,wy=b[3]*.1;
        double e=p[1],n=p[2];
        if(p[3]!=0.||p[4]!=0.){
            double norm=std::max(.01,std::sqrt(wx*wx+wy*wy));
            e+=p[3]/norm;n+=p[4]/norm;
        }
        u+=e*wx-n*wy+.0005*(p[5]*b[0]-p[6]*b[1]);
        v+=e*wy+n*wx+.0005*(p[5]*b[1]+p[6]*b[0]);
    }
    void step(double x,double y,double t,double h,const double* p,double& dx,double& dy)const{
        double u,v,k=h*86400./METRES;
        rate(x,y,t,p,u,v);
        double ym=y+.5*k*v;
        double xm=x+.5*k*u/std::cos(y*RAD);
        rate(xm,ym,t+.5*h,p,u,v);
        dx=k*u/std::cos(ym*RAD);dy=k*v;
    }
};
constexpr U64 JUMP=0x9e3779b97f4a7c15ULL;
inline U64 hash64(U64 z){
    z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
    z=(z^(z>>27))*0x94d049bb133111ebULL;
    return z^(z>>31);
}
inline double uniform(U64 z){return ((hash64(z)>>11)+.5)*(1./9007199254740992.);}
inline void normal2(U64 z,double& x,double& y){
    double s=std::sqrt(-2.*std::log(uniform(z))),a=TWO_PI*uniform(z+JUMP);
    x=s*std::cos(a);y=s*std::sin(a);
}

// x,y,start time, current, wind coeff real+imag, extra real+imag, wave real+imag, K, capture probability, key.
struct State{
    double x,y,t,sigma;
    U64 seed;
    int status;
};
EXPORT void drift(int n,int steps,double h,int stride,int first,int stride_param,int jobs,U64 seed,int skip,
            const double* config,const Value* water,const Value* wave,const Cell* land,const Cell* near,
            const double* particles,double* result,float* history){
    Flow flow(water,wave,config);
    Shore mask(land,near,config+22);
    const float missing=std::numeric_limits<float>::quiet_NaN();
    #pragma omp parallel num_threads(jobs)
    {
        int id=omp_get_thread_num(),total=omp_get_num_threads();
        int start=n*id/total,limit=n*(id+1)/total;
        std::vector<State> states(limit-start);
        for(int i=start;i<limit;i++){
            auto& a=states[i-start];
            const double* p=particles+stride_param*i;
            a.x=p[0];a.y=p[1];a.t=p[2];
            a.status=flow.bounds.check(a.x,a.y);
            if(!a.status && p[11]>=0.)a.status=mask.code(a.x,a.y);
            a.sigma=std::sqrt(2.*p[10]*std::abs(h)*86400.)/METRES;
            a.seed=hash64(seed ^ (U64(p[12])+JUMP));
            result[6*i+4]=0.;result[6*i+5]=-1.;
        }
        for(int j=0;j<=steps;j++){
            if(history && j>=first && ((j-first)%stride)==0){
                float* row=history+size_t((j-first)/stride)*n*2;
                for(int i=start;i<limit;i++){
                    auto& a=states[i-start];
                    row[2*i]=a.status?missing:float(a.x);
                    row[2*i+1]=a.status?missing:float(a.y);
                }
            }
            if(j==steps)break;
            for(int i=start;i<limit;i++){
                auto& a=states[i-start];
                if(a.status)continue;
                const double* p=particles+stride_param*i;
                double dx,dy;
                flow.step(a.x,a.y,a.t,h,p+3,dx,dy);
                U64 key=a.seed+JUMP*(3ULL*(j+skip)+1);
                if(a.sigma>0.){
                    double q,r;normal2(key,q,r);
                    dy+=r*a.sigma;
                    dx+=q*a.sigma/std::cos((a.y+dy*.5)*RAD);
                }
                double w=1.;
                int landcode=p[11]>=0.?mask.segment(a.x,a.y,dx,dy,w):0;
                if(landcode>0){
                    result[6*i+4]+=1.;
                    if(result[6*i+5]<0.)result[6*i+5]=a.t+h*w;
                    if(p[11]>=1. || uniform(key+JUMP*2)<p[11]){
                        a.status=landcode;
                    }else{
                        // Rejected contact retains the last wet position for one time step.
                        a.t+=h;continue;
                    }
                }
                a.x+=dx*w;a.y+=dy*w;a.t+=h*w;
                // Censor sites where fields end, even on a step with land outside the domain.
                int outside=flow.bounds.check(a.x,a.y);
                if(outside)a.status=outside;
            }
        }
        for(int i=start;i<limit;i++){
            const auto& a=states[i-start];
            result[6*i]=a.x;result[6*i+1]=a.y;result[6*i+2]=a.t;result[6*i+3]=a.status;
        }
    }
}
EXPORT void velocity(int n,const double* q,const Value* water,const Value* wave,const double* samples,double* out){
    Flow f(water,wave,q);
    for(int i=0;i<n;i++){
        const double* p=samples+10*i;
        f.rate(p[0],p[1],p[2],p+3,out[2*i],out[2*i+1]);
    }
}
EXPORT void coast_crossing(int n,const double* q,const Cell* coast,const Cell* near,const double* lines,double* out){
    Shore m(coast,near,q+22);
    for(int i=0;i<n;i++){
        const double* p=lines+4*i;
        double w=1.;
        out[2*i]=m.segment(p[0],p[1],p[2]-p[0],p[3]-p[1],w);
        out[2*i+1]=w;
    }
}
