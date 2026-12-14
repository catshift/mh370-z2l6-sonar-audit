/* Forward/backward midpoint integration. Position in degrees, UTC seconds from 18:00.
   A leg may have a per-trajectory time, turn, altitude or speed profile.
   Weather grid order: time, pressure, north-to-south latitude, longitude, component. */
#include <cmath>
#include <algorithm>
#ifdef _WIN32
#define EXPORT extern "C" __declspec(dllexport)
#else
#define EXPORT extern "C"
#endif
using std::max; using std::min;
constexpr double rad=3.14159265358979323846/180., e2=.0066943799901413165, kts=1852./3600.;
struct W { double u,v,t,z; };
struct Pos { double x,y,a; };
struct Sample { double dx,dy,da,gu,gv,m,d,gs,tas,h; W w; int bad; };
struct Cell { int i; double p; };
struct Field { const float* era; const double* coarse; const double* mag; };
struct Control {
    double end,mode,az,turn,fl0,fl1,v0,v1,wind,temp,magidx,which,offset,east,north;
};
static_assert(sizeof(Control)==15*sizeof(double),"leg packing");
static inline Cell cell(double v,int n){
    v=max(0.,min(n-1.,v));int i=min(int(v),n-2);return {i,v-i};
}
static inline double pressure(double fl){
    double h=fl*30.48;
    double z=1-.0065*min(11000.,h)/288.15;
    return log(1013.25)+9.80665/(.0065*287.05287)*log(z)-9.80665*max(0.,h-11000.)/(287.05287*216.65);
}
static inline Cell level(double lp){
    static const double p[15]={log(150.),log(175.),log(200.),log(225.),log(250.),log(300.),log(350.),
                   log(400.),log(450.),log(500.),log(600.),log(700.),log(850.),log(925.),log(1000.)};
    int b=0;while(b<13&&lp>p[b+1])b++;
    return {b,max(0.,min(1.,(lp-p[b])/(p[b+1]-p[b])))};
}
static inline double magnetic(double x,double y,const double *a,int idx){
    Cell i=cell((x-74.)*2,85),j=cell((14.-y)*2,123);
    auto b=a+(idx*123+j.i)*85+i.i;
    double top=b[0]*(1.-i.p)+b[1]*i.p,bot=b[85]*(1.-i.p)+b[86]*i.p;
    return top*(1.-j.p)+bot*j.p;
}
template<class T> static inline W interpolate(const T *data,int nx,int ny,int nz,Cell x,Cell y,Cell z,Cell t){
    W v={};
    for(int it=0;it<2;it++)for(int iz=0;iz<2;iz++){
        const auto a=data+((((t.i+it)*nz+z.i+iz)*ny+y.i)*nx+x.i)*4;
        double p=(it?t.p:1.-t.p)*(iz?z.p:1.-z.p);
        for(int iy=0;iy<2;iy++){
            double q=p*(iy?y.p:1.-y.p),r=q*(1.-x.p),s=q*x.p;
            const auto b=a+(4*nx)*iy;
            v.u+=r*b[0]+s*b[4];v.v+=r*b[1]+s*b[5];
            v.t+=r*b[2]+s*b[6];v.z+=r*b[3]+s*b[7];
        }
    }
    return v;
}
static inline Sample rate(const Field& data,const Control& c,const Pos& pos,double t,double f,double duration){
    Sample a={};double x=pos.x,y=pos.y;
    int mode=int(c.mode),kind=int(c.which);
    double fl=(1.-f)*c.fl0+f*c.fl1;
    double lp=pressure(fl);
    a.bad=x<74.||x>116.||y>14.||y< -47.||t< -3600||t>25200||lp<log(150.)||lp>log(1000.);
    W w=interpolate(data.era,169,245,15,cell((x-74.)*4,169),cell((14.-y)*4,245),level(lp),cell(1+t/3600,9));
    if(kind){
        Cell pp=cell(lp>log(250.)?(log(300.)-lp)/log(1.2):1.+(log(250.)-lp)/log(1.25),3);
        W k=interpolate(data.coarse,16,25,3,cell((x-75.)*.4,16),cell((12.5-y)*.4,25),pp,cell(t/21600,3));
        if(kind==1||kind==2){w.u=k.u;w.v=k.v;}
        if(kind==1||kind==3)w.t=k.t;
        if(x<75.||x>112.5||y>12.5||y< -47.5||lp<log(200.)||lp>log(300.)||t<0)a.bad|=2;
    }
    w.u=c.wind*w.u+c.east;w.v=c.wind*w.v+c.north;w.t+=c.temp;
    a.w=w;
    // Approximate geometric altitude (metres) from geopotential height.
    a.h=w.z/9.80665;a.h/=1.-a.h/6371000.;
    a.d=magnetic(x,y,data.mag,int(c.magidx))+c.offset;
    double angle=(pos.a+((mode==2||mode==3)?a.d:0.))*rad;
    double sn=sin(angle),cs=cos(angle),al=w.u*sn+w.v*cs,ac=w.u*cs-w.v*sn;
    double v=c.v0+(c.v1-c.v0)*f;
    if(v<0){ // specified ground speed in knots, with track, not heading
        a.gs=-v*kts;a.gu=sn*a.gs;a.gv=cs*a.gs;
        a.tas=hypot(a.gu-w.u,a.gv-w.v);
    }else{
        a.tas=(v<2.)?v*sqrt(1.4*287.05287*w.t):v*kts;
        if(mode==1||mode==3){
            a.gu=sn*a.tas+w.u;a.gv=cs*a.tas+w.v;a.gs=hypot(a.gu,a.gv);
        }else{
            if(a.tas<=fabs(ac))a.bad|=4;
            a.gs=al+sqrt(max(0.,a.tas*a.tas-ac*ac));
            a.gu=sn*a.gs;a.gv=cs*a.gs;
        }
    }
    a.m=a.tas/sqrt(1.4*287.05287*w.t);
    double lat=y*rad,z=sin(lat),j=1.-e2*z*z,N=6378137./sqrt(j);
    a.dx=a.gu/((N+a.h)*cos(lat)*rad);
    a.dy=a.gv/((N*(1.-e2)/j+a.h)*rad);
    a.da=(duration?c.turn/duration:0.)+(mode==4?z*a.dx:0.);
    return a;
}
static inline Pos advance(Pos q,Sample k,double dt){
    return {q.x+dt*k.dx,q.y+dt*k.dy,q.a+dt*k.da};
}
EXPORT void propagate(int n,int count,int jobs,double step,const float* era,const double* coarse,const double* declination,
                      const double* start,const Control* legs,double* result){
    const Field d={era,coarse,declination};
    #pragma omp parallel for schedule(static) num_threads(jobs) if(n>=128)
    for(int i=0;i<n;i++){
        double t=start[i*3];
        Pos q={start[3*i+1],start[3*i+2],0.};
        int status=0; double dist=0.,air=0.;
        for(int j=0;j<count;j++){
            const auto &c=legs[i*count+j];
            if(c.az<900.)q.a=c.az; // explicit heading or continued state
            double duration=c.end-t;
            if(duration!=0.){
                int m=max(1,int(ceil(fabs(duration)/step)));
                double dt=duration/m;
                for(int k=0;k<m;k++){
                    auto a=rate(d,c,q,t+dt*k,double(k)/m,duration);
                    auto b=rate(d,c,advance(q,a,dt*.5),t+dt*(k+.5),(k+.5)/m,duration);
                    q=advance(q,b,dt);status|=a.bad|b.bad;
                    dist+=fabs(dt)*b.gs;air+=fabs(dt)*b.tas;
                }
            }
            auto b=rate(d,c,q,c.end,1.,duration);
            status|=b.bad;
            auto z=result+(i*count+j)*16;
            z[0]=q.x;z[1]=q.y;z[2]=q.a;z[3]=b.gu;z[4]=b.gv;z[5]=b.m;
            z[6]=b.d;z[7]=b.gs;z[8]=b.tas;z[9]=b.h/1000.;z[10]=b.w.u;z[11]=b.w.v;z[12]=b.w.t;
            z[13]=dist/1000.;z[14]=air/1000.;z[15]=status;
            t=c.end;
        }
    }
}
