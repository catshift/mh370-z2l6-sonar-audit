// Compare per-instrument native nearest-neighbour samples in fixed 20x20 windows.
#include <cstdint>
#include <algorithm>
#include <vector>
#ifdef _WIN32
#define EXPOSE extern "C" __declspec(dllexport)
#else
#define EXPOSE extern "C"
#endif
using U=uint16_t;
using B=uint8_t;
using Count=uint64_t;
inline int echo(int v,int k){return v>0 && v<256 ? (k<2?255-v:v) : -1;}
EXPOSE void hist(int nr,int nc,const B* tow,const B* auv,const U* sas,const B* mask,Count* table){
    #pragma omp parallel num_threads(8)
    {
        Count counts[3][2][256]={};
        #pragma omp for schedule(static)
        for(int j=0;j<nr;j++){
            for(int v=0;v<20;v++)for(int i=0;i<nc;i++){
                int f=mask[j*nc+i];
                int b=((j*20+v)*nc+i)*20;
                for(int u=b;u<b+20;u++){
                    int val[3]={tow[u],auv[u],sas[u]};
                    for(int k=0;k<3;k++){
                        int e=echo(val[k],k);
                        if(e>=0){counts[k][0][e]++;if(f)counts[k][1][e]++;}
                    }
                }
            }
        }
        #pragma omp critical
        for(int k=0;k<3;k++)for(int h=0;h<2;h++)for(int v=0;v<256;v++)
            table[(2*k+h)*256+v]+=counts[k][h][v];
    }
}
EXPOSE void metrics(int nr,int nc,const B* tow,const B* auv,const U* sas,const int* cut,U* out){
    #pragma omp parallel for schedule(static) num_threads(8)
    for(int j=0;j<nr;j++)for(int i=0;i<nc;i++){
        U cnt[28]={};
        for(int v=0;v<20;v++){
            int b=((j*20+v)*nc+i)*20;
            for(int u=b;u<b+20;u++){
                int val[3]={tow[u],auv[u],sas[u]},n=0,cal=0,mx=-1,mn=300;
                for(int k=0;k<3;k++){
                    int e=echo(val[k],k);
                    if(e<0)continue;
                    U* a=cnt+5*k;
                    a[0]++;a[1]+=e<=32;a[2]+=e<=64;a[3]+=e<=cut[k];a[4]+=e>=224;
                    n++;cal+=e<=cut[k];mx=std::max(mx,e);mn=std::min(mn,e);
                }
                if(n==0)continue;
                cnt[15]++;
                cnt[16]+=n>=2;cnt[17]+=n==3;
                cnt[18]+=mx<=32;cnt[19]+=mx<=64;cnt[20]+=cal==n;
                cnt[21]+=cal>0;cnt[22]+=mn<=32;cnt[23]+=mn<=64;cnt[24]+=mx>=224;
                cnt[25]+=(val[0] && n>1 && 255-val[0]<=cut[0]);
                cnt[26]+=(val[0] && n>1 && 255-val[0]<=cut[0] && cal!=n);
                cnt[27]+=n>1 && cal==n;
            }
        }
        std::copy(cnt,cnt+28,out+(j*nc+i)*28);
    }
}
