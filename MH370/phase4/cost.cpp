// Dynamic programming with derivative along an optimal path. Allow unequal input lengths.
#include <cmath>
#include <algorithm>
#include <cassert>
#ifdef _WIN32
#define EXPORT extern "C" __declspec(dllexport)
#else
#define EXPORT extern "C"
#endif
EXPORT void distance_grad(int count, int n, int m, int radius, const double* x, const double* ref,
                          double* score, double* grad){
    assert(n<=256 && m<=256 && radius<=30);
    for (int k=0; k<count;k++){
        const double* u=x+k*n;
        double a[257],b[257];
        unsigned char path[256][256];
        double *old=a,*next=b;
        std::fill_n(a,m+1,HUGE_VAL);
        std::fill_n(b,m+1,HUGE_VAL);
        old[0]=0;
        for(int i=1;i<=n;i++){
            const int lo=std::max(1,i-radius-std::max(0,n-m)),hi=std::min(m,i+radius+std::max(0,m-n));
            next[lo-1]=HUGE_VAL;
            for(int j=lo;j<=hi;j++){
                double c=old[j-1];
                unsigned char p=0;
                if(old[j]<c){c=old[j];p=1;}
                if(next[j-1]<c){c=next[j-1];p=2;}
                double err=u[i-1]-ref[j-1];
                next[j]=c+err*err;
                if(grad)path[i-1][j-1]=p;
            }
            std::swap(old,next);
        }
        score[k]=std::sqrt(old[m]);
        if(grad){
            double* g=grad+k*m; std::fill_n(g,m,0.);
            if(score[k]>0.){
                int i=n-1,j=m-1;
                while(i>=0 && j>=0){
                    g[j]+=(ref[j]-u[i])/score[k];
                    unsigned char p=path[i][j];
                    if(p!=1)j--;
                    if(p!=2)i--;
                }
            }
        }
    }
}
