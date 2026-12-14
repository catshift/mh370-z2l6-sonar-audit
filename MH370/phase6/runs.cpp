// Scanline runs of *empty* cells. All bounds are inclusive in the output.
// The 34.7 billion cell grid is never materialized in full.
#include <stdint.h>
#include <algorithm>
#include <cstring>
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
API void merge_tile(uint8_t *dst,int stride,int nx,int ny,int code,
                    const int *x,const int *y,const uint8_t *tile,int width){
    for(int j=0;j<ny;j++){
        const uint8_t *src=tile+y[j]*width;
        uint8_t *to=dst+j*stride;
        for(int i=0;i<nx;i++) to[i]|=uint8_t(src[x[i]]*code);
    }
}
API int encode(const uint8_t *mask,int nx,int ny,int y0,int cap,int *runs,int *hist){
    int n=0;
    for(int j=0;j<ny;j++){
        int begin=-1;
        const uint8_t *p=mask+j*nx;
        int *count=hist+j*16;
        for(int i=0;i<nx;i++){
            const unsigned k=p[i];
            if(k>15)return -2;
            count[k]++;
            if(k==0){
                if(begin<0)begin=i;
            }else if(begin>=0){
                if(n>=cap)return -1;
                runs[n*3]=j+y0;runs[n*3+1]=begin;runs[n*3+2]=i-1;
                begin=-1;n++;
            }
        }
        if(begin>=0){
            if(n>=cap)return -1;
            runs[n*3]=j+y0;runs[n*3+1]=begin;runs[n*3+2]=nx-1;
            n++;
        }
    }
    return n;
}
static inline int root(int *parent,int a){
    while(parent[a]!=a){parent[a]=parent[parent[a]];a=parent[a];}
    return a;
}
API int components(int n,const int *runs,int expand,int *parent){
    if(!n)return 0;
    int pp=0;
    for(int i=0;i<n;i++){
        parent[i]=i;
        const int *row=runs+i*3;
        if(i&&row[0]<row[-3])return -1;
        while(pp<i && (runs[pp*3]<row[0]-1 ||
              (runs[pp*3]==row[0]-1 && runs[pp*3+2]+expand<row[1])))pp++;
        for(int k=pp;k<i && runs[k*3]==row[0]-1 && runs[k*3+1]<=row[2]+expand;k++){
            int a=root(parent,i),b=root(parent,k);
            if(a!=b)parent[std::max(a,b)]=std::min(a,b);
        }
    }
    int count=0;
    for(int i=0;i<n;i++){
        parent[i]=root(parent,i);
        if(parent[i]==i)count++;
    }
    return count;
}
