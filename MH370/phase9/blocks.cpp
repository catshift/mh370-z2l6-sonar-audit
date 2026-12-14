// Resample measured six-hour endpoint innovations in contiguous blocks. See UNCERTAINTY.md.
// Rebuild this file's cached library if ../phase5/drift.cpp changes.
#include "../phase5/drift.cpp"
EXPORT void shifted(int n,int steps,int length,int stride,int jobs,
    const double *config,const Value *water,const Value *wave,const Cell *land,const Cell *near,
    const double *particles,const double *error,const int *draws,double *result,float *history){
    Flow flow(water,wave,config);
    Shore mask(land,near,config+22);
    const float missing=std::numeric_limits<float>::quiet_NaN();
    const double h=.25;
    #pragma omp parallel num_threads(jobs)
    {
        int id=omp_get_thread_num(),total=omp_get_num_threads();
        int start=n*id/total,end=n*(id+1)/total;
        for(int i=start;i<end;i++){
            const double* p=particles+13*i;
            double* a=result+4*i;
            a[0]=p[0];a[1]=p[1];a[2]=p[2];a[3]=flow.bounds.check(a[0],a[1]);
            if(p[11]>=0 && a[3]==0.)a[3]=mask.code(a[0],a[1]);
        }
        for(int step=0;step<=steps;step++){
            if(history && !(step%stride)){
                float* out=history+size_t(step/stride)*n*2;
                for(int i=start;i<end;i++){
                    const double* a=result+4*i;
                    out[2*i]=a[3]?missing:float(a[0]);
                    out[2*i+1]=a[3]?missing:float(a[1]);
                }
            }
            if(step==steps)break;
            const int* block=draws+size_t(step/length)*n;
            int offset=step%length;
            for(int i=start;i<end;i++){
                double* a=result+4*i;
                if(a[3]!=0.)continue;
                const double* p=particles+13*i;
                const double* b=error+2*(block[i]+offset);
                double dx,dy;
                flow.step(a[0],a[1],a[2],h,p+3,dx,dy);
                dy+=b[1]/METRES;dx+=b[0]/(METRES*std::cos((a[1]+.5*dy)*RAD));
                double u=1.;
                int c=p[11]<0?0:mask.segment(a[0],a[1],dx,dy,u);
                a[0]+=u*dx;a[1]+=u*dy;a[2]+=h*u;
                int beyond=flow.bounds.check(a[0],a[1]);
                a[3]=beyond?beyond:c;
            }
        }
    }
}
