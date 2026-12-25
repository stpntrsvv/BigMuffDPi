/* Однопроходный расчёт. Модель, порядок приборов и границы задаются снаружи. */
#include <math.h>
#include <string.h>
#include <stdint.h>
enum { MAX_Q=24, MAX_X=48 };

static double dot(const double *a, const double *b, int n)
{
    double result=0;
    for (int k=0; k<n; ++k) result+=a[k]*b[k];
    return result;
}

/* Остаток касательной в начале координат. q - отклонение от покоя. */
static void law(const double *p, double q, double *r, double *d)
{
    double bias=p[0], scale=p[1], a=p[2], b=p[3], k=p[4];
    if (k!=0) {
        if (bias>0 && bias+q>0) { *r=k*q*q; *d=2*k*q; }
        else {
            double pos=fmax(bias+q,0), dc=fmax(bias,0);
            *r=k*(pos*pos-dc*dc-2*dc*q);
            *d=2*k*(pos-dc);
        }
    } else {
        double z=q/scale;
        double ep=a==0 ? 0 : expm1(z), em=b==0 ? 0 : expm1(-z);
        *r=a*(ep-z)-b*(em+z);
        *d=(a*ep+b*em)/scale;
    }
}

static double residual(int lo, int end, int width, const double *map,
                       const double *p, const double *q, double *r, double *d, double *f)
{
    for (int i=lo; i<end; ++i) law(p+5*i,q[i],r+i,d+i);
    double norm=0;
    for (int i=lo; i<end; ++i) {
        f[i]=q[i]-dot(map+i*width,r,width); /* токи будущих блоков обнулены */
        if (!isfinite(f[i])) return INFINITY;
        norm=fmax(norm,fabs(f[i]));
    }
    return norm;
}

static int solve(int lo, int end, int width, const double *map, const double *p,
                 double *q, double *r, double *d, double *worst)
{
    double f[MAX_Q], delta[MAX_Q], trial[MAX_Q], j[MAX_Q][MAX_Q+1];
    double norm=residual(lo,end,width,map,p,q,r,d,f);
    for (int k=0;k<80;++k) {
        if (norm<2e-15*(1+fabs(q[lo]))) {
            *worst=fmax(*worst,norm);
            return 1;
        }
        if (!isfinite(norm)) return 0;
        for (int i=lo;i<end;++i) {
            for (int c=lo;c<end;++c) j[i][c]=(i==c)-map[i*width+c]*d[c];
            j[i][end]=f[i];
        }
        for (int i=lo;i<end;++i) {
            int pivot=i;
            for (int a=i+1;a<end;++a) if (fabs(j[a][i])>fabs(j[pivot][i])) pivot=a;
            if (fabs(j[pivot][i])<1e-16) return 0;
            if (pivot!=i) for (int c=i;c<=end;++c) {
                double w=j[i][c]; j[i][c]=j[pivot][c]; j[pivot][c]=w;
            }
            for (int a=i+1;a<end;++a) {
                double l=j[a][i]/j[i][i];
                for (int c=i+1;c<=end;++c) j[a][c]-=l*j[i][c];
            }
        }
        for (int i=end-1;i>=lo;--i)
            delta[i]=(j[i][end]-dot(j[i]+i+1,delta+i+1,end-i-1))/j[i][i];
        double next=INFINITY;
        for (double step=1;step>=1./65536;step*=.5) {
            for (int i=lo;i<end;++i) trial[i]=q[i]-step*delta[i];
            next=residual(lo,end,width,map,p,trial,r,d,f);
            if (next<norm) break;
        }
        if (!(next<norm)) {
            if (norm>1e-11) return 0;
            norm=residual(lo,end,width,map,p,q,r,d,f);
            *worst=fmax(*worst,norm);
            return 1;
        }
        memcpy(q+lo,trial+lo,(end-lo)*sizeof(double));
        norm=next;
    }
    return 0;
}

/* Столбцы карт переставлены в порядке [остатки токов, вход, история].
   kind = 0: восстановление, 1: поправка по производным, 2: только касательная. */
int run(int nx, int nq, int out, int kind, const int32_t *ends, int nb,
        const double *nodes, const double *map, const double *p,
        const double *x, int n, double *y, double *worst, double *trace)
{
    if (nx>MAX_X || nq>MAX_Q || out>=nx || ends[nb-1]!=nq) return -1;
    double prev[MAX_X]={0}, now[MAX_X]={0}, q[MAX_Q]={0}, d[MAX_Q];
    double r[MAX_X+MAX_Q+1], add[MAX_Q];
    int width=nx+nq+1;
    for (int t=0;t<n;++t) {
        memset(r,0,nq*sizeof(double));
        r[nq]=x[t];
        for (int j=0;j<nx;++j) r[nq+1+j]=(4*now[j]-prev[j])/3;
        if (kind!=2) {
            int lo=0;
            for (int b=0;b<nb;++b) {
                if (!solve(lo,ends[b],width,map,p,q,r,d,worst)) return t;
                lo=ends[b];
            }
        }
        if (trace) {
            memcpy(trace+t*2*nq,r,nq*sizeof(double));
            memcpy(trace+t*2*nq+nq,d,nq*sizeof(double));
        }
        if (kind==1) {
            /* Все поправки считаются до изменения любого тока. */
            int lo=0;
            for (int b=0;b<nb;++b) {
                int end=ends[b];
                for (int i=lo;i<end;++i)
                    add[i]=d[i]*dot(map+i*width+end,r+end,nq-end);
                lo=end;
            }
            for (int i=0;i<nq;++i) r[i]+=add[i];
        }
        memcpy(prev,now,nx*sizeof(double));
        for (int i=0;i<nx;++i) {
            now[i]=dot(nodes+i*width,r,width);
            if (!isfinite(now[i])) return t;
        }
        y[t]=now[out];
    }
    return n;
}
