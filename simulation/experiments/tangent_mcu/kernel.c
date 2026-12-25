#include "kernel.h"
#include <math.h>
#include <string.h>

static float dot(const float *a, const float *b, int n)
{
    float sum=0;
    for (int j=0;j<n;++j) sum+=a[j]*b[j];
    return sum;
}

/* Остаток и производная в координатах относительно покоя. */
static void law(const float p[6], float q, float *r, float *d)
{
    const float bias=p[0], inv=p[1], a=p[2], b=p[3], k=p[4];
    if (k!=0) {
        if (bias>0 && q+bias>0) {
            *r=k*q*q;
            *d=2*k*q;
        } else {
            float pos=fmaxf(0,q+bias), dc=fmaxf(0,bias);
            *r=k*(pos*pos-dc*dc-2*dc*q);
            *d=2*k*(pos-dc);
        }
        return;
    }
    const float z=q*inv;
    /* У обратного перехода ток в покое может быть меньше минимума float.
       Считаем экспоненту от полного напряжения при возврате в проводимость. */
    if (bias < -1.f) {
        float total=(bias+q)*inv;
        float current=total < -80.f ? 0.f : p[5]*expf(total);
        *r=current-a*(1.f+z);
        *d=(current-a)*inv;
        return;
    }
    if (fabsf(z)<.0625f) {
        float odd=z*z*z*(1.f/6.f+z*z/120.f);
        float even=z*z*(.5f+z*z/24.f);
        *r=(a-b)*even+(a+b)*odd;
        *d=((a+b)*even+(a-b)*(z+odd))*inv;
        return;
    }
    float ep=a*expm1f(z), em=b==0 ? 0.f : b*expm1f(-z);
    *r=ep-em-(a+b)*z;
    *d=(ep+em)*inv;
}

static float residual(const model_t *m, int lo, int end, const float *rhs,
                      const float *q, float *r, float *d, float *f)
{
    for (int i=lo;i<end;++i) law(m->laws[i],q[i],&r[i],&d[i]);
    float norm=0;
    int resolved=1;
    for (int i=lo;i<end;++i) {
        const float val=dot(m->map[i]+lo,r+lo,end-lo);
        f[i]=(q[i]-rhs[i])-val;
        if (!isfinite(f[i])) return INFINITY;
        const float s=fabsf(f[i]);
        if (s>norm) norm=s;
        if (resolved && s>1.e-6f) {
            float scale=fabsf(q[i])+fabsf(rhs[i]);
            for (int c=lo;c<end;++c)
                scale+=fabsf(m->map[i][c])*(fabsf(r[c])+fabsf(d[c]*q[c]));
            if (!isfinite(scale) || s>1.e-6f+8.f*0x1p-23f*scale) resolved=0;
        }
    }
    return resolved && norm<5.e-4f ? 0.f : norm;
}

static int solve(const model_t *m,state_t *s,int lo,int end,float *v)
{
    float rhs[NQ],d[NQ],f[NQ],step[NQ],trial[NQ],j[NQ][NQ+1];
    for (int i=lo;i<end;++i) {
        const float *row=m->map[i];
        rhs[i]=dot(row,v,lo)+dot(row+NQ,v+NQ,m->nx+1);
    }
    float norm=residual(m,lo,end,rhs,s->q,v,d,f);
    ++s->evaluations;
    for (int k=0;norm>1.e-6f;++k) {
        if (k==32 || !isfinite(norm)) return 0;
#ifdef TANGENT_ACTIVE
        /* Нулевой столбец M diag(d) оставляет единичный столбец якобиана.
           Никакого порога по величине тока или его производной не вводим. */
        int active[NQ], count=0;
        for (int i=lo;i<end;++i)
            if (d[i]!=0.f) active[count++]=i;
        for (int i=0;i<count;++i) {
            for (int c=0;c<count;++c)
                j[i][c]=(i==c)-m->map[active[i]][active[c]]*d[active[c]];
            j[i][count]=f[active[i]];
        }
        for (int i=0;i<count;++i) {
            int p=i;
            for (int t=i+1;t<count;++t)
                if (fabsf(j[t][i])>fabsf(j[p][i])) p=t;
            if (fabsf(j[p][i])<1.e-12f) return 0;
            if (p!=i) for (int c=i;c<=count;++c) {
                float a=j[p][c]; j[p][c]=j[i][c]; j[i][c]=a;
            }
            float inv=1.f/j[i][i];
            j[i][i]=inv;
            for (int t=i+1;t<count;++t) {
                float l=j[t][i]*inv;
                for (int c=i+1;c<=count;++c) j[t][c]-=l*j[i][c];
            }
        }
        float sol[NQ];
        for (int i=count-1;i>=0;--i) {
            sol[i]=(j[i][count]-dot(j[i]+i+1,sol+i+1,count-i-1))*j[i][i];
            step[active[i]]=sol[i];
        }
        for (int i=lo;i<end;++i) {
            if (d[i]!=0.f) continue;
            float s0=f[i];
            for (int c=0;c<count;++c)
                s0+=m->map[i][active[c]]*d[active[c]]*sol[c];
            step[i]=s0;
        }
#else
        for (int i=lo;i<end;++i) {
            for (int c=lo;c<end;++c) j[i][c]=(i==c)-m->map[i][c]*d[c];
            j[i][end]=f[i];
        }
        for (int i=lo;i<end;++i) {
            int p=i;
            for (int t=i+1;t<end;++t)
                if (fabsf(j[t][i])>fabsf(j[p][i])) p=t;
            if (fabsf(j[p][i])<1.e-12f) return 0;
            if (p!=i) for (int c=i;c<=end;++c) {
                float a=j[p][c]; j[p][c]=j[i][c]; j[i][c]=a;
            }
            const float inverse=1.f/j[i][i];
            j[i][i]=inverse;
            for (int t=i+1;t<end;++t) {
                if (j[t][i]==0.f) continue;
                float l=j[t][i]*inverse;
                for (int c=i+1;c<=end;++c) j[t][c]-=l*j[i][c];
            }
        }
        for (int i=end-1;i>=lo;--i)
            step[i]=(j[i][end]-dot(j[i]+i+1,step+i+1,end-i-1))*j[i][i];
#endif
        float next=INFINITY;
        for (float scale=1.f;scale>=1.f/4096;scale*=.5f) {
            for (int i=lo;i<end;++i) trial[i]=s->q[i]-step[i]*scale;
            next=residual(m,lo,end,rhs,trial,v,d,f);
            ++s->evaluations;
            if (next<norm) break;
            ++s->shortened;
        }
        if (!(next<norm)) return 0;
        memcpy(s->q+lo,trial+lo,(end-lo)*sizeof(float));
        ++s->corrections;
        norm=next;
    }
    return 1;
}

int process(const model_t *m, state_t *s, unsigned split, const float *x, float *y, int n)
{
    /* Бит 0 разделяет A и B, бит 1 разделяет B и C. */
    const int nx=m->nx, nq=m->nq;
    for (int t=0;t<n;++t) {
        float v[WIDTH]={0};
        v[NQ]=x[t];
        for (int k=0;k<nx;++k)
            v[NQ+1+k]=(4.f*s->history[k]-s->older[k])*(1.f/3.f);
        int start=0;
        if (split&1) {
            if (!solve(m,s,start,m->end_a,v)) return t;
            start=m->end_a;
        }
        if (split&2) {
            if (!solve(m,s,start,m->end_b,v)) return t;
            start=m->end_b;
        }
        if (!solve(m,s,start,nq,v)) return t;
        /* Восстановление по всем токам, включая последний блок. */
        for (int k=0;k<nx;++k) {
            s->older[k]=s->history[k];
            s->history[k]=dot(m->map[NQ+k],v,NQ+1+nx);
        }
        y[t]=dot(m->map[NQ+NX],v,NQ+1+nx);
        if (!isfinite(y[t])) return t;
    }
    return n;
}
