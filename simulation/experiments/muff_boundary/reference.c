/* Шесть нелинейных напряжений и 13 состояний BDF2. Матрицы задаёт Python. */
#include <math.h>
#include <string.h>
enum { N = 6, S = 13, M = 3 + S + N, R = N + S + 2 };

static double dot(const double *a, const double *b, int n)
{
    double sum = 0;
    for (int j=0; j<n; ++j) sum += a[j]*b[j];
    return sum;
}

static double residual(const double a[R][M], const double *rhs, const double *q,
                       double *f, double *i, double *d)
{
    const double vt = .0258649;
    for (int j=0; j<N; ++j) {
        if (j==2 || j==3) {
            const double scale = vt*1.9;
            const double e = exp(q[j]/scale);
            i[j] = 2e-9*(e-1/e);
            d[j] = 2e-9*(e+1/e)/scale;
        } else {
            const double is = j==5 ? 12e-15 : 10.025e-15;
            double e = exp(q[j]/vt);
            i[j] = is*(e-1);
            d[j] = is*e/vt;
        }
    }
    double norm = 0;
    for (int j=0; j<N; ++j) {
        f[j] = q[j]-rhs[j]-dot(a[j]+M-N,i,N);
        if (!isfinite(f[j])) return INFINITY;
        norm = fmax(norm, fabs(f[j]));
    }
    return norm;
}

static int solve(const double a[R][M], const double *rhs, double *q, double *i, double *peak)
{
    double f[N], d[N];
    double norm = residual(a,rhs,q,f,i,d);
    for (int k=0; k<80; ++k) {
        if (norm < 1e-10) {
            *peak = fmax(*peak,norm);
            return 1;
        }
        double j[N][N+1], delta[N], trial[N];
        for (int r=0; r<N; ++r) {
            for (int c=0; c<N; ++c) j[r][c]=(r==c)-a[r][M-N+c]*d[c];
            j[r][N]=f[r];
        }
        for (int r=0; r<N; ++r) {
            int p=r;
            for (int t=r+1;t<N;++t) if (fabs(j[t][r])>fabs(j[p][r])) p=t;
            if (fabs(j[p][r])<1e-18) return 0;
            if (p!=r) for (int c=r;c<=N;++c) {
                double v=j[r][c]; j[r][c]=j[p][c]; j[p][c]=v;
            }
            for (int t=r+1;t<N;++t) {
                double l=j[t][r]/j[r][r];
                for (int c=r+1;c<=N;++c) j[t][c]-=l*j[r][c];
            }
        }
        for (int r=N-1;r>=0;--r)
            delta[r]=(j[r][N]-dot(j[r]+r+1,delta+r+1,N-r-1))/j[r][r];
        double next=INFINITY;
        for (double step=1;step>=1./65536;step*=.5) {
            for (int r=0;r<N;++r) trial[r]=q[r]-step*delta[r];
            next=residual(a,rhs,trial,f,i,d);
            if (next<norm) break;
        }
        if (!(next<norm)) return 0;
        norm=next;
        memcpy(q,trial,sizeof trial);
    }
    return 0;
}

int render(const double a[R][M], const double *dc, const float *x, int n, double *y, double *peak)
{
    double q[N], old[S], now[S], u[M]={1}, rhs[N];
    memcpy(q,dc,sizeof q);
    memcpy(now,dc+N,sizeof now);
    memcpy(old,now,sizeof now);
    double base=dc[N+S], prev=base;
    for (int k=0;k<n;++k) {
        u[1]=x[k]; u[2]=2*base-prev;
        for (int s=0;s<S;++s) u[3+s]=(4*now[s]-old[s])/3;
        for (int r=0;r<N;++r) rhs[r]=dot(a[r],u,M-N);
        if (!solve(a,rhs,q,u+M-N,peak)) return k;
        memcpy(old,now,sizeof old);
        for (int s=0;s<S;++s) now[s]=dot(a[N+s],u,M);
        prev=base;
        base=dot(a[N+S],u,M);
        y[k]=dot(a[N+S+1],u,M);
        if (!isfinite(y[k])) return k;
    }
    return n;
}
