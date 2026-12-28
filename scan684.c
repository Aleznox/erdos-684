// f(n) for Erdos 684: least k with k-smooth part of C(n,k) > n^2.
// Incremental in k: C(n,k)=C(n,k-1)*(n-k+1)/k; exponents for p<k updated
// by factoring (n-k+1)/k via spf; when k is prime its exponent in C(n,k)
// is computed by Legendre. log u maintained in long double; min margin
// to threshold tracked (borderline cases reported).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#ifdef _OPENMP
#include <omp.h>
#endif
int *spf; double logp[4096];
int primes[1000], nprimes;
int is_composite_flag;
int vp_binom(int n,int k,int p){
    int e=0; long pp=p;
    while(pp<=n){ e += n/pp - k/pp - (n-k)/pp; if(pp>n/p)break; pp*=p; }
    return e;
}
// returns f(n) or -1 undefined; margin = |log u - 2 log n| at decision points min
int f_of_n(int n, long double *minmargin){
    if(n<2) return -1;
    double thresh=2.0*log((double)n);
    double logu=0;
    // exponents not needed except prime-k entry; logu updates via factors
    for(int k=2;k<=n;k++){
        int x=n-k+1;
        // multiply by smooth part (p<k, or p<=k if k composite same set; p=k handled separately)
        // factor x
        int t=x;
        while(t>1){int p=spf[t];int cnt=0;while(t%p==0){t/=p;cnt++;}
            if(p<k) logu+=cnt*logp[p];}
        t=k;
        while(t>1){int p=spf[t];int cnt=0;while(t%p==0){t/=p;cnt++;}
            if(p<k) logu-=cnt*logp[p];}
        if(spf[k]==k){ // k prime: add exponent of k in C(n,k)
            int e=vp_binom(n,k,k);
            logu+=e*logp[k];
        }
        double margin=fabs(logu-thresh);
        if(margin<*minmargin)*minmargin=margin; if(margin<1e-9){printf("BORDER n=%d k=%d logu=%.17g thresh=%.17g\n",n,k,logu,thresh);fflush(stdout);}
        if(logu>thresh) return k;
        // early stop: k beyond some bound? f(n) ~ O((log n)^2); cap k at 1000 for n<=1e8
        if(k>2000) return -2;
    }
    return -1;
}
int main(int argc,char**argv){
    int N=atoi(argv[1]);
    const char*outpath=argc>2?argv[2]:NULL;
    spf=malloc((N+1)*sizeof(int));
    for(int i=2;i<=N;i++){ if(!spf[i]){spf[i]=i; if((long)i*i<=N)for(long j=(long)i;j<=N;j+=i)if(!spf[j])spf[j]=i; } }
    spf[1]=1; for(int i=2;i<4096;i++)logp[i]=log((double)i);
    // fix spf for primes > sqrt: spf[i]=i already; composites got smallest factor? loop above may set larger first? i increasing, first setter is smallest prime factor. ok
    uint8_t *table=malloc(N+1);
    long double gmin=1e100L;
    int undef=0;
    #pragma omp parallel reduction(min:gmin) reduction(+:undef)
    {
        long double mm=1e100L;
        #pragma omp for schedule(dynamic,100000)
        for(int n=1;n<=N;n++){
            int f=f_of_n(n,&mm);
            if(f<0){table[n]=0;undef++;}
            else table[n]=(uint8_t)f;
        }
        if(mm<gmin)gmin=mm;
    }
    int maxf=0,argmax=0; double maxratio=0; int argratio=0;
    for(int n=2;n<=N;n++) if(table[n]){
        if(table[n]>maxf){maxf=table[n];argmax=n;}
        double r=table[n]/log((double)n);
        if(r>maxratio){maxratio=r;argratio=n;}
    }
    printf("N=%d maxf=%d first_at=%d maxratio=%.9f at n=%d f=%d undefined=%d minmargin=%.3Le\n",
           N,maxf,argmax,maxratio,argratio,table[argratio],undef,gmin);
    // records of f
    int cur=0; printf("f records:");
    for(int n=2;n<=N;n++) if(table[n]>cur){cur=table[n];printf(" %d@%d",cur,n);}
    printf("\n");
    if(outpath){FILE*f=fopen(outpath,"wb");fwrite(table+1,1,N,f);fclose(f);}
    return 0;
}
