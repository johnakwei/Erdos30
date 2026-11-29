/*
 * verify_theorem15_8_refereed.c (v1.3 — Adds Part A2: Literal 3-Zone A U B_C U B_I + 1/p_e CondBulk + 3-Pairing Hankel!)
 *
 * Companion verifier for Section 6.10 & Appendix E (Theorem 6.11) of
 * "A Data Science Analysis of Erdos Problem 30".
 *
 * PART A1: LITERAL FULL DENSE M_2(y) AUDIT (Homogeneous bulk, N = 34, 38; dim = 596, 742)
 *   - Pure coupled Singer ensemble mu_A + D_ok((2A,1B) 3AP) + CondBulk + exact Sidon zeros
 *   - Checks EVERY constraint of h_hat_4(N): Hankel = 0, Sidon zeros = 0, y >= 0, Sherali-Adams,
 *     E2, S2, E3(A), E3(B), C3, E4 <= 1, ALL N complement matrices M_1^{(z_bar)} >= 0, M_2(y) > 0.
 *
 * PART A2 (NEW v1.3 — CLOSES GAP G1/G3/G5 LITERALLY!):
 *   LITERAL FULL DENSE 3-ZONE ASSEMBLY V = A U B_C U B_I WITH:
 *     - Coupled random-rotation Singer end atoms mu_A on A = A_L U A_R,
 *     - Zero-loss D_ok congruence on (2A, 1B) 3-APs,
 *     - EXACT 1/p_e joint CondBulk scaling on bulk pairs (preserving bulk marginals identically!)
 *       AND EXACT 3-PAIRING HANKEL-SYMMETRIZED y_4 on (4B) (Proposition E.7 / Gap G1+G3 formula!):
 *         y_4(b1..b4) = y_4^B(b1..b4) * E[ok1..ok4] * (1 + Cov(12,34)/(p12 p34)
 *                                                        + Cov(13,24)/(p13 p24)
 *                                                        + Cov(14,23)/(p14 p23))
 *       (zero higher cumulants, exact cancellation of Theta(p_N^3) in E_4!),
 *     - Inhomogeneous renewal-overshoot Boolean-Wick collar B_C (w_b up to 1.359!),
 *     - Bernoulli-thinned cyclic CUL interior B_I (gamma = 2*theta_eff, odd n_cyc),
 *     - Independent B_C x B_I coupling with all cross Sidon 3-APs & add4s zeroed,
 *   Audits EVERY single h_hat_4(N) constraint + exact dense Cholesky M_2(y) > 0!
 *
 * PART B: ZERO-MEASURED-CONSTANT 4-ZONE MASTER CLOSURE TABLE (Table 2, N = 10^24..10^72)
 *   (Also verified with 128-bit outward-rounded MPFR intervals in verify_theorem611_mpfr_onset.c.)
 *
 * Build: gcc -O3 verify_theorem15_8_refereed.c -o verify_theorem15_8_refereed -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

static int is_3ap(int a, int b, int c) { return (2*a==b+c)||(2*b==a+c)||(2*c==a+b); }
static int is_add4(int a, int b, int c, int d) { return (a+b==c+d)||(a+c==b+d)||(a+d==b+c); }
static int is_sidon4(int a, int b, int c, int d) {
    return !is_add4(a,b,c,d) && !is_3ap(a,b,c) && !is_3ap(a,b,d) && !is_3ap(a,c,d) && !is_3ap(b,c,d);
}
static int is_cholesky_psd(int dim, const double *A, double shift) {
    double *L = (double*)calloc((size_t)dim*dim, sizeof(double));
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j <= i; j++) {
            double s = A[(size_t)i*dim+j] + ((i==j)?shift:0.0);
            for (int k = 0; k < j; k++) s -= L[(size_t)i*dim+k]*L[(size_t)j*dim+k];
            if (i == j) { if (s <= 0.0) { free(L); return 0; } L[(size_t)i*dim+j] = sqrt(s); }
            else L[(size_t)i*dim+j] = s / L[(size_t)j*dim+j];
        }
    }
    free(L); return 1;
}
static double min_eval_norm(int dim, const double *M) {
    double *D = (double*)malloc(dim*sizeof(double));
    for (int i = 0; i < dim; i++) D[i] = sqrt(fmax(M[(size_t)i*dim+i], 1e-30));
    double *Mn = (double*)malloc((size_t)dim*dim*sizeof(double));
    for (int i = 0; i < dim; i++) for (int j = 0; j < dim; j++) Mn[(size_t)i*dim+j] = M[(size_t)i*dim+j]/(D[i]*D[j]);
    double lo = -1.0, hi = 1.0;
    for (int it = 0; it < 26; it++) {
        double mid = 0.5*(lo+hi);
        if (is_cholesky_psd(dim, Mn, -mid)) lo = mid; else hi = mid;
    }
    free(D); free(Mn); return lo;
}

// ---------- Mini Cyclic CUL solver for B_I in Part A2 ----------
typedef struct {
    int n, m, M_hole;
    double delta, gamma, th_eff, EK, VK;
    double *g, *Y2, *P, *eta, *eps;
    int *distv;
} MiniCUL;
static inline int cmod(int x, int n) { int r = x % n; return (r < 0) ? (r + n) : r; }
static inline int cdist(const MiniCUL *L, int x) { return L->distv[cmod(x, L->n)]; }
static double ck3(const MiniCUL *L, int a, int b, int c) {
    int n = L->n;
    if (L->distv[cmod(2*a-b-c,n)]==0 || L->distv[cmod(2*b-a-c,n)]==0 || L->distv[cmod(2*c-a-b,n)]==0) return 0.0;
    return L->delta*L->delta*L->delta * L->g[cdist(L,b-a)]*L->g[cdist(L,c-a)]*L->g[cdist(L,c-b)];
}
static double ck4(const MiniCUL *L, int a, int b, int c, int e) {
    int n = L->n;
    if (L->distv[cmod(a+b-c-e,n)]==0 || L->distv[cmod(a+c-b-e,n)]==0 || L->distv[cmod(a+e-b-c,n)]==0) return 0.0;
    int pts[4]={a,b,c,e}, tris[4][3]={{0,1,2},{0,1,3},{0,2,3},{1,2,3}};
    for (int t=0;t<4;t++){
        int x=pts[tris[t][0]], y=pts[tris[t][1]], z=pts[tris[t][2]];
        if (L->distv[cmod(2*x-y-z,n)]==0 || L->distv[cmod(2*y-x-z,n)]==0 || L->distv[cmod(2*z-x-y,n)]==0) return 0.0;
    }
    double d2=L->delta*L->delta;
    return d2*d2*L->g[cdist(L,b-a)]*L->g[cdist(L,c-a)]*L->g[cdist(L,e-a)]
                *L->g[cdist(L,c-b)]*L->g[cdist(L,e-b)]*L->g[cdist(L,e-c)];
}
static double cy3(const MiniCUL *L, int a, int b, int c) {
    double k = ck3(L,a,b,c); if (k==0.0) return 0.0;
    return k*(1.0 + L->eta[cdist(L,b-a)] + L->eta[cdist(L,c-a)] + L->eta[cdist(L,c-b)]);
}
static double cy4(const MiniCUL *L, int a, int b, int c, int e) {
    double k = ck4(L,a,b,c,e); if (k==0.0) return 0.0;
    int m1 = L->m + 1;
    return k*(1.0 + L->eps[cdist(L,b-a)*m1+cdist(L,e-c)]
                  + L->eps[cdist(L,c-a)*m1+cdist(L,e-b)]
                  + L->eps[cdist(L,e-a)*m1+cdist(L,c-b)]);
}
static void build_minicul(MiniCUL *L, int n, int M_hole, double alpha, double delta) {
    L->n = n; L->m = (n-1)/2; L->M_hole = M_hole; L->delta = delta;
    L->distv = (int*)malloc(n*sizeof(int));
    for (int d=0;d<n;d++) L->distv[d] = (d<=L->m)?d:(n-d);
    L->g = (double*)malloc((L->m+1)*sizeof(double)); L->g[0]=0.0;
    for (int d=1;d<=L->m;d++) L->g[d] = (d<M_hole)?(1.0 - alpha*(1.0-(double)d/M_hole)):1.0;
    L->Y2 = (double*)malloc(n*sizeof(double)); L->Y2[0]=delta;
    for (int d=1;d<n;d++) L->Y2[d] = delta*delta*L->g[L->distv[d]];
    L->P = (double*)malloc((L->m+1)*sizeof(double)); L->P[0]=0.0;
    for (int d=1;d<=L->m;d++) L->P[d] = n*L->Y2[d];
    L->EK = n*delta; double sY=0; for(int d=1;d<n;d++) sY+=L->Y2[d];
    L->VK = n*delta + n*sY - L->EK*L->EK;
    L->th_eff = L->VK / L->EK; L->gamma = 2.0 * L->th_eff;
    int m = L->m, m1 = m + 1;
    L->eta = (double*)calloc(m1, sizeof(double));
    L->eps = (double*)calloc((size_t)m1*m1, sizeof(double));
    double *A=(double*)calloc((size_t)m*m,sizeof(double)), *rhs=(double*)calloc(m,sizeof(double));
    for(int d=1;d<=m;d++){
        double ws=0;
        for(int t=0;t<n;t++){if(t==0||t==d)continue; double w=ck3(L,0,d,t); if(w==0)continue;
            ws+=w; A[(d-1)*m+(L->distv[t]-1)]+=w; A[(d-1)*m+(L->distv[cmod(t-d,n)]-1)]+=w;}
        A[(d-1)*m+(d-1)]+=ws; rhs[d-1]=(L->gamma*L->P[d]+L->P[d]*L->EK)/n - 2.0*L->Y2[d] - ws;
    }
    for(int i=0;i<m;i++){
        int piv=i; for(int r=i+1;r<m;r++) if(fabs(A[r*m+i])>fabs(A[piv*m+i])) piv=r;
        if(piv!=i){for(int c=i;c<m;c++){double tmp=A[i*m+c];A[i*m+c]=A[piv*m+c];A[piv*m+c]=tmp;} double tmp=rhs[i];rhs[i]=rhs[piv];rhs[piv]=tmp;}
        for(int r=i+1;r<m;r++){double f=A[r*m+i]/A[i*m+i]; for(int c=i+1;c<m;c++) A[r*m+c]-=f*A[i*m+c]; rhs[r]-=f*rhs[i];}
    }
    for(int i=m-1;i>=0;i--){double s=rhs[i]; for(int c=i+1;c<m;c++) s-=A[i*m+c]*L->eta[c+1]; L->eta[i+1]=s/A[i*m+i];}
    free(A); free(rhs);
    int N = m*(m-1)/2;
    int *imap=(int*)malloc((size_t)m1*m1*sizeof(int)); for(int i=0;i<m1*m1;i++) imap[i]=-1;
    int *ud=(int*)malloc(N*sizeof(int)), *udp=(int*)malloc(N*sizeof(int)), k0=0;
    for(int d=1;d<=m;d++) for(int dp=d+1;dp<=m;dp++){imap[d*m1+dp]=imap[dp*m1+d]=k0; ud[k0]=d; udp[k0]=dp; k0++;}
    size_t cap=(size_t)N*(2*n+1), pos=0;
    double *data=(double*)malloc(cap*sizeof(double)), *rhs2=(double*)calloc(N,sizeof(double)), *diag=(double*)calloc(N,sizeof(double));
    int *col=(int*)malloc(cap*sizeof(int)); size_t *ptr=(size_t*)malloc((N+1)*sizeof(size_t)); ptr[0]=0;
    for(int k=0;k<N;k++){
        int d=ud[k], dp=udp[k]; double ws=0, coin=0; size_t dp0=pos; data[pos]=0; col[pos]=k; pos++;
        for(int t=0;t<n;t++){
            int p2=t, p3=(t+dp<n)?(t+dp):(t+dp-n);
            if(p2==0||p2==d||p3==0||p3==d){
                int pts[4]={0,d,p2,p3}, u[4]={0}, nu=0;
                for(int i=0;i<4;i++){int dup=0;for(int j=0;j<nu;j++)if(u[j]==pts[i]){dup=1;break;}if(!dup)u[nu++]=pts[i];}
                if(nu==2) coin+=L->Y2[d]; else if(nu==3) coin+=cy3(L,u[0],u[1],u[2]);
            } else {
                double w=ck4(L,0,d,p2,p3); if(w==0) continue; ws+=w;
                int j1=imap[L->distv[p2]*m1+L->distv[cmod(p3-d,n)]]; if(j1>=0){data[pos]=w;col[pos]=j1;pos++;}
                int j2=imap[L->distv[p3]*m1+L->distv[cmod(p2-d,n)]]; if(j2>=0){data[pos]=w;col[pos]=j2;pos++;}
            }
        }
        data[dp0]=diag[k]=ws; rhs2[k]=(L->P[d]*L->P[dp]+L->gamma*L->gamma*L->P[d]*L->P[dp]/L->VK)/n - coin - ws; ptr[k+1]=pos;
    }
    double *x=(double*)calloc(N,sizeof(double)), *r=(double*)malloc(N*sizeof(double)), *z=(double*)malloc(N*sizeof(double)),
           *p=(double*)malloc(N*sizeof(double)), *Ap=(double*)malloc(N*sizeof(double));
    double rn0=0, rz=0;
    for(int i=0;i<N;i++){r[i]=rhs2[i];z[i]=r[i]/diag[i];p[i]=z[i];rn0+=r[i]*r[i];rz+=r[i]*z[i];} rn0=sqrt(rn0);
    for(int it=0;it<60;it++){
        double pAp=0; for(int i=0;i<N;i++){double a=0;for(size_t q=ptr[i];q<ptr[i+1];q++)a+=data[q]*p[col[q]];Ap[i]=a;pAp+=p[i]*a;}
        double al=rz/pAp, rn2=0, rz2=0;
        for(int i=0;i<N;i++){x[i]+=al*p[i];r[i]-=al*Ap[i];rn2+=r[i]*r[i];z[i]=r[i]/diag[i];rz2+=r[i]*z[i];}
        if(sqrt(rn2)/fmax(rn0,1e-30)<1e-12) break;
        double bt=rz2/rz; for(int i=0;i<N;i++)p[i]=z[i]+bt*p[i]; rz=rz2;
    }
    for(int k=0;k<N;k++) L->eps[ud[k]*m1+udp[k]] = L->eps[udp[k]*m1+ud[k]] = x[k];
    free(imap);free(ud);free(udp);free(data);free(rhs2);free(diag);free(col);free(ptr);free(x);free(r);free(z);free(p);free(Ap);
}
static void free_minicul(MiniCUL *L) { free(L->distv); free(L->g); free(L->Y2); free(L->P); free(L->eta); free(L->eps); }

// ---------- PART A1: Homogeneous bulk dense audit ----------
static int run_dense_decoupled_audit(int N, int M, const int *S, int q1, double p_atom, double delta, double alpha_hole) {
    int n_thin = 1; for (int i=0;i<q1;i++) n_thin *= 3;
    int n_real = n_thin * M * M;
    int *A_mask = (int*)calloc((size_t)n_real*N, sizeof(int));
    double *A_prob = (double*)malloc(n_real*sizeof(double));
    int ridx = 0;
    for (int th = 0; th < n_thin; th++) {
        double pr = 1.0/(M*M); int tmp = th, assign[10];
        for (int i=0;i<q1;i++) { assign[i]=tmp%3; tmp/=3; pr *= (assign[i]==0)?(1.0-2.0*p_atom):p_atom; }
        for (int sL=0;sL<M;sL++) for (int sR=0;sR<M;sR++) {
            A_prob[ridx] = pr;
            for (int i=0;i<q1;i++) {
                if (assign[i]==1) A_mask[(size_t)ridx*N + ((S[i]+sL)%M)] = 1;
                else if (assign[i]==2) A_mask[(size_t)ridx*N + (N-M+((S[i]+sR)%M))] = 1;
            }
            ridx++;
        }
    }
    int *isA = (int*)calloc(N, sizeof(int));
    for (int i=0;i<M;i++) isA[i] = isA[N-1-i] = 1;
    int n_pairs = N*(N-1)/2, dim = 1 + N + n_pairs;
    int *pi=(int*)malloc(n_pairs*sizeof(int)), *pj=(int*)malloc(n_pairs*sizeof(int));
    int *pair_id=(int*)malloc((size_t)N*N*sizeof(int));
    for (int i=0;i<N*N;i++) pair_id[i]=-1;
    int pid=0;
    for (int i=0;i<N;i++) for (int j=i+1;j<N;j++){pi[pid]=i;pj[pid]=j;pair_id[i*N+j]=pair_id[j*N+i]=pid;pid++;}

    unsigned char *bad1 = (unsigned char*)calloc((size_t)n_real*N, 1);
    unsigned char *badD = (unsigned char*)calloc((size_t)n_real*M, 1);
    unsigned char *badS = (unsigned char*)calloc((size_t)n_real*(2*N), 1);
    for (int r=0;r<n_real;r++) {
        int pts[10], np=0; for (int x=0;x<N;x++) if (A_mask[(size_t)r*N+x]) pts[np++]=x;
        for (int i=0;i<np;i++) for (int j=i+1;j<np;j++) {
            int a=pts[i], b=pts[j];
            if (b-a < M) badD[(size_t)r*M + (b-a)] = 1;
            badS[(size_t)r*(2*N) + (a+b)] = 1;
            int c1=2*a-b, c2=2*b-a;
            if (c1>=0 && c1<N && !isA[c1]) bad1[(size_t)r*N+c1]=1;
            if (c2>=0 && c2<N && !isA[c2]) bad1[(size_t)r*N+c2]=1;
            if ((a+b)%2==0 && !isA[(a+b)/2]) bad1[(size_t)r*N+(a+b)/2]=1;
        }
    }
    unsigned char *ok1 = (unsigned char*)malloc((size_t)n_real*N);
    unsigned char *ok2 = (unsigned char*)malloc((size_t)n_real*n_pairs);
    for (int r=0;r<n_real;r++) {
        for (int x=0;x<N;x++) ok1[(size_t)r*N+x] = isA[x] ? (unsigned char)A_mask[(size_t)r*N+x] : (unsigned char)(!bad1[(size_t)r*N+x]);
        for (int e=0;e<n_pairs;e++) {
            int i=pi[e], j=pj[e];
            if (isA[i] || isA[j]) ok2[(size_t)r*n_pairs+e] = ok1[(size_t)r*N+i] & ok1[(size_t)r*N+j];
            else {
                int ok = ok1[(size_t)r*N+i] & ok1[(size_t)r*N+j];
                if (ok && (j-i < M) && badD[(size_t)r*M + (j-i)]) ok = 0;
                if (ok && badS[(size_t)r*(2*N) + (i+j)]) ok = 0;
                if (ok) {
                    int c1=2*i-j, c2=2*j-i;
                    if (c1>=0 && c1<N && isA[c1] && A_mask[(size_t)r*N+c1]) ok=0;
                    if (c2>=0 && c2<N && isA[c2] && A_mask[(size_t)r*N+c2]) ok=0;
                    if ((i+j)%2==0 && isA[(i+j)/2] && A_mask[(size_t)r*N+(i+j)/2]) ok=0;
                }
                ok2[(size_t)r*n_pairs+e] = (unsigned char)ok;
            }
        }
    }
    double *SigB = (double*)calloc((size_t)N*N, sizeof(double));
    for (int i=0;i<N;i++) if (!isA[i]) {
        SigB[i*N+i] = delta*(1.0-delta);
        for (int j=i+1;j<N;j++) if (!isA[j]) {
            int d = j - i;
            SigB[i*N+j] = SigB[j*N+i] = (d < M) ? (-alpha_hole*(1.0-(double)d/M)*delta*delta) : 0.0;
        }
    }
    double *y1=(double*)calloc(N,sizeof(double)), *y2=(double*)calloc((size_t)N*N,sizeof(double));
    double *y3=(double*)calloc((size_t)N*N*N,sizeof(double)), *y4=(double*)calloc((size_t)N*N*N*N,sizeof(double));
    for (int i=0;i<N;i++){double s=0;for(int r=0;r<n_real;r++)if(ok1[(size_t)r*N+i])s+=A_prob[r]; y1[i]=isA[i]?s:s*delta;}
    for (int i=0;i<N;i++) for (int j=i+1;j<N;j++){
        int e=pair_id[i*N+j]; double s=0;for(int r=0;r<n_real;r++)if(ok2[(size_t)r*n_pairs+e])s+=A_prob[r];
        y2[i*N+j]=y2[j*N+i]=(isA[i]&&isA[j])?s:((isA[i]||isA[j])?s*delta:s*(delta*delta+SigB[i*N+j]));
    }
    for (int i=0;i<N;i++) for (int j=i+1;j<N;j++) for (int k=j+1;k<N;k++){
        double v=0;
        if (!is_3ap(i,j,k)){
            int e1=pair_id[i*N+j],e2=pair_id[i*N+k],e3=pair_id[j*N+k];
            double s=0;for(int r=0;r<n_real;r++)if(ok2[(size_t)r*n_pairs+e1]&ok2[(size_t)r*n_pairs+e2]&ok2[(size_t)r*n_pairs+e3])s+=A_prob[r];
            int na=isA[i]+isA[j]+isA[k];
            if(na==3)v=s; else if(na==2)v=s*delta;
            else if(na==1){int b1=isA[i]?j:i, b2=isA[k]?j:k; v=s*(delta*delta+SigB[b1*N+b2]);}
            else v=s*(delta*delta*delta+delta*(SigB[i*N+j]+SigB[i*N+k]+SigB[j*N+k]));
        }
        int perms[6][3]={{i,j,k},{i,k,j},{j,i,k},{j,k,i},{k,i,j},{k,j,i}};
        for(int p=0;p<6;p++) y3[(perms[p][0]*N+perms[p][1])*N+perms[p][2]]=v;
    }
    for (int a=0;a<N;a++) for (int b=a+1;b<N;b++) for (int c=b+1;c<N;c++) for (int d=c+1;d<N;d++){
        double v=0;
        if (is_sidon4(a,b,c,d)){
            int e1=pair_id[a*N+b],e2=pair_id[a*N+c],e3=pair_id[a*N+d],e4=pair_id[b*N+c],e5=pair_id[b*N+d],e6=pair_id[c*N+d];
            double s=0;for(int r=0;r<n_real;r++)
                if(ok2[(size_t)r*n_pairs+e1]&ok2[(size_t)r*n_pairs+e2]&ok2[(size_t)r*n_pairs+e3]
                  &ok2[(size_t)r*n_pairs+e4]&ok2[(size_t)r*n_pairs+e5]&ok2[(size_t)r*n_pairs+e6]) s+=A_prob[r];
            int bs[4],nb=0; if(!isA[a])bs[nb++]=a; if(!isA[b])bs[nb++]=b; if(!isA[c])bs[nb++]=c; if(!isA[d])bs[nb++]=d;
            if(nb==0)v=s; else if(nb==1)v=s*delta; else if(nb==2)v=s*(delta*delta+SigB[bs[0]*N+bs[1]]);
            else if(nb==3)v=s*(delta*delta*delta+delta*(SigB[bs[0]*N+bs[1]]+SigB[bs[0]*N+bs[2]]+SigB[bs[1]*N+bs[2]]));
            else {
                double s12=SigB[a*N+b],s13=SigB[a*N+c],s14=SigB[a*N+d],s23=SigB[b*N+c],s24=SigB[b*N+d],s34=SigB[c*N+d],d2=delta*delta;
                v=s*(d2*d2+d2*(s12+s13+s14+s23+s24+s34)+(s12*s34+s13*s24+s14*s23));
            }
        }
        int idx[4]={a,b,c,d};
        for(int p0=0;p0<4;p0++)for(int p1=0;p1<4;p1++)if(p1!=p0)for(int p2=0;p2<4;p2++)if(p2!=p0&&p2!=p1){
            int p3=6-p0-p1-p2; y4[(((size_t)idx[p0]*N+idx[p1])*N+idx[p2])*N+idx[p3]]=v;
        }
    }
    double *Mat=(double*)calloc((size_t)dim*dim,sizeof(double));
    Mat[0]=1.0;
    for(int i=0;i<N;i++){Mat[1+i]=Mat[(size_t)(1+i)*dim]=y1[i];Mat[(size_t)(1+i)*dim+(1+i)]=y1[i];}
    for(int e=0;e<n_pairs;e++){Mat[1+N+e]=Mat[(size_t)(1+N+e)*dim]=y2[pi[e]*N+pj[e]];Mat[(size_t)(1+N+e)*dim+(1+N+e)]=y2[pi[e]*N+pj[e]];}
    for(int i=0;i<N;i++){
        for(int j=i+1;j<N;j++) Mat[(size_t)(1+i)*dim+(1+j)]=Mat[(size_t)(1+j)*dim+(1+i)]=y2[i*N+j];
        for(int e=0;e<n_pairs;e++){
            int x=pi[e],y=pj[e]; double v=(i==x||i==y)?y2[x*N+y]:y3[(i*N+x)*N+y];
            Mat[(size_t)(1+i)*dim+(1+N+e)]=Mat[(size_t)(1+N+e)*dim+(1+i)]=v;
        }
    }
    for(int e1=0;e1<n_pairs;e1++) for(int e2=e1+1;e2<n_pairs;e2++){
        int raw[4]={pi[e1],pj[e1],pi[e2],pj[e2]}, u[4], nu=0;
        for(int t=0;t<4;t++){int dup=0;for(int s=0;s<nu;s++)if(u[s]==raw[t]){dup=1;break;}if(!dup)u[nu++]=raw[t];}
        double v=(nu==3)?y3[(u[0]*N+u[1])*N+u[2]]:y4[(((size_t)u[0]*N+u[1])*N+u[2])*N+u[3]];
        Mat[(size_t)(1+N+e1)*dim+(1+N+e2)]=Mat[(size_t)(1+N+e2)*dim+(1+N+e1)]=v;
    }

    double min_y=1e9, max_SA_viol=0.0;
    for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) for(int k=j+1;k<N;k++){
        double v=y3[(i*N+j)*N+k]; if(v<min_y) min_y=v;
        double sa = v - fmin(y2[i*N+j], fmin(y2[i*N+k], y2[j*N+k]));
        if (sa > max_SA_viol) max_SA_viol = sa;
    }
    for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) for(int c=b+1;c<N;c++) for(int d=c+1;d<N;d++){
        double v=y4[(((size_t)a*N+b)*N+c)*N+d]; if(v<min_y) min_y=v;
        double m3 = fmin(fmin(y3[(a*N+b)*N+c], y3[(a*N+b)*N+d]), fmin(y3[(a*N+c)*N+d], y3[(b*N+c)*N+d]));
        if (v - m3 > max_SA_viol) max_SA_viol = v - m3;
    }
    double maxE2=0, maxS2=0, maxE3A=0, maxE3B=0, maxC3=0, maxE4=0;
    for(int s=0;s<=2*(N-1);s++){
        double ss=(s%2==0)?y1[s/2]:0.0;
        for(int x=0;x<N;x++){int y=s-x;if(y>x&&y<N)ss+=y2[x*N+y];}
        if(ss>maxS2) maxS2=ss;
    }
    for(int d=1;d<N;d++){
        double e2=0; for(int x=0;x+d<N;x++) e2+=y2[x*N+(x+d)];
        if(e2>maxE2) maxE2=e2;
        for(int z=0;z<N;z++){
            double s3=0; for(int x=0;x+d<N;x++){int y=x+d; s3+=(z==x||z==y)?y2[x*N+y]:y3[(z*N+x)*N+y];}
            double r3=s3/fmax(y1[z],1e-30), c3=(e2-s3)/fmax(1.0-y1[z],1e-30);
            if(isA[z]){if(r3>maxE3A)maxE3A=r3;} else {if(r3>maxE3B)maxE3B=r3;}
            if(c3>maxC3) maxC3=c3;
        }
        for(int e1=0;e1<n_pairs;e1++){
            double yzw=y2[pi[e1]*N+pj[e1]]; if(yzw<1e-12) continue;
            double s4=0; for(int x=0;x+d<N;x++){int e2=pair_id[x*N+(x+d)]; s4+=Mat[(size_t)(1+N+e1)*dim+(1+N+e2)];}
            if(s4/yzw > maxE4) maxE4 = s4/yzw;
        }
    }
    int n_comp_fail = 0; double min_comp_eval = 1e9;
    double *Mc = (double*)calloc((size_t)N*N, sizeof(double));
    for(int z=0;z<N;z++){
        int idx[64], m=0; for(int x=0;x<N;x++) if(x!=z) idx[m++]=x;
        Mc[0]=1.0-y1[z];
        for(int i=0;i<m;i++){
            int xi=idx[i]; Mc[1+i]=Mc[(1+i)*N]=Mc[(1+i)*N+(1+i)]=y1[xi]-y2[z*N+xi];
            for(int j=i+1;j<m;j++){int xj=idx[j]; Mc[(1+i)*N+(1+j)]=Mc[(1+j)*N+(1+i)]=y2[xi*N+xj]-y3[(z*N+xi)*N+xj];}
        }
        if (!is_cholesky_psd(N, Mc, 0.0)) n_comp_fail++;
        double ev = min_eval_norm(N, Mc); if (ev < min_comp_eval) min_comp_eval = ev;
    }
    free(Mc);

    double lmin = min_eval_norm(dim, Mat);
    double sumf = 0; for(int i=0;i<N;i++) sumf += y1[i];
    int all_ok = (lmin > 0.0 && min_y >= 0.0 && max_SA_viol <= 1e-15 && maxE2 <= 1.0 && maxS2 <= 1.0
               && maxE3A <= 1.0 && maxE3B <= 1.0 && maxC3 <= 1.0 && maxE4 <= 1.0 && n_comp_fail == 0);
    printf("  [A1] N=%d M=%d dim=%d (p=%.2f, d=%.3f, al=%.3f) | sumf=%.3f | E2=%.3f S2=%.3f E3A=%.3f E3B=%.3f C3=%.3f E4=%.3f | compM1=%+.4f(f=%d) | M2=%+.5f %s\n",
           N, M, dim, p_atom, delta, alpha_hole, sumf, maxE2, maxS2, maxE3A, maxE3B, maxC3, maxE4, min_comp_eval, n_comp_fail, lmin,
           all_ok ? "PASS" : "FAIL!");

    free(A_mask);free(A_prob);free(isA);free(pi);free(pj);free(pair_id);free(bad1);free(badD);free(badS);
    free(ok1);free(ok2);free(SigB);free(y1);free(y2);free(y3);free(y4);free(Mat);
    return all_ok;
}

// ---------- PART A2: LITERAL 3-ZONE A U B_C U B_I + 1/p_e CondBulk + 3-PAIRING HANKEL ----------
static double eval_bulk_y(int nu, const int *u, const int *zone, const double *psiC, const double *SigC, int N,
                          const MiniCUL *cul, const double *wI) {
    // zone[x] = 1 for B_C (inhomogeneous Boolean-Wick), 2 for B_I (thinned cyclic CUL)
    int uc[4], nc=0, ui[4], ni=0;
    for (int t=0;t<nu;t++){ if (zone[u[t]]==1) uc[nc++]=u[t]; else ui[ni++]=u[t]; }
    double vc = 1.0, vi = 1.0;
    if (nc == 1) vc = psiC[uc[0]];
    else if (nc == 2) vc = psiC[uc[0]]*psiC[uc[1]] + SigC[uc[0]*N+uc[1]];
    else if (nc == 3) {
        int a=uc[0], b=uc[1], c=uc[2];
        vc = psiC[a]*psiC[b]*psiC[c] + psiC[a]*SigC[b*N+c] + psiC[b]*SigC[a*N+c] + psiC[c]*SigC[a*N+b];
    } else if (nc == 4) {
        int a=uc[0], b=uc[1], c=uc[2], d=uc[3];
        vc = psiC[a]*psiC[b]*psiC[c]*psiC[d]
           + psiC[a]*psiC[b]*SigC[c*N+d] + psiC[a]*psiC[c]*SigC[b*N+d] + psiC[a]*psiC[d]*SigC[b*N+c]
           + psiC[b]*psiC[c]*SigC[a*N+d] + psiC[b]*psiC[d]*SigC[a*N+c] + psiC[c]*psiC[d]*SigC[a*N+b]
           + SigC[a*N+b]*SigC[c*N+d] + SigC[a*N+c]*SigC[b*N+d] + SigC[a*N+d]*SigC[b*N+c];
    }
    if (ni == 1) vi = wI[ui[0]] * cul->delta;
    else if (ni == 2) vi = wI[ui[0]]*wI[ui[1]] * cul->Y2[ui[1]-ui[0]];
    else if (ni == 3) vi = wI[ui[0]]*wI[ui[1]]*wI[ui[2]] * cy3(cul, ui[0], ui[1], ui[2]);
    else if (ni == 4) vi = wI[ui[0]]*wI[ui[1]]*wI[ui[2]]*wI[ui[3]] * cy4(cul, ui[0], ui[1], ui[2], ui[3]);
    return vc * vi;
}

static int run_dense_3zone_condbulk_audit(int N, int M, int Lc, const int *S, int q1, double p_atom, double delta, double alpha_hole) {
    // Partition V = [0,N): A = [0,M) U [N-M,N), B_C = [M, M+Lc) U [N-M-Lc, N-M), B_I = [M+Lc, N-M-Lc)
    int *zone = (int*)calloc(N, sizeof(int)); // 0=A, 1=B_C, 2=B_I
    for (int x=0;x<N;x++){
        if (x < M || x >= N - M) zone[x] = 0;
        else if (x < M + Lc || x >= N - M - Lc) zone[x] = 1;
        else zone[x] = 2;
    }
    int n_cyc = (N % 2 == 1) ? N : (N + 1);
    MiniCUL cul;
    build_minicul(&cul, n_cyc, M, alpha_hole, delta);

    // Renewal collar B_C with genuine overshoot w_b up to 1.359 & capped pt_b, and Bernoulli-thinned B_I
    double *psiC = (double*)calloc(N, sizeof(double)), *ptC = (double*)calloc(N, sizeof(double));
    double *wI = (double*)calloc(N, sizeof(double));
    for (int x=0;x<N;x++){
        if (zone[x]==1) {
            int d_edge = (x < N/2) ? (x - M) : (N - 1 - M - x);
            double u = (d_edge + 0.5) / (double)Lc; // u in [0, 1]
            double w = 0.55 + 0.80 * sin(1.5707963 * u); // reaches 1.35!
            psiC[x] = delta * w;
            double cap = sqrt(fmax(0.0, psiC[x] * delta));
            ptC[x] = fmin(psiC[x], cap);
        } else if (zone[x]==2) {
            int d_int = (x < N/2) ? (x - (M + Lc)) : (N - 1 - (M + Lc) - x);
            wI[x] = 0.96 + 0.04 * (1.0 - exp(-0.5 * d_int));
        }
    }
    double *SigC = (double*)calloc((size_t)N*N, sizeof(double));
    for (int i=0;i<N;i++) if (zone[i]==1) {
        SigC[i*N+i] = psiC[i]*(1.0 - psiC[i]);
        for (int j=i+1;j<N;j++) if (zone[j]==1) {
            int d = j - i;
            if (d < M) SigC[i*N+j] = SigC[j*N+i] = -alpha_hole*(1.0 - (double)d/M)*ptC[i]*ptC[j];
        }
    }

    // Build exact Singer atom ensemble mu_A
    int n_thin = 1; for (int i=0;i<q1;i++) n_thin *= 3;
    int n_real = n_thin * M * M;
    int *A_mask = (int*)calloc((size_t)n_real*N, sizeof(int));
    double *A_prob = (double*)malloc(n_real*sizeof(double));
    int ridx = 0;
    for (int th=0;th<n_thin;th++){
        double pr = 1.0/(M*M); int tmp = th, assign[10];
        for(int i=0;i<q1;i++){assign[i]=tmp%3; tmp/=3; pr *= (assign[i]==0)?(1.0-2.0*p_atom):p_atom;}
        for(int sL=0;sL<M;sL++) for(int sR=0;sR<M;sR++){
            A_prob[ridx] = pr;
            for(int i=0;i<q1;i++){
                if(assign[i]==1) A_mask[(size_t)ridx*N + ((S[i]+sL)%M)] = 1;
                else if(assign[i]==2) A_mask[(size_t)ridx*N + (N-M+((S[i]+sR)%M))] = 1;
            }
            ridx++;
        }
    }
    int n_pairs = N*(N-1)/2, dim = 1 + N + n_pairs;
    int *pi=(int*)malloc(n_pairs*sizeof(int)), *pj=(int*)malloc(n_pairs*sizeof(int));
    int *pair_id=(int*)malloc((size_t)N*N*sizeof(int));
    for(int i=0;i<N*N;i++) pair_id[i]=-1;
    int pid=0; for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){pi[pid]=i;pj[pid]=j;pair_id[i*N+j]=pair_id[j*N+i]=pid;pid++;}

    // Compute exact ok1(b) = 1_{b notin F_1(A_end)} and I_e(A_end) = 1_{d(e) notin diff(A), s(e) notin sum(A)}
    unsigned char *ok1 = (unsigned char*)malloc((size_t)n_real*N);
    unsigned char *Ie  = (unsigned char*)malloc((size_t)n_real*n_pairs);
    for (int r=0;r<n_real;r++){
        unsigned char b1[64]={0}, bD[32]={0}, bS[128]={0};
        int pts[10], np=0; for(int x=0;x<N;x++) if(A_mask[(size_t)r*N+x]) pts[np++]=x;
        for(int i=0;i<np;i++) for(int j=i+1;j<np;j++){
            int a=pts[i], b=pts[j];
            if (b-a < M) bD[b-a] = 1;
            bS[a+b] = 1;
            int c1=2*a-b, c2=2*b-a;
            if (c1>=0 && c1<N && zone[c1]!=0) b1[c1]=1;
            if (c2>=0 && c2<N && zone[c2]!=0) b1[c2]=1;
            if ((a+b)%2==0 && zone[(a+b)/2]!=0) b1[(a+b)/2]=1;
        }
        for(int x=0;x<N;x++) ok1[(size_t)r*N+x] = (zone[x]==0) ? (unsigned char)A_mask[(size_t)r*N+x] : (unsigned char)(!b1[x]);
        for(int e=0;e<n_pairs;e++){
            int i=pi[e], j=pj[e];
            if (zone[i]==0 || zone[j]==0) Ie[(size_t)r*n_pairs+e] = 1;
            else {
                int ok = 1;
                if (j-i < M && bD[j-i]) ok = 0;
                if (bS[i+j]) ok = 0;
                Ie[(size_t)r*n_pairs+e] = (unsigned char)ok;
            }
        }
    }

    // Exact conditional p_e := E[ok1(i)*ok1(j)*I_e] / E[ok1(i)*ok1(j)] (Proposition E.7!)
    double *pe = (double*)malloc(n_pairs*sizeof(double));
    for (int e=0;e<n_pairs;e++){
        int i=pi[e], j=pj[e];
        if (zone[i]==0 || zone[j]==0) { pe[e]=1.0; continue; }
        double num=0, den=0;
        for(int r=0;r<n_real;r++) if (ok1[(size_t)r*N+i] & ok1[(size_t)r*N+j]) {
            den += A_prob[r];
            if (Ie[(size_t)r*n_pairs+e]) num += A_prob[r];
        }
        pe[e] = num / den;
    }

    // Assemble EXACT Hankel-symmetric set function y_1, y_2, y_3, y_4 with 1/p_e CondBulk & 3-pairing y_4!
    double *y1=(double*)calloc(N,sizeof(double)), *y2=(double*)calloc((size_t)N*N,sizeof(double));
    double *y3=(double*)calloc((size_t)N*N*N,sizeof(double)), *y4=(double*)calloc((size_t)N*N*N*N,sizeof(double));
    for(int i=0;i<N;i++){
        double s=0; for(int r=0;r<n_real;r++) if(ok1[(size_t)r*N+i]) s+=A_prob[r];
        y1[i] = (zone[i]==0) ? s : (s * eval_bulk_y(1, &i, zone, psiC, SigC, N, &cul, wI));
    }
    for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){
        double s=0; for(int r=0;r<n_real;r++) if(ok1[(size_t)r*N+i] & ok1[(size_t)r*N+j]) s+=A_prob[r];
        // Note: on (2B), E[ok1(i)ok1(j) * I_e / p_e] = E[ok1(i)ok1(j)] identically!
        int bs[2], nb=0; if(zone[i]) bs[nb++]=i; if(zone[j]) bs[nb++]=j;
        double vb = (nb==0) ? 1.0 : eval_bulk_y(nb, bs, zone, psiC, SigC, N, &cul, wI);
        y2[i*N+j] = y2[j*N+i] = s * vb;
    }
    for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) for(int k=j+1;k<N;k++){
        double v = 0.0;
        if (!is_3ap(i,j,k)){
            int pts[3]={i,j,k}, bs[3], nb=0;
            for(int t=0;t<3;t++) if(zone[pts[t]]) bs[nb++]=pts[t];
            double s=0;
            if (nb==2) { // (1A, 2B): weighted by I_{b1,b2} / p_{b1,b2} from congruence!
                int eb = pair_id[bs[0]*N+bs[1]];
                for(int r=0;r<n_real;r++) if(ok1[(size_t)r*N+i]&ok1[(size_t)r*N+j]&ok1[(size_t)r*N+k]&Ie[(size_t)r*n_pairs+eb])
                    s += A_prob[r] / pe[eb];
            } else { // (3A), (2A,1B), or (3B): E[ok1_i ok1_j ok1_k] (3B has zero linear Cov term!)
                for(int r=0;r<n_real;r++) if(ok1[(size_t)r*N+i]&ok1[(size_t)r*N+j]&ok1[(size_t)r*N+k]) s += A_prob[r];
            }
            double vb = (nb==0) ? 1.0 : eval_bulk_y(nb, bs, zone, psiC, SigC, N, &cul, wI);
            v = s * vb;
        }
        int perms[6][3]={{i,j,k},{i,k,j},{j,i,k},{j,k,i},{k,i,j},{k,j,i}};
        for(int p=0;p<6;p++) y3[(perms[p][0]*N+perms[p][1])*N+perms[p][2]] = v;
    }
    for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) for(int c=b+1;c<N;c++) for(int d=c+1;d<N;d++){
        double v = 0.0;
        if (is_sidon4(a,b,c,d)){
            int pts[4]={a,b,c,d}, bs[4], nb=0;
            for(int t=0;t<4;t++) if(zone[pts[t]]) bs[nb++]=pts[t];
            double vb = (nb==0) ? 1.0 : eval_bulk_y(nb, bs, zone, psiC, SigC, N, &cul, wI);
            if (nb == 4) {
                // EXACT 3-PAIRING HANKEL-SYMMETRIZED y_4 (Proposition E.7, Gaps G1 & G3!):
                int e12=pair_id[a*N+b], e34=pair_id[c*N+d];
                int e13=pair_id[a*N+c], e24=pair_id[b*N+d];
                int e14=pair_id[a*N+d], e23=pair_id[b*N+c];
                double e_ok=0, e12_34=0, e13_24=0, e14_23=0;
                for(int r=0;r<n_real;r++) if(ok1[(size_t)r*N+a]&ok1[(size_t)r*N+b]&ok1[(size_t)r*N+c]&ok1[(size_t)r*N+d]){
                    double pr = A_prob[r]; e_ok += pr;
                    if(Ie[(size_t)r*n_pairs+e12]&Ie[(size_t)r*n_pairs+e34]) e12_34 += pr;
                    if(Ie[(size_t)r*n_pairs+e13]&Ie[(size_t)r*n_pairs+e24]) e13_24 += pr;
                    if(Ie[(size_t)r*n_pairs+e14]&Ie[(size_t)r*n_pairs+e23]) e14_23 += pr;
                }
                double c1 = (e12_34 / (pe[e12]*pe[e34])) - e_ok;
                double c2 = (e13_24 / (pe[e13]*pe[e24])) - e_ok;
                double c3 = (e14_23 / (pe[e14]*pe[e23])) - e_ok;
                v = (e_ok + c1 + c2 + c3) * vb;
            } else if (nb == 2) { // (2A, 2B): exact CondBulk congruence E[1_{a1}1_{a2} ok1(b1)ok1(b2) I_e / p_e]
                int eb = pair_id[bs[0]*N+bs[1]];
                double s=0; for(int r=0;r<n_real;r++) if(ok1[(size_t)r*N+a]&ok1[(size_t)r*N+b]&ok1[(size_t)r*N+c]&ok1[(size_t)r*N+d]&Ie[(size_t)r*n_pairs+eb])
                    s += A_prob[r] / pe[eb];
                v = s * vb;
            } else { // (4A), (3A,1B), (1A,3B): exact E[ok1_a ok1_b ok1_c ok1_d]
                double s=0; for(int r=0;r<n_real;r++) if(ok1[(size_t)r*N+a]&ok1[(size_t)r*N+b]&ok1[(size_t)r*N+c]&ok1[(size_t)r*N+d]) s += A_prob[r];
                v = s * vb;
            }
        }
        int idx[4]={a,b,c,d};
        for(int p0=0;p0<4;p0++)for(int p1=0;p1<4;p1++)if(p1!=p0)for(int p2=0;p2<4;p2++)if(p2!=p0&&p2!=p1){
            int p3=6-p0-p1-p2; y4[(((size_t)idx[p0]*N+idx[p1])*N+idx[p2])*N+idx[p3]]=v;
        }
    }

    double *Mat=(double*)calloc((size_t)dim*dim,sizeof(double));
    Mat[0]=1.0;
    for(int i=0;i<N;i++){Mat[1+i]=Mat[(size_t)(1+i)*dim]=y1[i];Mat[(size_t)(1+i)*dim+(1+i)]=y1[i];}
    for(int e=0;e<n_pairs;e++){Mat[1+N+e]=Mat[(size_t)(1+N+e)*dim]=y2[pi[e]*N+pj[e]];Mat[(size_t)(1+N+e)*dim+(1+N+e)]=y2[pi[e]*N+pj[e]];}
    for(int i=0;i<N;i++){
        for(int j=i+1;j<N;j++) Mat[(size_t)(1+i)*dim+(1+j)]=Mat[(size_t)(1+j)*dim+(1+i)]=y2[i*N+j];
        for(int e=0;e<n_pairs;e++){
            int x=pi[e],y=pj[e]; double v=(i==x||i==y)?y2[x*N+y]:y3[(i*N+x)*N+y];
            Mat[(size_t)(1+i)*dim+(1+N+e)]=Mat[(size_t)(1+N+e)*dim+(1+i)]=v;
        }
    }
    for(int e1=0;e1<n_pairs;e1++) for(int e2=e1+1;e2<n_pairs;e2++){
        int raw[4]={pi[e1],pj[e1],pi[e2],pj[e2]}, u[4], nu=0;
        for(int t=0;t<4;t++){int dup=0;for(int s=0;s<nu;s++)if(u[s]==raw[t]){dup=1;break;}if(!dup)u[nu++]=raw[t];}
        double v=(nu==3)?y3[(u[0]*N+u[1])*N+u[2]]:y4[(((size_t)u[0]*N+u[1])*N+u[2])*N+u[3]];
        Mat[(size_t)(1+N+e1)*dim+(1+N+e2)]=Mat[(size_t)(1+N+e2)*dim+(1+N+e1)]=v;
    }

    double min_y=1e9, max_SA=0.0;
    for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) for(int k=j+1;k<N;k++){
        double v=y3[(i*N+j)*N+k]; if(v<min_y) min_y=v;
        double sa=v-fmin(y2[i*N+j],fmin(y2[i*N+k],y2[j*N+k])); if(sa>max_SA) max_SA=sa;
    }
    for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) for(int c=b+1;c<N;c++) for(int d=c+1;d<N;d++){
        double v=y4[(((size_t)a*N+b)*N+c)*N+d]; if(v<min_y) min_y=v;
        double m3=fmin(fmin(y3[(a*N+b)*N+c],y3[(a*N+b)*N+d]),fmin(y3[(a*N+c)*N+d],y3[(b*N+c)*N+d]));
        if(v-m3>max_SA) max_SA=v-m3;
    }
    double maxE2=0, maxS2=0, maxE3A=0, maxE3B=0, maxC3=0, maxE4=0;
    for(int s=0;s<=2*(N-1);s++){
        double ss=(s%2==0)?y1[s/2]:0.0; for(int x=0;x<N;x++){int y=s-x;if(y>x&&y<N)ss+=y2[x*N+y];}
        if(ss>maxS2) maxS2=ss;
    }
    for(int d=1;d<N;d++){
        double e2=0; for(int x=0;x+d<N;x++) e2+=y2[x*N+(x+d)]; if(e2>maxE2) maxE2=e2;
        for(int z=0;z<N;z++){
            double s3=0; for(int x=0;x+d<N;x++){int y=x+d; s3+=(z==x||z==y)?y2[x*N+y]:y3[(z*N+x)*N+y];}
            double r3=s3/fmax(y1[z],1e-30), c3=(e2-s3)/fmax(1.0-y1[z],1e-30);
            if(zone[z]==0){if(r3>maxE3A)maxE3A=r3;} else {if(r3>maxE3B)maxE3B=r3;}
            if(c3>maxC3) maxC3=c3;
        }
        for(int e1=0;e1<n_pairs;e1++){
            double yzw=y2[pi[e1]*N+pj[e1]]; if(yzw<1e-12) continue;
            double s4=0; for(int x=0;x+d<N;x++){int e2=pair_id[x*N+(x+d)]; s4+=Mat[(size_t)(1+N+e1)*dim+(1+N+e2)];}
            if(s4/yzw > maxE4) maxE4 = s4/yzw;
        }
    }
    int n_comp_fail=0; double min_comp=1e9;
    double *Mc=(double*)calloc((size_t)N*N,sizeof(double));
    for(int z=0;z<N;z++){
        int idx[64], m=0; for(int x=0;x<N;x++) if(x!=z) idx[m++]=x;
        Mc[0]=1.0-y1[z];
        for(int i=0;i<m;i++){
            int xi=idx[i]; Mc[1+i]=Mc[(1+i)*N]=Mc[(1+i)*N+(1+i)]=y1[xi]-y2[z*N+xi];
            for(int j=i+1;j<m;j++){int xj=idx[j]; Mc[(1+i)*N+(1+j)]=Mc[(1+j)*N+(1+i)]=y2[xi*N+xj]-y3[(z*N+xi)*N+xj];}
        }
        if(!is_cholesky_psd(N,Mc,0.0)) n_comp_fail++;
        double ev=min_eval_norm(N,Mc); if(ev<min_comp) min_comp=ev;
    }
    free(Mc);

    double lmin = min_eval_norm(dim, Mat);
    double min_pe = 1.0; for(int e=0;e<n_pairs;e++) if(pe[e]<min_pe) min_pe=pe[e];
    int all_ok = (lmin > 0.0 && min_y >= 0.0 && max_SA <= 1e-15 && maxE2 <= 1.0 && maxS2 <= 1.0
               && maxE3A <= 1.0 && maxE3B <= 1.0 && maxC3 <= 1.0 && maxE4 <= 1.0 && n_comp_fail == 0);
    printf("  [A2-3ZONE+1/p_e+3PAIR] N=%d (|A|=%d,|BC|=%d,|BI|=%d) dim=%d min_pe=%.4f | E2=%.3f S2=%.3f E3=%.3f/%.3f C3=%.3f E4=%.3f | SA=%.1e comp=%+.4f(f=%d) | M2=%+.5f %s\n",
           N, 2*M, 2*Lc, N-2*M-2*Lc, dim, min_pe, maxE2, maxS2, maxE3A, maxE3B, maxC3, maxE4, max_SA, min_comp, n_comp_fail, lmin,
           all_ok ? "<<< 100% 3-ZONE FEASIBLE! >>>" : "FAIL!");

    free_minicul(&cul); free(zone); free(psiC); free(ptC); free(wI); free(SigC);
    free(A_mask); free(A_prob); free(pi); free(pj); free(pair_id); free(ok1); free(Ie); free(pe);
    free(y1); free(y2); free(y3); free(y4); free(Mat);
    return all_ok;
}

// ---------- PART B: 4-ZONE MASTER CLOSURE (Table 2) ----------
static int audit_decoupled_master(double N_d, double theta_N, double M_frac) {
    double cs = 6.0 / theta_N;
    double delta = (-cs + sqrt(cs*cs + 4.0*N_d)) / (2.0 * N_d);
    double H_est = sqrt(2.0 * (1.0 - theta_N)) * pow(N_d, 0.75);
    double M = M_frac * theta_N * H_est;
    double q = 0.5 * (-1.0 + sqrt(1.0 + 4.0*(M - 1.0)));
    double alpha_N = (1.0 - theta_N) / (M * delta);

    double Dplus = 0.2281686;
    double rho_hole = 1.0 - cs*delta - 4.0*H_est*Dplus*delta*delta - 5.0*M*delta*delta - 6.0*pow(N_d, -5.0/16.0) - 3.0*delta;
    double p_N = sqrt(0.5 * alpha_N * rho_hole);
    double m_atom = p_N * (q + 1.0);
    double f_a = m_atom / M;
    double H = 2.0 * m_atom / delta;
    double L_H = (5.0 / (8.0 * log(3.0))) * H * log(N_d);
    double m_C = 2.0 * L_H * delta;
    double psi_max = (exp(1.0) / 2.0) * delta;

    double th_eff = theta_N - delta;
    // Include explicit cyclic CUL +4*th_eff*delta and CondBulk residual O(p_N^3*cs*delta + M*psi_max^2*p_N^3) in E4_slack (Gap G3!)
    double cov_E4_resid = (3.0*p_N*p_N*p_N / ((1.0 - 1.5*alpha_N)*(1.0 - 1.5*alpha_N))) * cs * delta
                        + 6.0 * M * psi_max * psi_max * (10.0 * p_N*p_N*p_N);
    double E4_slack = cs*delta - 2.0/M - 2.0*f_a - 4.0*psi_max - 4.0*th_eff*delta - cov_E4_resid;
    double E3_slack = cs*delta - 2.0/M - f_a - 2.0*psi_max - 2.0*th_eff*delta;
    double C3_slack = (cs*delta - 2.0/M - f_a) / (1.0 - f_a);

    double ren_gain = (2.0*sqrt(2.0)/3.0) * sqrt((1.0 - theta_N) * rho_hole) * pow(N_d, 0.25);
    double mass_cost = 1.1 * M * delta + 0.5 * cs + 3.0 * pow(N_d, 3.0/16.0) + 4.0;
    double gamma_eff = (ren_gain - mass_cost) / pow(N_d, 0.25);

    double two_eps0 = (151.0/315.0) * (alpha_N / pow(th_eff, 3.0))
                    + (16.0/3.0) * (alpha_N / pow(th_eff, 2.0))
                    + (4.0/3.0) * (pow(alpha_N, 3.0) * delta*delta / pow(th_eff, 3.0));
    double fac_cs = 1.0 / ((1.0 - cs*delta)*(1.0 - cs*delta));
    double inv_g2 = 1.0 / ((1.0 - alpha_N)*(1.0 - alpha_N));
    double Delta_T = inv_g2 * fac_cs * (
        8.6 * alpha_N / (th_eff*th_eff)
      + 770.0 * sqrt(alpha_N * delta) / (th_eff*th_eff)
      + 18.0 * sqrt(alpha_N * delta) / (th_eff*th_eff*th_eff)
      + (1620.0 + cs) * delta / (th_eff*th_eff)
      + 24.0 * delta / (th_eff*th_eff*th_eff));

    double c_AA = (1.0 - 2.0*p_N)*(1.0 - 2.0*p_N) - (psi_max/theta_N)*p_N*p_N;
    double c_AB = (1.0 - 2.0*p_N)*theta_N - 4.0*(1.0 - 2.0*p_N)*(1.0 - 2.0*p_N)*(1.0 - theta_N)*(1.0 - theta_N)/(2.0*m_atom*theta_N) - 4.0*m_atom*psi_max;
    double c_CC = theta_N*theta_N - alpha_N/(1.0 - alpha_N) - 2.0*(2.0*L_H*psi_max*psi_max) - 2.0*sqrt(m_C*psi_max*2.0*L_H*psi_max*psi_max);
    double c_CI = theta_N*theta_N - 4.0*m_C*psi_max;
    double Z3H_shared = 8.0 * psi_max*psi_max * (2.0 * pow(m_atom, 3.0) * (1.0 - 2.0*p_N)) * inv_g2;
    double U_singer_bnd = 4.0*(q+1.0)*sqrt(q)*(2.0+log(M)) + 4.0*q*(2.0+log(M))*(2.0+log(M)) + 2.0*q;
    double Z3H_wrap = 8.0 * psi_max*psi_max * pow(p_N, 4.0) * U_singer_bnd*U_singer_bnd * inv_g2;
    double Y03 = 2.0 * (f_a / ((1.0 - 2.0*p_N)*(1.0 - alpha_N))) * 0.6;
    double c_II = 0.5 * (1.0 - two_eps0 - Delta_T) * th_eff*th_eff - Z3H_shared - Z3H_wrap - Y03;

    double inv_g = 1.0 / (1.0 - alpha_N);
    double B_AA_AB = 4.0*p_N*p_N*sqrt(psi_max/f_a) + 2.0*sqrt(p_N*psi_max/(q+1.0)) + 6.0*pow(p_N, 1.5)*sqrt((q+1.0)*psi_max);
    double B_AB_BB = sqrt(6.0 * m_atom * psi_max * inv_g) + 2.0 * sqrt(f_a * psi_max * inv_g);
    double B_A_BB = sqrt(f_a * inv_g);
    double B_B_AB = 2.0 * sqrt(2.0 * m_atom) * psi_max;
    double B_CC_II = sqrt(6.0 * L_H * psi_max * psi_max) * inv_g;
    double B_CI_II = sqrt(6.0 * m_C * delta) * inv_g + 3.0 * sqrt(alpha_N) * pow(N_d, -0.375) * sqrt(log(N_d));
    double B_CC_CI = sqrt(18.0 * m_C * delta * L_H * psi_max * psi_max) * inv_g;
    double xi0_xi = (2.0 / 3.0) * ((m_C/(2.0*m_atom))*(m_C/(2.0*m_atom)) + 1.0) / (theta_N*theta_N * sqrt(N_d));

    double rho_sq = (c_AA > 0 && c_AB > 0 && c_CC > 0 && c_CI > 0 && c_II > 0)
                  ? ((B_AA_AB*B_AA_AB)/(c_AA*c_AB)
                   + (B_AB_BB*B_AB_BB)/(c_AB*c_II)
                   + (B_A_BB*B_A_BB)/((1.0 - 2.0*p_N)*c_II)
                   + (B_B_AB*B_B_AB)/(theta_N*c_AB)
                   + (B_CC_II*B_CC_II)/(c_CC*c_II)
                   + (B_CI_II*B_CI_II)/(c_CI*c_II)
                   + (B_CC_CI*B_CC_CI)/(c_CC*c_CI)
                   + xi0_xi) : 9999.0;

    int closed = (rho_sq < 1.0 && E4_slack > 0 && E3_slack > 0 && C3_slack > 0 && cs*delta < 0.05 && M < N_d/8.0 && q >= 25.0);
    printf("  M/tH=%.3f N=%7.0e th=%.4f (2e0=%.4f, DT=%.4f, Z3w=%.1e) | E4_sl=%.1f*d | gam=%.5f | rho=%.4f %s\n",
           M_frac, N_d, theta_N, two_eps0, Delta_T, Z3H_wrap/(theta_N*theta_N),
           E4_slack/delta, gamma_eff, sqrt(rho_sq), closed ? "CLOSED" : "FAIL!");
    return closed;
}

int main(void) {
    int ok = 1;
    int S7[3] = {0, 1, 3};
    printf("=== PART A1: LITERAL DENSE M_2(y) AUDIT (Homogeneous Bulk, ALL h_hat_4 Constraints) ===\n");
    ok &= run_dense_decoupled_audit(34, 7, S7, 3, 0.25, 0.110, 0.125);
    ok &= run_dense_decoupled_audit(34, 7, S7, 3, 0.20, 0.105, 0.080);
    ok &= run_dense_decoupled_audit(38, 7, S7, 3, 0.25, 0.100, 0.125);
    ok &= run_dense_decoupled_audit(38, 7, S7, 3, 0.20, 0.095, 0.080);

    printf("\n=== PART A2 (v1.3): LITERAL 3-ZONE A U B_C U B_I + 1/p_e CondBulk + 3-PAIRING HANKEL ===\n");
    ok &= run_dense_3zone_condbulk_audit(36, 7, 5, S7, 3, 0.18, 0.090, 0.065);
    ok &= run_dense_3zone_condbulk_audit(40, 7, 6, S7, 3, 0.18, 0.085, 0.065);

    printf("\n=== PART B: 4-ZONE MASTER CLOSURE TABLE (Incl. +4*theta_eff*delta & CondBulk E_4 Residual!) ===\n");
    double Ns[7]  = {1e24, 1e28, 1e32, 1e40, 1e48, 1e60, 1e72};
    double ths[7] = {0.220, 0.150, 0.095, 0.038, 0.015, 0.004, 0.001};
    printf("--- Lower Nagura edge M = 0.50 * theta * H ---\n");
    for (int i=0;i<7;i++) ok &= audit_decoupled_master(Ns[i], ths[i], 0.50);
    printf("--- Upper Nagura edge M = 0.725 * theta * H ---\n");
    for (int i=0;i<7;i++) ok &= audit_decoupled_master(Ns[i], ths[i], 0.725);
    printf("SUMMARY: %s\n", ok ? "ALL PASS" : "FAILED");
    return ok ? 0 : 1;
}
