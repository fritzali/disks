/* Height averaged disk in the PW potential, used by model.py. Every ring has a surface density, radial and orbital velocity,
   height H, vertical velocity and radiation energy 3 P. MUSCL with van Leer limiter, HLL, RK2. The options are opacity,
   radial diffusion and cooling (1 on, 0 off), share X of the friction that follows the density, unused, extra signal speed
   and the correction for rings narrower than the height. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define NV 6
static inline double lim(double a,double b){return a*b>0?2*a*b/(a+b):0;}
int evolve(int n,const double*re,const double*r,double*w0,const double*nu,const double*S0,const double*src,const double*h0,const double*opt,double t0,double dtout,int nout,double*out){
  int m=n+4; double (*w)[NV]=calloc(m,sizeof*w),(*q)[NV]=calloc(m,sizeof*q),(*q0)[NV]=calloc(m,sizeof*q0),(*f)[NV]=calloc(m+1,sizeof*f),(*sl)[NV]=calloc(m,sizeof*sl);
  double*ps=calloc(m,8),*ga=calloc(m,8),fin=opt[6]; double K=opt[0],X=opt[3],rt3=sqrt(3.); memcpy(w,w0,m*sizeof*w); double*w0h=calloc(m,8); for(int i=0;i<m;i++)w0h[i]=h0[i]; double t=t0; int bad=0;
  #define TOQ(a,b,x) {b[0]=a[0];b[1]=a[0]*a[1];b[2]=a[0]*a[2]*(x);b[3]=a[0]*a[3];b[4]=a[0]*a[4];b[5]=a[5];}
  for(int o=0;o<nout&&!bad;o++){ double te=t0+(o+1)*dtout;
    while(t<te-1e-9){ double dt=te-t;
      for(int i=2;i<n+2;i++){ double d=re[i+1]-re[i],c=1.1*sqrt(4./9*w[i][5]/w[i][0])+opt[5]; double a=.4*d/(fabs(w[i][1])+c); if(a<dt)dt=a;
        double D=opt[1]*1.1547*w[i][3]/(K*w[i][0]+1.1547),v=4./3*nu[i]*(X+(1-X)*S0[i]/w[i][0]); if(v>D)D=v; a=.3*d*d/D; if(a<dt)dt=a; }
      for(int i=2;i<n+2;i++)TOQ(w[i],q0[i],r[i]);
      for(int st=0;st<2;st++){
        for(int e=0;e<2;e++){ memcpy(w[e],w[2],sizeof*w); if(w[e][1]>0)w[e][1]=0; w[e][2]=w[2][2]*r[2]/r[e]; int g=n+3-e; memcpy(w[g],w[n+1],sizeof*w); if(w[g][1]<0)w[g][1]=0; w[g][2]=w[n+1][2]*sqrt(r[n+1]/r[g]); }
        for(int i=1;i<n+3;i++)for(int k=0;k<NV;k++) sl[i][k]=lim((w[i][k]-w[i-1][k])/(r[i]-r[i-1]),(w[i+1][k]-w[i][k])/(r[i+1]-r[i]));
        /* finite thickness: (1 - a H^2 d2/dr2) ps = P, pressure of rings narrower than the height acts less */
        for(int i=0;i<m;i++)ps[i]=w[i][5]/3;
        if(fin>0){ for(int i=1;i<m-1;i++){ double h2=fin*w0h[i]*w0h[i],dl=r[i]-r[i-1],dr=r[i+1]-r[i],A=-2*h2/(dl*(dl+dr)),C=-2*h2/(dr*(dl+dr)),B=1-A-C,be=B-A*ga[i-1]; ga[i]=C/be; ps[i]=(ps[i]-A*ps[i-1])/be; }
          for(int i=m-2;i>0;i--)ps[i]-=ga[i]*ps[i+1]; }
        for(int i=2;i<=n+2;i++){ double L[NV],R[NV],uL[NV],uR[NV],x=re[i]; for(int k=0;k<NV;k++){L[k]=w[i-1][k]+sl[i-1][k]*(x-r[i-1]);R[k]=w[i][k]-sl[i][k]*(r[i]-x);}
          TOQ(L,uL,1);TOQ(R,uR,1); double pl=L[5]/3,pr=R[5]/3,cl=1.1*sqrt(4./3*pl/L[0]),cr=1.1*sqrt(4./3*pr/R[0]),sL=fmin(L[1]-cl,R[1]-cr)-opt[5],sR=fmax(L[1]+cl,R[1]+cr)+opt[5]; if(sL>0)sL=0;if(sR<0)sR=0;
          for(int k=0;k<NV;k++){ double a=uL[k]*L[1]+(k==1?pl:0),b=uR[k]*R[1]+(k==1?pr:0); f[i][k]=(sR*a-sL*b+sL*sR*(uR[k]-uL[k]))/(sR-sL);}
          f[i][1]+=.5*(ps[i]+ps[i-1]-(w[i][5]+w[i-1][5])/3);
          double d=r[i]-r[i-1],mu=.5*(nu[i-1]*(X*w[i-1][0]+(1-X)*S0[i-1])+nu[i]*(X*w[i][0]+(1-X)*S0[i])),du=(w[i][1]-w[i-1][1])/d,um=.5*(w[i][1]+w[i-1][1])/x,wh=.5*(w[i][4]/w[i][3]+w[i-1][4]/w[i-1][3]);
          f[i][1]-=2*mu*(du-(du+um+wh)/3); f[i][2]=x*f[i][2]-mu*x*x*(w[i][2]/r[i]-w[i-1][2]/r[i-1])/d;
          double H=.5*(w[i][3]+w[i-1][3]),S=.5*(w[i][0]+w[i-1][0]); f[i][5]-=opt[1]*1.1547*H/(K*S+1.1547)*H*(w[i][5]/w[i][3]-w[i-1][5]/w[i-1][3])/d; }
        for(int i=2;i<n+2;i++){ double d=re[i+1]-re[i],x=r[i],*z=w[i],S=z[0],U=z[1],V=z[2],H=z[3],W=z[4],P=z[5]/3,g[NV],om2=1/(x*(x-2)*(x-2));
          double mu=nu[i]*(X*S+(1-X)*S0[i]),du=(w[i+1][1]-w[i-1][1])/(r[i+1]-r[i-1]),sh=(w[i+1][2]-w[i-1][2])/(r[i+1]-r[i-1])-V/x,wh=W/H,D=du+U/x+wh;
          for(int k=0;k<NV;k++)g[k]=-(re[i+1]*f[i+1][k]-re[i]*f[i][k])/(d*x);
          g[1]+=ps[i]/x+S*(V*V/x-1/((x-2)*(x-2)))-2*mu*(U/x-D/3)/x;
          g[3]+=S*W; g[4]+=P/H-S*om2*H-2*mu*(wh-D/3)/H;
          g[5]+=-P*wh-ps[i]*(du+U/x)+2*mu*(du*du+U*U/(x*x)+wh*wh-D*D/3)+mu*sh*sh-opt[2]*2*rt3*P/(H*(K*S+2));
          g[0]+=src[i];g[1]+=src[i]*U;g[2]+=src[i]*V*x;g[3]+=src[i]*H;g[4]+=src[i]*W;g[5]+=src[i]*z[5]/S;
          double u[NV];TOQ(z,u,x); for(int k=0;k<NV;k++){u[k]+=dt*g[k]; if(st)u[k]=.5*(u[k]+q0[i][k]);} memcpy(q[i],u,sizeof u); }
        for(int i=2;i<n+2;i++){ double*u=q[i],*z=w[i],S=u[0]; if(!(S>1e-7)){S=1e-7;} z[0]=S;z[1]=u[1]/S;z[2]=u[2]/(S*r[i]);z[3]=u[3]/S;z[4]=u[4]/S;z[5]=u[5];
          if(!(z[3]>2e-3*r[i])){z[3]=2e-3*r[i];if(z[4]<0)z[4]=0;} if(z[3]>.7*r[i]){z[3]=.7*r[i];if(z[4]>0)z[4]=0;} double pm=3*S*1e-7; if(!(z[5]>pm))z[5]=pm; if(z[1]!=z[1]){bad=o+1;} }
        if(bad)break; }
      if(bad)break; t+=dt; }
    for(int k=0;k<4;k++){int s[4]={0,1,3,5}; for(int i=0;i<n;i++)out[((size_t)o*4+k)*n+i]=w[i+2][s[k]];} }
  memcpy(w0,w,m*sizeof*w); free(w);free(q);free(q0);free(f);free(sl);free(ps);free(ga);free(w0h); return bad; }
