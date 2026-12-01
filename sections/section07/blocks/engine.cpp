// Exact true-normal Taylor jets with MPFR (256 bits, >70 decimal digits).
// Q jets seeded by exact mpmath Legendre values; no asymptotic approximation.
#include <mpfr.h>
#include <array>
#include <vector>
#include <iostream>
#include <iomanip>
#include <string>
#include <cmath>
using namespace std;
struct R {
 mpfr_t x;
 R(){mpfr_init2(x,256);mpfr_set_ui(x,0,MPFR_RNDN);}
 R(long v):R(){mpfr_set_si(x,v,MPFR_RNDN);}
 R(const string&s):R(){mpfr_set_str(x,s.c_str(),10,MPFR_RNDN);}
 R(const R&b):R(){mpfr_set(x,b.x,MPFR_RNDN);}
 R(R&&b):R(){mpfr_swap(x,b.x);}
 ~R(){mpfr_clear(x);}
 R&operator=(const R&b){mpfr_set(x,b.x,MPFR_RNDN);return *this;}
 R&operator=(R&&b){mpfr_swap(x,b.x);return *this;}
};
R operator+(const R&a,const R&b){R c;mpfr_add(c.x,a.x,b.x,MPFR_RNDN);return c;}
R operator-(const R&a,const R&b){R c;mpfr_sub(c.x,a.x,b.x,MPFR_RNDN);return c;}
R operator-(const R&a){R c;mpfr_neg(c.x,a.x,MPFR_RNDN);return c;}
R operator*(const R&a,const R&b){R c;mpfr_mul(c.x,a.x,b.x,MPFR_RNDN);return c;}
R operator/(const R&a,const R&b){R c;mpfr_div(c.x,a.x,b.x,MPFR_RNDN);return c;}
R sqr(const R&a){return a*a;}
R root(const R&a){R c;mpfr_sqrt(c.x,a.x,MPFR_RNDN);return c;}
R powr(const R&a,const R&b){R c;mpfr_pow(c.x,a.x,b.x,MPFR_RNDN);return c;}
int P=8;
using J=array<R,9>;
J constant(const R&a){J q;q[0]=a;return q;}
J add(const J&a,const J&b){J c;for(int j=0;j<=P;j++)c[j]=a[j]+b[j];return c;}
J sub(const J&a,const J&b){J c;for(int j=0;j<=P;j++)c[j]=a[j]-b[j];return c;}
J scale(const J&a,const R&b){J c;for(int j=0;j<=P;j++)c[j]=a[j]*b;return c;}
J mul(const J&a,const J&b){J c;for(int k=0;k<=P;k++)for(int j=0;j<=k;j++)mpfr_fma(c[k].x,a[j].x,b[k-j].x,c[k].x,MPFR_RNDN);return c;}
J power(const J&q,const R&alpha){J f;f[0]=powr(q[0],alpha);for(int n=1;n<=P;n++){R sum;for(int j=1;j<=n;j++)sum=sum+((alpha+R(1))*R(j)-R(n))*q[j]*f[n-j];f[n]=sum/(R(n)*q[0]);}return f;}
J compose(const J&y,J z){z[0]=R(0);J out;for(int k=P;k>=0;k--){out=mul(out,z);out[0]=out[0]+y[k];}return out;}
J legjet(int n,int m,const R&z,const R&y0,const R&yp){
 J den;den[0]=z*z-R(1);den[1]=R(2)*z;den[2]=R(1);
 J inv=power(den,R(-1)),inv2=mul(inv,inv),A,B;for(int j=0;j<=P;j++){A[j]=-R(2)*(z*inv[j]+(j?inv[j-1]:R(0)));B[j]=R(n*(n+1))*inv[j]+R(m*m)*inv2[j];}
 J y;y[0]=y0;y[1]=yp;for(int k=0;k<P-1;k++){R sum;for(int j=0;j<=k;j++)sum=sum+A[j]*R(k-j+1)*y[k-j+1]+B[j]*y[k-j];y[k+2]=sum/R((k+2)*(k+1));}return y;
}
vector<J> preg(int nmax,int m,const J&z,bool angular){
 vector<J> y(nmax+1);J den=angular?sub(constant(R(1)),mul(z,z)):sub(mul(z,z),constant(R(1)));
 R fact(1);for(int j=1;j<=m;j++)fact=fact*R(2*j-1);if(angular && m%2)fact=-fact;
 y[m]=scale(power(den,R(m)/R(2)),fact);
 if(m<nmax)y[m+1]=scale(mul(z,y[m]),R(2*m+1));
 for(int n=m+1;n<nmax;n++)y[n+1]=scale(sub(scale(mul(z,y[n]),R(2*n+1)),scale(y[n-1],R(n+m))),R(1)/R(n-m+1));
 return y;
}
vector<J> qreg(int nmax,int m,const J&z,const R&q0,const R&q1){
 vector<J> y(nmax+2);R prev=(R(2*nmax+1)*z[0]*q0-R(nmax-m+1)*q1)/R(nmax+m);
 R d0=(R(nmax)*z[0]*q0-R(nmax+m)*prev)/(z[0]*z[0]-R(1));
 R d1=(R(nmax+1)*z[0]*q1-R(nmax+1+m)*q0)/(z[0]*z[0]-R(1));
 y[nmax]=compose(legjet(nmax,m,z[0],q0,d0),z);y[nmax+1]=compose(legjet(nmax+1,m,z[0],q1,d1),z);
 for(int n=nmax;n>=max(m,1);n--)y[n-1]=scale(sub(scale(mul(z,y[n]),R(2*n+1)),scale(y[n+1],R(n-m+1))),R(1)/R(n+m));
 return y;
}
R readR(){string s;cin>>s;return R(s);}
int main(){
 int nmax,m,nq;cin>>nmax>>m>>P>>nq;R c=readR(),r=readR();R f=root(c*c-R(1)),zb=c/f;
 R qb0=readR(),qb1=readR();auto PB=preg(nmax,m,constant(zb),false);auto QB=qreg(nmax,m,constant(zb),qb0,qb1);
 vector<R> dp(nmax+1),dm(nmax+1),norm(nmax+1);R fac;mpfr_fac_ui(fac.x,2*m,MPFR_RNDN);norm[m]=root(R(2*m+1)/(R(2)*fac));
 for(int n=m;n<=nmax;n++){
   if(n>m)norm[n]=norm[n-1]*root(R(2*n+1)*R(n-m)/(R(2*n-1)*R(n+m)));
   R pi=(R(n)*zb*PB[n][0]-R(n+m)*(n>m?PB[n-1][0]:R(0)))/(zb*zb-R(1))/PB[n][0];
   R qe=n==0?-R(1)/(zb*zb-R(1))/QB[0][0]:(R(n)*zb*QB[n][0]-R(n+m)*QB[n-1][0])/(zb*zb-R(1))/QB[n][0];
   dp[n]=pi/(pi-qe);dm[n]=qe/(pi-qe);
 }
 cout<<setprecision(17);
 for(int j=0;j<nq;j++){
  R t=readR();R rho=root(R(1)-t*t),zz=c*t,den=root(rho*rho+t*t/(c*c)),nr=rho/den,nz=t/c/den;
  auto base=preg(nmax,m,constant(t),true);
  vector<vector<R>> vals(2,vector<R>(nmax+1));
  for(int si=0;si<2;si++){
   R s=(si==0?-r:r);J X,Z;X[0]=rho+s*nr;X[1]=nr;Z[0]=zz+s*nz;Z[1]=nz;
   J Zp=Z,Zm=Z;Zp[0]=Zp[0]+f;Zm[0]=Zm[0]-f;
   J d1=power(add(mul(X,X),mul(Zp,Zp)),R(1)/R(2)),d2=power(add(mul(X,X),mul(Zm,Zm)),R(1)/R(2));
   J xi=scale(add(d1,d2),R(1)/(R(2)*f)),eta=scale(sub(d1,d2),R(1)/(R(2)*f));
   R q0=readR(),q1=readR(); // supplied for both sides; only exterior needs Q
   auto radial=si==0?preg(nmax,m,xi,false):qreg(nmax,m,xi,q0,q1);
   auto angular=preg(nmax,m,eta,true);
   for(int n=m;n<=nmax;n++){
    J field=mul(radial[n],angular[n]);R total,pow(1);
    for(int k=0;k<=P;k++){total=total+field[k]*pow;pow=pow*(-s);}
    total=total/(si==0?PB[n][0]:QB[n][0])-base[n][0];
    vals[si][n]=(si==0?dm[n]:dp[n])*norm[n]*total;
   }
  }
  for(int n=m;n<=nmax;n++)cout<<mpfr_get_d((base[n][0]*norm[n]).x,MPFR_RNDN)<<' '<<mpfr_get_d(vals[0][n].x,MPFR_RNDN)<<' '<<mpfr_get_d(vals[1][n].x,MPFR_RNDN)<<'\n';
 }
}
