// Negative inertia of -psi''+psi/4-r F_p R D R^T psi (three-point differences, block LDL^T), k=1/9.
// mode 0: fixed axes. mode 1: admissible maximum-speed schedule, theta'=B*min(1,exp(p z)), z=y-y_p.
// usage: counts p r mode h
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(int ac,char**av){double p=atof(av[1]),r=atof(av[2]);int m=atoi(av[3]);double h=atof(av[4]);
 double k=1./9,B=.75,X=(sqrt(log(4*r>1?4*r:1))+4)/sqrt(p),o=1/(h*h),a=0,c=0,d=0;long n=2*X/h;int neg=0;
 for(long i=0;i<n;i++){double z=-X+(i+.5)*h,F=exp(-(2/p)*(expm1(p*z)-p*z)),t=m?(z<0?B*expm1(p*z)/p:B*z):0,C=cos(t),S=sin(t);
  double A=2*o+.25-r*F*(C*C+k*S*S),D=2*o+.25-r*F*(S*S+k*C*C),b=-r*F*(1-k)*C*S;
  if(i){double q=a*d-c*c;A-=o*o*d/q;D-=o*o*a/q;b+=o*o*c/q;}
  a=A;d=D;c=b;double q=a*d-c*c;if(q<0)neg++;else if(a+d<0)neg+=2;}
 printf("%d\n",neg);}
