# Limiting rejection rates under separated contamination (adjusted test) and the constants c(gamma,p).
cgp<-function(g,p,hw=.975){ q<-qchisq(g,p);qw<-qchisq(hw,p);F<-function(x,d)pchisq(x,d); b<-F(q,p+2)/g;bw<-F(qw,p+2)/hw; M<-function(r,x) 2^r*gamma(p/2+r)/gamma(p/2)*F(x,p+2*r); qs<-min(q,qw); d<-q-p*b
 A<-1/(p*hw*bw);D<-dchisq(qw,p)/(p*hw*bw)*(qw^2/p-bw*qw); Vw<-M(2,qw)-(p*bw)^2*hw; Vg<-(M(2,q)-2*q*M(1,q)+q^2*g-g^2*d^2)/(g*b)^2; C<-(M(2,qs)-(q+p*bw)*M(1,qs)+p*bw*q*M(0,qs))/(g*b); p/2*(A^2*Vw+2*A*D*C+D^2*Vg) }
