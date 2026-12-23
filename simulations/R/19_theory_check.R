# Numerical check of v(eps) and b(eps): n*var(tau)*p/2 for the adjusted fit, and the mean drift of both fits.
W<-Sys.getenv("GVW"); source(file.path(W,"R/amcd.R")); source(file.path(W,"R/18_limits.R")); p<-5; R<-1200; n<-1000
.h2<-.h(n,p,.75); g<-.h2/n
r<-mclapply(c(0,.1,.2),function(e){ set.seed(77+100*e); m<-n*e; ct<-qchisq(1-.01/n,p); s<-t(vapply(seq_len(R),function(r){ X<-matrix(rnorm(n*p),n); if(m) X[seq_len(m),]<-X[seq_len(m),]+200; amcd(X,ct,.75,100L)},numeric(3)))
 k<-.beta(g/(1-e),p)/.beta(g,p); qw<-qchisq(.975,p); b<-pchisq(k*qw,p+2)/pchisq(k*qw,p)/.bw(p)
 c(eps=e,v.sim=n*var(s[,2])*p/2,se=n*var(s[,2])*p/2*sqrt(2/R),v.theory=cgp(.75/(1-e),p)/(1-e),mean.adj=mean(s[,2]),drift.std=mean(s[,1]),logb=log(b),count=mean(s[,3])-m) },mc.cores=2); print(round(do.call(rbind,r),4))
