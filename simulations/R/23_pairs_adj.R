# Pairwise max-type procedure based on the companion reference (adjusted factor), same data sets as 06_pairs_time.R
W<-Sys.getenv("GVW"); source(file.path(W,"R/core.R")); source(file.path(W,"R/amcd.R")); pe<-new.env(); sys.source(file.path(W,"R/archive_gv_methods.R"),pe); NS<-100L
L<-parse(file.path(W,"R/17_full.R")); for(e in L) if(is.call(e)&&identical(e[[1]],quote(`<-`))&&deparse(e[[2]])%in%c("cc","memo","tabc","cutc","tabr")) eval(e)
k<-4L;n<-60L;p<-5L;R<-2000L; Q<-lapply(1:4,function(i){D<-diag(p);a<-c(1,4,9,16)[i];D[1,1]<-a;D[2,2]<-1/a;D}); pr<-t(combn(k,2))
ct<-cutc(n,p,GAMMA0,k); rf<-tabr(n,p,GAMMA0,k)[,,2]; s<-sqrt(2/n); M<-apply(abs(p*(rf[,pr[,1]]-rf[,pr[,2]])),1,max)/s; q<-sort(M)[ceiling(.95*(length(M)+1))]
cfs<-list(null=c(1,1,1,1),one=c(1,1,1,2),two=c(1,1,1.7,1.7*1.7))
res<-list(); for(cn in names(cfs)) for(e in c(0,.2)){ a<-cfs[[cn]]; j<-length(res)+1L; th<-p*(log(a[pr[,1]])-log(a[pr[,2]])); isn<-abs(th)<1e-12
 o<-do.call(rbind,mclapply(seq_len(R),function(r){set.seed(20261222L+100000L*(1300L+j)+r);X<-lapply(1:k,function(i){x<-matrix(rnorm(n*p),n)%*%chol(a[i]*Q[[i]]);if(i==1&&e>0){ii<-sample.int(n,e*n);x[ii,]<-x[ii,]+10*rep(1,e*n)%o%sqrt(diag(a[i]*Q[[i]]))};x})
   t2<-vapply(X,function(x) amcd(x,ct,GAMMA0,NS)[2],0); d<-p*(t2[pr[,1]]-t2[pr[,2]]); pv<-vapply(abs(d)/s,mc_p,0,Tref=M); hb<-p.adjust(apply(pr,1,function(z)pe$bmlrt_test(X[z])$p.value),"holm")
   c(fwer=any(pv[isn]<=.05),power=if(any(!isn))mean(pv[!isn]<=.05)else NA,cover=all(abs(d-th)<=q*s),fwerH=any(hb[isn]<=.05),powerH=if(any(!isn))mean(hb[!isn]<=.05)else NA)},mc.cores=NC))
 res[[j]]<-data.frame(cfg=cn,eps=e,t(colMeans(o))); print(res[[j]]) }
saveRDS(do.call(rbind,res),file.path(W,"results/pairs_adj.rds"))
