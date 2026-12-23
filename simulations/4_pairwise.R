# Pairwise comparisons (Section 3.8, Table 10): four groups, 2000 replications for each of six configurations.
source("R/study.R"); dir.create("results_new", FALSE); k<-4L;n<-60L;p<-5L;R<-2000L; Q<-lapply(1:4,function(i){D<-diag(p);a<-c(1,4,9,16)[i];D[1,1]<-a;D[2,2]<-1/a;D}); pr<-t(combn(k,2))
ct<-cutc(n,p,GAMMA0,k); rf<-tabr(n,p,GAMMA0,k)[,,2]; s<-sqrt(2/n); M<-apply(abs(p*(rf[,pr[,1]]-rf[,pr[,2]])),1,max)/s; q<-sort(M)[ceiling(.95*(length(M)+1))]
cfs<-list(null=c(1,1,1,1),one=c(1,1,1,2),two=c(1,1,1.7,1.7*1.7)); res<-list(); rp<-list(); pn<-paste0(pr[,1],pr[,2])
for(cn in names(cfs)) for(e in c(0,.2)){ a<-cfs[[cn]]; j<-length(res)+1L; th<-p*(log(a[pr[,1]])-log(a[pr[,2]])); isn<-abs(th)<1e-12
 o<-do.call(rbind,mclapply(seq_len(R),function(r){set.seed(20261222L+100000L*(1300L+j)+r);X<-lapply(1:k,function(i){x<-matrix(rnorm(n*p),n)%*%chol(a[i]*Q[[i]]);if(i==1&&e>0){ii<-sample.int(n,e*n);x[ii,]<-x[ii,]+10*rep(1,e*n)%o%sqrt(diag(a[i]*Q[[i]]))};x})
   t2<-vapply(X,function(x) amcd(x,ct,GAMMA0,NS)[2],0); d<-p*(t2[pr[,1]]-t2[pr[,2]]); pv<-vapply(abs(d)/s,mc_p,0,Tref=M); hb<-p.adjust(apply(pr,1,function(z)pe$bmlrt_test(X[z])$p.value),"holm")
   c(d,pv,hb,any(pv[isn]<=.05),if(any(!isn))mean(pv[!isn]<=.05)else NA,all(abs(d-th)<=q*s),any(hb[isn]<=.05),if(any(!isn))mean(hb[!isn]<=.05)else NA)},mc.cores=NC))
 colnames(o)<-c(paste0("log_ratio_",pn),paste0("p_max_",pn),paste0("p_holm_BMLRT_",pn),"fwer","power","cover","fwerH","powerH")
 rp[[j]]<-data.frame(scales=cn,epsilon=e,replication=seq_len(R),seed=20261222L+100000L*(1300L+j)+seq_len(R),half_width=q*s,o); res[[j]]<-data.frame(cfg=cn,eps=e,t(colMeans(o[,19:23]))) }
res<-do.call(rbind,res); write.csv(do.call(rbind,rp),"results_new/pairwise_replications.csv",row.names=FALSE); write.csv(res,"results_new/pairwise_summary.csv",row.names=FALSE); print(res)
for(nm in c("pairwise_replications","pairwise_summary")) if(file.exists(f<-sprintf("results/%s.csv",nm))) cat(nm,"compared with the stored file:",if(isTRUE(z<-all.equal(read.csv(f),read.csv(sprintf("results_new/%s.csv",nm)),tolerance=1e-10)))"identical" else z,"\n")
