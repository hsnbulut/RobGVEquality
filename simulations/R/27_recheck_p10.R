# Repeats the uncontaminated null cell p = 10, n = (60, 60) with 3000 new data sets (new seed), because its rate was 0.067 with 1000 replications. Usage: Rscript 27_recheck_p10.R recheck
L<-parse(file.path(Sys.getenv("GVW"),"R/17_full.R")); for(e in L[!vapply(L,function(z) is.call(z)&&(identical(z[[1]],quote(`if`))),TRUE)]) eval(e)
run("p10_null_e0.0_new",c(60,60),10L,.75,3000L,function() list(matrix(rnorm(600),60),matrix(rnorm(600),60)%*%diag(c(2,.5,rep(1,8)))),770000000L)
