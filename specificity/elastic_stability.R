# Same dev source folds and grid for both targets. Never see external cases.
suppressPackageStartupMessages(library(glmnet))
options(digits=17)
B=as.integer(commandArgs(trailingOnly=TRUE)[1])
con=file("stdin","rt")
a=as.matrix(read.csv(con,header=FALSE,nrows=197))
idx=as.matrix(read.csv(con,header=FALSE,nrows=B))
close(con)
stopifnot(identical(dim(a),c(197L,121L)),ncol(idx)==197,nrow(idx)==B)
grid=10^seq(0,-4,length.out=61)
ref=c(0,0)
x=t(apply(a[,-(1:3)],1L,function(r) (rank(r,ties.method="average")-1)*2/117-1))
result=vector("list",length=(B+9)*2)
for (k in seq(-8L,B)){
  if(k<=0L){
    sel=which(a[,1]!=if(k==-8L) 0L else k+8L)
  }else{sel=idx[k,]}
  folds=match(a[sel,1],sort(unique(a[sel,1])))
  for(j in 1:2){
    fit=cv.glmnet(x[sel,,drop=FALSE],a[sel,1+j],foldid=folds,alpha=.5,lambda=grid,
                  family="binomial",type.measure="deviance",grouped=TRUE,
                  standardize=TRUE,intercept=TRUE,thresh=1e-10,maxit=1000000)
    stopifnot(all(abs(grid-fit$lambda)<1e-12))
    if(k==-8L) ref[j]=fit$lambda.1se
    b=as.numeric(coef(fit,s="lambda.1se"))[-1L]
    b0=as.numeric(coef(fit,s=ref[j]))[-1L]
    l=which.min(fit$cvm)
    result[[(k+8L)*2L+j]]=c(k,j,ref[j],fit$lambda.1se,fit$cvm[l],fit$cvsd[l],fit$cvm[1],b,b0)
  }
}
write.table(do.call(rbind,result),file="",row.names=FALSE,col.names=FALSE,quote=FALSE,sep=",")
message("R ",as.character(getRversion()),", glmnet ",as.character(packageVersion("glmnet")))
