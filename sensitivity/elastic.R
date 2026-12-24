# Sensitivity benchmark. Fixed grid, source folds, no evaluation labels here.
suppressPackageStartupMessages(library(glmnet))
args=commandArgs(trailingOnly=TRUE)
read_mat=function(n)as.matrix(read.csv(file.path(args[1],n),check.names=FALSE))
d=read_mat('training.csv')
j=read_mat('evaluation.csv')
foldid=d[,1]
stopifnot(nrow(d)==197,nrow(j)==92,ncol(j)==118,length(unique(foldid))==8)
s=function(x)2*(rank(x,ties.method='average')-1)/117-1
x=t(apply(d[,-(1:3)],1,s))
z=t(apply(j,1,s))
stopifnot(max(abs(rowSums(x)))<1e-10)
grid=10^seq(0,-4,length.out=61)
pars=list()
for(t in 1:2){
  y=d[,1+t]
  cv=cv.glmnet(x,y,alpha=.5,lambda=grid,foldid=foldid,family='binomial',
               type.measure='deviance',grouped=TRUE,standardize=TRUE,intercept=TRUE,
               keep=TRUE,thresh=1e-10,maxit=1e6)
  stopifnot(length(cv$lambda)==length(grid),all(abs(cv$lambda-grid)<1e-12))
  for(g in c('lambda.min','lambda.1se')){
    beta=as.numeric(coef(cv,s=g))
    pr=as.numeric(predict(cv,z,s=g,type='link'))
    stopifnot(max(abs(pr-as.numeric(cbind(1,z)%*%beta)))<1e-9)
    ix=which.min(abs(cv$lambda-cv[[g]]))
    pars[[length(pars)+1]]=c(t,ifelse(g=='lambda.min',0,1),cv[[g]],cv$cvm[ix],cv$cvsd[ix],sum(beta[-1]!=0),beta)
    message(t,' ',g,' ',cv[[g]],' ',cv$nzero[ix])
  }
}
options(digits=17)
write.table(do.call(rbind,pars),file.path(args[1],'coeff.csv'),row.names=FALSE,col.names=FALSE,sep=',')
message('R ',getRversion() |> as.character(),' glmnet ',as.character(packageVersion('glmnet')))
