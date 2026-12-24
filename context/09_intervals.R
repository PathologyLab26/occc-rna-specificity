# Exact two-sided intervals for descriptive proportions. Independent patients within each series.
# Differences between disjoint A strata use Newcombe's method without continuity correction.
args <- commandArgs(TRUE)
o <- args[1]
readt <- function(x) read.csv(file.path(o,x),fileEncoding="UTF-8-BOM",colClasses="character",check.names=FALSE)
writet <- function(x,n) {
 f<-file.path(o,n); tmp<-tempfile();write.csv(x,tmp,row.names=FALSE,na="",fileEncoding="UTF-8")
 if(file.exists(f))stopifnot(identical(readLines(f),readLines(tmp))) else stopifnot(file.copy(tmp,f))
 unlink(tmp)
}
z <- qnorm(.975)
ci <- function(k,n) {
 if(!n)return(c(NA,NA,NA))
 a <- if(k==0)0 else qbeta(.025,k,n+1-k)
 b <- if(k==n)1 else qbeta(.975,k+1,n-k)
 stopifnot(max(abs(binom.test(k,n)$conf.int-c(a,b)))<1e-10)
 c(k/n,a,b)
}
wil <- function(k,n) {
 p<-k/n;d<-1+z*z/n;v<-z*sqrt(p*(1-p)/n+z*z/(4*n*n))
 c(p, (p+z*z/(2*n)-v)/d,(p+z*z/(2*n)+v)/d)
}
diffci <- function(k,n,j,l){
 if(n*l==0)return(c(NA,NA,NA))
 x<-wil(k,n);y<-wil(j,l);d<-x[1]-y[1]
 c(d,d-sqrt((x[1]-x[2])^2+(y[3]-y[1])^2),d+sqrt((x[1]-x[3])^2+(y[2]-y[1])^2))
}
out <- list()
emit <- function(cohort,scope,level,metric,k,n){
 vals<-ci(k,n)
 out[[length(out)+1]]<<-data.frame(cohort,scope,level,metric,k,n,estimate=vals[1],lo95=vals[2],hi95=vals[3])
}
f<-rbind(readt("01_groups.csv"),readt("07_DNA.csv"),readt("08_CGMH.csv"))
for(i in seq_len(nrow(f))){
 v<-f[i,]
 for(j in c('PTEN','PIK3R1','either_extra')){
  emit(v$cohort,v$scope,v$AP,j,as.integer(v[[j]]),as.integer(v$n))
 }
}
q<-readt("09_exact.csv")
for(i in seq_len(nrow(q))){
 v<-q[i,]
 for(j in c("any_P","any_P_or_extra")){
  emit(v$cohort,v$scope,paste0("A=",v$A),paste0("listed_among_",j),as.integer(v$listed12),as.integer(v[[j]]))
  emit(v$cohort,v$scope,paste0("A=",v$A),paste0("unlisted_among_",j),as.integer(v[[j]])-as.integer(v$listed12),as.integer(v[[j]]))
 }
}
p<-do.call(rbind,out)
writet(p,"19_intervals.csv")
comp <- list()
for(s in unique(paste(f$cohort,f$scope))){
 d<-f[paste(f$cohort,f$scope)==s,]
 stopifnot(nrow(d)==9)
 for(k in list(c("10","00"),c("10","01"),c("11","01"),c("P0","P1"))){
  idx<-match(k,d$AP)
  e<-as.integer(d$either_extra[idx]);n<-as.integer(d$n[idx])
  ci0<-diffci(e[1],n[1],e[2],n[2])
  comp[[length(comp)+1]]<-data.frame(cohort=d$cohort[1],scope=d$scope[1],left=k[1],right=k[2],left_R=e[1],left_n=n[1],right_R=e[2],right_n=n[2],difference=ci0[1],lo95=ci0[2],hi95=ci0[3])
 }
}
writet(do.call(rbind,comp),"20_descriptive_differences.csv")
cat(nrow(p),"frequencies;",length(comp),"differences\n")
