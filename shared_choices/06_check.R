if(.Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
# Separate implementation. The only comparison with Python uses frozen predictions and final tables.
js <- normalizePath(commandArgs(trailingOnly=TRUE)[1])
root <- js; q <- file.path(root,"02_\u8ffd\u52a0\u6838\u9a8c"); qa <- file.path(root,"04_\u590d\u6838")
inputs <- file.path(qa,"\u4ec5\u672c\u5730_\u91cd\u5efa\u8f93\u5165")
wpath <- file.path(dirname(root),"scorer","Supplementary_Data_1_RNA_rules.csv")
getcsv <- function(x) read.csv(x,check.names=FALSE,fileEncoding="UTF-8-BOM",colClasses="character")
f <- getcsv(wpath)
weights <- cbind(as.numeric(f$ARID1A_weight),as.numeric(f$PIK3CA_weight))
tab <- getcsv(file.path(q,"01_alignment.csv"))
prob <- getcsv(file.path(q,"02_random_relink.csv"))
set.seed(20261223,kind="L'Ecuyer-CMRG",sample.kind="Rejection")
nperm <- 99999L
out <- list()
for (key in c("primary","rec27","rec29")){
  read0 <- function(k) getcsv(file.path(inputs,paste0(key,"_",k,".csv")))
  raw <- read0("input")
  check <- read0("check")
  h <- raw$profile
  stopifnot(!anyDuplicated(names(raw)),setequal(f$feature,colnames(raw)[-1]))
  X <- sapply(raw[,f$feature],as.numeric)
  n <- nrow(X)
  A <- P <- matrix(0,n,n)
  for(i in 1:(n-1)){
    for(j in (i+1):n){
      v <- drop(crossprod(weights,sign(X[i,]-X[j,])))
      v <- ifelse(abs(v)<=1e-12,0,sign(v))
      A[i,j] <- v[1]; P[i,j] <- v[2]; A[j,i] <- -v[1]; P[j,i] <- -v[2]
    }
  }
  ij <- cbind(as.integer(check$r),as.integer(check$c))
  stopifnot(nrow(ij)==choose(n,2),all(A[ij]==as.numeric(check$a)),all(P[ij]==as.numeric(check$p)))
  stopifnot(sum(A==0)==n,sum(P==0)==n)
  reps <- sapply(read0("mult"),as.integer)
  stopifnot(nrow(reps)==10001,all(rowSums(reps)==n))
  grps <- split(seq_len(n),h)
  dd <- which(outer(h=="10",h=="01","&"),arr.ind=TRUE)
  ww <- which(outer(h,h,"==") & upper.tri(A),arr.ind=TRUE)
  idx <- list(D=dd,W=ww)
  ref <- c(D=mean(A[dd]==1)*mean(P[dd]==1)+mean(A[dd]== -1)*mean(P[dd]== -1),W=0.5)
  calc <- function(ind){
    arr <- A[ind]==P[ind]
    nm <- nrow(ind)
    tot <- numeric(nrow(reps));s <- a <- p <- tot
    for(j in seq_len(nm)){
      wt <- reps[,ind[j,1]]*reps[,ind[j,2]]
      tot <- tot+wt; s <- s+wt*arr[j]
      a <- a+wt*(A[ind[j,,drop=FALSE]]==1)
      p <- p+wt*(P[ind[j,,drop=FALSE]]==1)
    }
    a <- a/tot; p <- p/tot
    exp0 <- if(identical(ind,dd))a*p+(1-a)*(1-p)else 0.5
    same <- s/tot;excess <- same-exp0
    ci <- function(vec)as.vector(quantile(vec[-1],c(.0125,.9875),na.rm=TRUE,type=7))
    c(length(unique(c(ind))),nm,sum(arr),same[1],ci(same),excess[1],ci(excess))
  }
  est <- sapply(idx,calc)
  jack <- sapply(names(idx),function(lab){
    rr <- tab[tab$series==key&tab$comparison==lab,c("participants","pairs","same","same_rate","lo_same","hi_same","excess","lo_excess","hi_excess")]
    max(abs(as.numeric(rr[1,])-est[,lab]))
  })
  stopifnot(all(jack<1e-11))
  # Reindex P jointly by patient labels. Use a different RNG and independently computed groupings.
  sim <- matrix(0,nperm,2)
  for (j in seq_len(nperm)){
    ids <- seq_len(n)
    for(g in grps) ids[g] <- g[sample.int(length(g))]
    PP <- P[ids,ids]
    sim[j,] <- c(mean(PP[dd]==A[dd]),mean(PP[ww]==A[ww]))
  }
  U <- abs(sweep(sim,2,ref,"-"))
  tail <- colSums(sweep(U,2,abs(est[4,]-ref),"-")>= -1e-12)
  pv <- (1+tail)/(nperm+1)
  adjusted <- p.adjust(pv,"holm")
  for(lab in names(idx)){
    t <- match(lab,names(idx));qq <- as.numeric(prob$p[prob$series==key & prob$comparison==lab])
    tol <- 6*sqrt(2*max(qq,1/(nperm+1))*(1-min(0.99999,qq))/(nperm+1))+5/(nperm+1)
    stopifnot(abs(mean(sim[,t])-ref[t])<.004,abs(qq-pv[t]) < tol)
    out[[paste0(key,lab)]] <- data.frame(series=key,comparison=lab,decisions=2*nrow(ij),patients=est[1,t],pairs=est[2,t],same=est[3,t],expected=ref[t],same_rate=est[4,t],max_abs_error=jack[t],new_p=pv[t],new_adjusted=adjusted[t],initial_p=qq,permutations=nperm)
  }
}
audit <- do.call(rbind,out)
path <- file.path(qa,"01_independent_R.csv")
if (file.exists(path)){
 stopifnot(isTRUE(all.equal(read.csv(path,stringsAsFactors=FALSE),audit,check.attributes=FALSE,tolerance=1e-10)))
}else write.csv(audit,path,row.names=FALSE)
print(audit[,c("series","comparison","same","max_abs_error","new_adjusted")])