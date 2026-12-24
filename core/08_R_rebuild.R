# Base R + openxlsx. Use the original RDS and Excel tables; no Python coefficients or scores.
options(warn=1, digits=17)
arg <- commandArgs(trailingOnly=TRUE)
root <- arg[1]
bol <- file.path(root,'01_Bolton')
ext <- file.path(root,'02_Struzinska')
geno <- strsplit(readLines(file('stdin'),n=118),'\t')
gn <- sapply(geno,'[',1); gid <- sapply(geno,'[',2)
stopifnot(length(unique(gn))==118,length(unique(gid))==118)
R <- function(s) read.delim(file.path(bol,s),check.names=FALSE,quote="",comment.char="",colClasses='character',na.strings=c("NA","unknown",""))
b <- R("masterdf_wide_minimum.txt")
c0 <- R("clinical_fin_minimum.txt")
ma <- read.csv(file.path(bol,"idMapping_RNA_clinical.csv"),colClasses="character")
cl <- R("RNA.clusters.minimum.txt")
b <- b[!is.na(b$site),]
i <- match(b$TARGET_NAME,c0$leukgen_sample_id)
id <- c0$leukgen_individualid[i]
rna <- ma$rnaId[match(b$TARGET_NAME,ma$leukgen_sample_id)]
keep <- !is.na(id) & !(duplicated(id)|duplicated(id,fromLast=TRUE)) & c0$tumour_type_bin[i]=='primary' &
   b$has_leukgen_data=='TRUE' & b$has_rna=='1' & !is.na(rna) & b$mergeid %in% cl$mergeid &
   b$ARID1A %in% c('0','1') & b$PIK3CA %in% c('0','1')
keep <- which(keep)
b <- b[keep,];rn <- rna[keep];stopifnot(nrow(b)==197,length(unique(rn))==197)
M <- readRDS(file.path(bol,"CCOC.RNAseq.normalized.rds"))
if(is.list(M) && is.null(dim(M))) M <- M[[1]]
X <- t(as.matrix(M)[gid,rn])
stopifnot(all(is.finite(X)))
qq <- function(target){
  v <- list(); w <- list()
  for (s in unique(b$site)){
    pi <- which(b$site==s & b[[target]]=='1')
    ni <- which(b$site==s & b[[target]]=='0')
    if(length(pi)==0L || length(ni)==0L) next
    ab <- expand.grid(pi,ni)
    v[[s]] <- sign(X[ab[,1],,drop=FALSE]-X[ab[,2],,drop=FALSE])
    w[[s]] <- rep(1/(length(pi)+length(ni)),nrow(ab))
  }
  w <- unlist(w)
  rootw <- sqrt(w/sum(w))
  # Augmented least squares via QR, independent of the normal equations.
  T <- rbind(do.call(rbind,v)*rootw,diag(length(gn)))
  lm.fit(T,c(rootw,rep(0,length(gn))))$coefficients
}
co <- cbind(qq("ARID1A"),qq("PIK3CA"))
d <- openxlsx::read.xlsx(file.path(ext,'13000_2023_1358_MOESM2_ESM.xlsx'),sheet='mutation spectrum',check.names=FALSE)
e <- openxlsx::read.xlsx(file.path(ext,'13000_2023_1358_MOESM3_ESM.xlsx'),sheet='Raw RPKM data',check.names=FALSE)
id1 <- as.integer(d[[1]]);id2 <- as.integer(sub('[^0-9].*$','',names(e)[-1]))
ix <- sort(intersect(id1,id2)); stopifnot(length(ix)==92, !anyDuplicated(ix), !anyDuplicated(id2))
sel <- match(ix,id1)
flag <- function(k)as.integer(!is.na(d[[k]][sel])&nzchar(trimws(d[[k]][sel])))
g <- flag("ARID1A")+2*flag("PIK3CA")
stopifnot(all(tabulate(g+1,nbins=4)==c(29,19,14,30)))
ex <- as.matrix(e[match(gn,trimws(e[[1]])),1+match(ix,id2)])
storage.mode(ex) <- "double"; stopifnot(all(is.finite(ex)))
pairs <- combn(92,2)
p <- t(co)%*%sign(ex[,pairs[1,]]-ex[,pairs[2,]])
dec <- sign(p)*(abs(p)>1e-12)
v <- lapply(1:2,function(k){a<-matrix(0,92,92);a[t(pairs)]<-dec[k,];a-t(a)})
direct <- expand.grid(which(g==1),which(g==2))
cor1 <- v[[1]][as.matrix(direct)]>0
cor2 <- v[[2]][as.matrix(direct)]<0
cat('counts',sum(cor1),sum(cor2),sum(cor1&cor2),sum(!cor1&!cor2),'\n')
cat('co',as.vector(co),'\n')
cat('labels',g,'\n')
cat('votes',as.vector(dec),'\n')
cat('margins',as.vector(p),'\n')
