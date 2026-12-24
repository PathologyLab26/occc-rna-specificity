# Base R + openxlsx. Use the original RDS and Excel tables; no Python coefficients or scores.
options(warn=1, digits=17)
arg <- commandArgs(trailingOnly=TRUE)
if (length(arg)==1L) arg<-readLines(arg[1],encoding='UTF-8',warn=FALSE)
root <- arg[1]
bol <- file.path(root,'01_Bolton')
ext <- file.path(root,'02_Struzinska')
source_data<-arg[2];o<-arg[3];ft<-read.csv(arg[4],fileEncoding='UTF-8-BOM')
ft<-ft[ft[,6]==1,];gn<-ft[,1];gid<-ft[,2]
readt <- function(x) read.csv(file.path(o,x),fileEncoding="UTF-8-BOM",colClasses="character",check.names=FALSE)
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
bfull<-b[which(!is.na(id)&!(duplicated(id)|duplicated(id,fromLast=TRUE))&c0$tumour_type_bin[i]=='primary' &
 b$has_leukgen_data=='TRUE' & b$ARID1A %in% c("0","1") & b$PIK3CA %in% c("0","1")),]
stopifnot(nrow(bfull)==412)
keep <- which(keep)
b <- b[keep,];rn <- rna[keep];stopifnot(nrow(b)==197,length(unique(rn))==197)
M <- readRDS(file.path(bol,"CCOC.RNAseq.normalized.rds"))
if(is.list(M) && is.null(dim(M))) M <- M[[1]]
X <- t(as.matrix(M)[gid,rn])
stopifnot(all(is.finite(X)))
fit0 <- function(keep,y0){
 y0<-as.integer(y0)
  v <- list(); w <- list()
  for (s in unique(b$site)){
    pi <- which(keep & b$site==s & y0=='1')
    ni <- which(keep & b$site==s & y0=='0')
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
use<-b$PTEN=="0"&b$PIK3R1=="0"
co2<-function(active)cbind(fit0(active,b$ARID1A),fit0(active,b$PIK3CA))
co<-co2(TRUE)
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
rleft<-flag('PTEN')+flag('PIK3R1')==0
ref<-readt("02_direct.csv")
for(used in c(TRUE,FALSE)){
 for(delected in c(TRUE,FALSE)){
  z<-if(used)co else co2(use)
  keep0<-if(delected)rep(TRUE,92)else rleft
  ab<-as.matrix(expand.grid(which(g==1&keep0),which(g==2&keep0)))
  vx<-sign(t(z)%*%sign(ex[,ab[,1]]-ex[,ab[,2]]))
  want<-as.numeric(unlist(ref[ref$training==ifelse(used,"all","noR") & ref$test==ifelse(delected,"all","noR"),c("pairs","A_wins","P_wins","same")],use.names=FALSE))
  found<-c(nrow(ab),sum(vx[1,]>0),sum(vx[2,]<0),sum(vx[1,]==vx[2,]))
  stopifnot(all(want==found))
  cat("case restriction",used,delected,found,"\n")
 }
}
hot<-c('E542K','E545A','E545D','E545G','E545K','Q546E','Q546K','Q546L','Q546R','H1047L','H1047R','H1047Y')
observed<-readt("09_exact.csv")
samples<-rbind(readt('01_groups.csv'),readt('07_DNA.csv'),readt('08_CGMH.csv'))
verify<-function(co,what,a,p,r,h){
 z<-observed[observed$cohort==co&observed$scope==what,]
 t0<-samples[samples$cohort==co&samples$scope==what,]
 stopifnot(all(!h|p),length(r)==length(a),length(a)==length(p),nrow(z)==3)
 for(m in c("all","1","0")){
   inc<-a==(m=="1")|m=="all"
   check<-c(sum(inc),sum(h&inc),sum(p&!h&inc),sum(!p&r&inc),sum(!p&!r&inc))
   nom<-as.numeric(unlist(z[z$A==m,4:8],use.names=FALSE))
   stopifnot(all(check==nom))
   if(m=='all')cat('counts',co,what,check,'\n')
 }
 for(ap in c("00","10","01","11")){
  k<-a==(substr(ap,1,1)=='1') & p==(substr(ap,2,2)=='1')
  stopifnot(all(c(sum(k),sum(k&r))==as.numeric(unlist(t0[t0$AP==ap,c('n','either_extra')],use.names=FALSE))))
 }
}
mut<-R("masterdf.som.onco.minimum.txt")
ids_b<-unique(mut$TARGET_NAME[mut$gene=='PIK3CA'&gsub('^p[.]','',mut$VAG_PROTEIN_CHANGE)%in%hot])
for(j in 1:2){
 bb<-if(j==1)bfull else b
 verify("Bolton",c("DNA set","paired")[j],bb$ARID1A==1,bb$PIK3CA==1,bb$PTEN==1|bb$PIK3R1==1,bb$TARGET_NAME%in%ids_b)
}
cc<-file.path(source_data,'CGMH')
ca<-read.csv(file.path(cc,'CGMH-OCCC-table.csv'))
maf<-data.table::fread(file.path(cc,'CGMH-OCCC-WES.maf'),select=c('Hugo_Symbol','Tumor_Sample_Barcode','Variant_Classification','aaChange'))
cf<-maf[maf$Hugo_Symbol=='PTEN' & maf$Variant_Classification%in%c('Missense_Mutation','Nonsense_Mutation'),]
hc<-maf$Tumor_Sample_Barcode[maf$Hugo_Symbol=='PIK3CA' & gsub('p[.]','',maf$aaChange)%in%hot]
verify("Chao","reported plus PTEN coding",ca$ARID1A!='Wild type',ca$PIK3CA!='Wild type',ca$PIK3R1!='Wild type'|ca$ID%in%cf$Tumor_Sample_Barcode,ca$ID%in%hc)
m<-file.path(source_data,"cBio","msk_impact_50k_2026")
js<-function(n,base=m)jsonlite::fromJSON(file.path(base,paste0(n,'.json')))
a<-js('50kids',dirname(m));b1<-js('specimen')
a<-a[a$value=='CCOV'&a$sampleId %in% b1$sampleId[b1$value=='Primary'],]
ms<-a$sampleId[a$patientId%in%names(which(table(a$patientId)==1))]
ids<-function(g){
 v<-js(g)
 v[v$sampleId%in%ms&v$mutationStatus=='SOMATIC',]
}
ap<-ids(8289)$sampleId;pp<-ids(5290);rp<-c(ids(5295)$sampleId,ids(5728)$sampleId)
verify("MSK-50K","one primary",ms%in%ap,ms%in%pp$sampleId,ms%in%rp,ms%in%pp$sampleId[pp$proteinChange%in%hot])
yf<-list.files(file.path(source_data,"PMC10243386"),pattern="2772.xlsx",full.names=TRUE)
yc<-openxlsx::read.xlsx(yf,check.names=FALSE)
yk<-unique(yc$Sample_ID)
idg<-function(g)yk%in%yc$Sample_ID[yc$Gene==g]
verify("Ye","listed IDs only",idg('ARID1A'),idg('PIK3CA'),idg("PTEN")|idg("PIK3R1"),yk%in%yc$Sample_ID[yc$Gene=='PIK3CA' & gsub('^p[.]','',yc$Description)%in%hot])
h<-b$TARGET_NAME%in%ids_b
bg0<-ifelse(h,'H',ifelse(b$PIK3CA==1,'O',ifelse(use,'N','R')))
tt<-readt('17_target.csv')
n<-0
for(meth in unique(tt$train)){
 act<-if(meth=='H vs O')b$PIK3CA==1 else rep(TRUE,nrow(b))
 y0<-if (meth=='P') b$PIK3CA==1 else h
 co<-sapply(unique(b$site),function(src)fit0(act & b$site!=src,y0))
 for(idx in which(tt$train==meth)){
  row<-tt[idx,];ok<-if(row$scope=='noR')use else rep(TRUE,nrow(b))
  grid<-as.matrix(expand.grid(which(bg0%in%strsplit(row$left,'')[[1]]&ok),which(bg0%in%strsplit(row$right,'')[[1]]&ok)))
  grid<-grid[b$ARID1A[grid[,1]]==b$ARID1A[grid[,2]] & b$site[grid[,1]]==b$site[grid[,2]],,drop=FALSE]
  sc<-colSums(co[,b$site[grid[,1]],drop=FALSE]*t(sign(X[grid[,1],,drop=FALSE]-X[grid[,2],,drop=FALSE])))
  stopifnot(nrow(grid)==as.integer(row$pairs),sum(sc>1e-12)+.5*sum(abs(sc)<=1e-12)==as.numeric(row$wins))
  n<-n+1
 }
}
cat("PASS independently regenerated",n,"internal target and comparator point estimates from RDS by augmented QR.\n")

# Entire COEUR omission, including training within every other held-out prediction.
expected<-readt("24_target_exclude.csv")
for(meth in unique(tt$train)){
 act<-if(meth=='H vs O')b$PIK3CA==1 else rep(TRUE,nrow(b))
 y0<-if (meth=='P') b$PIK3CA==1 else h
 sub<-b$site!='COEUR'
 co<-sapply(unique(b$site[sub]),function(src)fit0(sub&act & b$site!=src,y0))
 grid<-as.matrix(expand.grid(which(h&sub),which(bg0=='O'&sub)))
 grid<-grid[b$ARID1A[grid[,1]]==b$ARID1A[grid[,2]] & b$site[grid[,1]]==b$site[grid[,2]],,drop=FALSE]
 sc<-colSums(co[,b$site[grid[,1]],drop=FALSE]*t(sign(X[grid[,1],,drop=FALSE]-X[grid[,2],,drop=FALSE])))
 row<-expected[expected$train==meth&expected$source_removed_entirely=='COEUR',]
 stopifnot(nrow(grid)==as.integer(row$pairs),sum(sc>1e-12)+.5*sum(abs(sc)<=1e-12)==as.numeric(row$wins))
}
# Rebuild the entire rectangle using all subsets of rows; optimize over remaining columns.
same<-v[[1]][g==1&rleft,g==2&rleft]==v[[2]][g==1&rleft,g==2&rleft]
stopifnot(identical(dim(same),c(18L,14L)),sum(same)==171)
br<-readt("21_rectangle.csv")
for(na in 1:nrow(same)){
  sets<-combn(18,na)
  mat<-matrix(0,ncol(sets),18)
  mat[cbind(rep(seq_len(nrow(mat)),each=na),as.vector(sets))]<-1
  scores<-mat%*%same
  # Exact row-specific histograms, taking cumulative totals in ascending order.
  low<-matrix(0,nrow(mat),14);taken<-rep(0,nrow(mat))
  for(q in 0:na){
    k<-rowSums(scores==q)
    for(j in 1:14)low[,j]<-low[,j]+q*pmin(k,pmax(0,j-taken))
    taken<-taken+k
  }
  hi<-low[,14]-cbind(low[,13:1,drop=FALSE],0)
  expected<-br[as.integer(br$omit_A)==18-na,]
  stopifnot(identical(as.integer(expected$omit_P),13:0),
    all(apply(low,2,min)==as.integer(expected$min_same)),all(apply(hi,2,max)==as.integer(expected$max_same)))
}
cat("PASS all 252 rectangle bounds enumerated on opposite axis and all three complete largest-source exclusions.\n")
