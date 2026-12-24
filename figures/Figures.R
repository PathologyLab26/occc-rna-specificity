# Rebuild plots from source CSV, R 4.5.0 with ragg. Run within this folder, or give script directory as argument.
a0=commandArgs(trailingOnly=TRUE)
if(length(a0)&&dir.exists(file.path(a0[1],"data"))) setwd(a0[1])
stopifnot(dir.exists("data"))
if(.Platform$OS.type=="windows")invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
options(stringsAsFactors=FALSE,warn=1)
readF=function(s) read.csv(file.path("data",paste0(s,".csv")),fileEncoding="UTF-8-BOM",na.strings=c("NA"),check.names=FALSE)
dir.create("out",showWarnings=FALSE)
library(ragg)
W=500; fam="Arial"
A="#19648C"; P="#BA5225"; teal="#007968"; wine="#822D4C"
blue="#CDE5EF"; honey="#F9E1BE"; pale="#F3F6F7"; border="#94A8B1"; gridcol="#CFDADF"; ink="#203D4A"
four=c("#D8E0E4","#68A7CB","#EDAC77","#347768")
ver=c(main="Main",complete="Complete",gap10="Within 10 pp",gap5="Within 5 pp",depth125="Depth ratio",noCOEUR="Omit COEUR")
ratio=function(v) sprintf("%.2f",v*100)
pct=function(v) paste0(ratio(v),"%")
sgn=function(v)sprintf("%+.2f",v*100)
colr=function(k) ifelse(k=="A",A,P)
pchr=function(k) ifelse(k=="A",21,23)
put=function(x,y,s,sz=9.6,b=FALSE,m=0,col="black",maxw=Inf,rot=0){
 if(length(s)==0)return(invisible())
 f=if(b)2 else 1
 siz=sz
 if(is.finite(maxw)){
  natural=max(strwidth(s,cex=sz/10,font=f,units="user"))
  if(natural>maxw) siz=sz*maxw/natural
  if(siz<7.65)warning(paste("Tiny",round(siz,1),s[1]))
 }
 text(x,y,labels=s,font=f,adj=c(m,.5),cex=siz/10,col=ifelse(tolower(col)%in%c("white","#ffffff"),"white","black"),srt=rot)
}
C=function(x,y,s,sz=9.6,b=FALSE,...)put(x,y,s,sz,b,.5,...)
R=function(x,y,s,sz=9.6,b=FALSE,...)put(x,y,s,sz,b,1,...)
seg=function(x,y,u,v,cl=gridcol,l=1,k=1)segments(x,y,u,v,col=cl,lwd=l,lty=k,lend="butt")
bg=function(x,y,u,v,cl=pale,edge=NA,l=1)rect(x,y,u,v,col=cl,border=edge,lwd=l)
titleP=function(x,y,k,s,w=456){put(x,y,k,13.7,TRUE);put(x+18,y+.3,s,11.2,TRUE,maxw=w)}
key=function(x,y,cl,s,w=150){bg(x,y-4,x+8,y+4,cl);put(x+13,y,s,9.3,maxw=w)}
dot=function(x,y,k,sz=1.26,filled=TRUE)points(x,y,pch=pchr(k),cex=sz,col=colr(k),bg=if(filled)colr(k)else"white",lwd=1.4)
legendAP=function(x,y){
 dot(x,y,"A",1.17);put(x+8,y,"ARID1A",9.1);dot(x+61,y,"P",1.28);put(x+69,y,"PIK3CA",9.1)
}
axisx=function(f,at,yt,yb,labels=at,v=NA,axis=TRUE,top=FALSE){
 seg(f(at),yt,f(at),yb,gridcol,.85)
 if(!is.na(v))seg(f(v),yt,f(v),yb,"#566D79",1.25,2)
 if(axis)C(f(at),if(top)yt-9 else yb+10,labels,8.9)
}
coord=function(x,x2,l,h)function(t)x+(x2-x)*(t-l)/(h-l)
ci=function(x,y,lo,hi,e,k){
 seg(x(lo),y,x(hi),y,colr(k),1.7);seg(x(c(lo,hi)),y-2,x(c(lo,hi)),y+2,colr(k),1.1);dot(x(e),y,k,1.11)
}
pict=function(n,h,body){
 for(ext in c("png","pdf","eps")){
  fn=file.path("out",paste0("Figure",n,".",ext))
  if(ext=="png")agg_png(fn,width=W/72,height=h/72,units="in",res=450,pointsize=10,background="white")
  else if(ext=="eps") cairo_ps(fn,width=W/72,height=h/72,family=fam,pointsize=10,bg="white",onefile=FALSE,fallback_resolution=600)
  else cairo_pdf(fn,width=W/72,height=h/72,family=fam,pointsize=10,bg="white")
  par(mar=rep(0,4),oma=rep(0,4),xaxs="i",yaxs="i",family=fam,ps=10,cex=1,fg="black",col="black")
  plot.new();plot.window(xlim=c(0,W),ylim=c(h,0))
  body();dev.off()
 }
 cat(n,"saved\n")
}
pict(1,447,function(){
 t=readF("F1_nodes");b=readF("F1_edges")
 pal=c(mint="#D9EEE7",blue=blue,gold=honey,gray="#DEE7E9",light="#F7F9FA")
 for(i in seq_len(nrow(t))){
  a=t[i,];x=a$x+a$w/2;y=a$y+a$h/2
  bg(a$x,a$y,a$x+a$w,a$y+a$h,pal[a$fill],border,.8)
  if(a$first=="")C(x,y,a$title,10.65,TRUE,maxw=a$w-11)
  else{C(x,y-12,a$title,10.2,TRUE,maxw=a$w-11);C(x,y+1,a$first,9.35,maxw=a$w-11);C(x,y+13,a$second,9.35,maxw=a$w-11)}
 }
 for(i in seq_len(nrow(b))){
  a=b[i,];seg(a$x,a$y,a$endx,a$endy,ink,1.25)
  if(a$head==1){
   if(a$x==a$endx)polygon(a$x+c(-2.6,0,2.6),a$endy+c(-5,-.4,-5),col=ink,border=NA)
   else polygon(a$endx+c(-4.8,-.3,-4.8),a$endy+c(-2.6,0,2.6),col=ink,border=NA)
  }
 }
})
# i indexes A-only, j P-only. Each cell contains the joint result of two decisions.
matrixPart=function(z,x,y,w,h,ax=TRUE){
 nr=max(z$i);nc=max(z$j)
 stopifnot(all(abs(z$A)==1 & abs(z$P)==1),nrow(z)==nr*nc)
 id=ifelse(z$A==1,ifelse(z$P==1,1,2),ifelse(z$P==1,3,4))
 pal=c("#197563","#BAD8EE","#F4C490","#883659")
 for(i in 1:nrow(z)){
  x0=x+(z$j[i]-1)*w;y0=y+(z$i[i]-1)*h
  bg(x0+.28,y0+.28,x0+w-.28,y0+h-.28,pal[id[i]])
  if(id[i]%in%c(1,4))C(x0+w*.5,y0+h*.47,if(id[i]==1)"+"else"-",min(h*.93,12),TRUE,col="white")
 }
 if(ax){
  C(x+seq(.5,nc-.5)*w,y-7,1:nc,8.0)
  R(x-4,y+seq(.5,nr-.5)*h,1:nr,8.1)
 }
 tabulate(id,nbins=4)
}
matrixLegend=function(cnt,x,y,step=20,w=143){
 pal=c("#197563","#BAD8EE","#F4C490","#883659")
 labs=c("Both correct","Only A correct","Only P correct","Both wrong")
 for(i in 1:4){
  h=y+(i-1)*step
  bg(x,h-5,x+10,h+5,pal[i])
  if(i%in%c(1,4))C(x+5,h,if(i==1)"+"else"-",9.6,TRUE,col="white")
  put(x+16,h,labs[i],9.4);R(x+w,h,cnt[i],9.7,TRUE)
 }
}
pict(2,548,function(){
 d=readF("F2_estimates");z=readF("F2_matrix");u=readF("F2_decompose")
 titleP(7,12,"A","Concordance in the external cohort");legendAP(370,12)
 put(9,34,"Comparison",9.2,TRUE);C(249,34,"Pairwise concordance (%)",9.2,TRUE);C(426,34,"Estimate (interval)",9.2,TRUE)
 f=coord(150,350,20,100);axisx(f,seq(20,100,20),46,140,seq(20,100,20),50)
 for(j in 1:3){
  h=c("T","S","D")[j];y=58+(j-1)*34
  put(9,y-5,c("Overall","Other gene fixed","Only A versus only P")[j],9.7,TRUE)
  put(9,y+7,c("92 cases, 95%","92 cases, 97.5%","33 cases, 97.5%")[j],9.1)
  for(k in 1:2){
   r=d[d$metric==h&d$rule==c("A","P")[k],]
   hi=y+c(-6,6)[k]
   ci(f,hi,r$lo*100,r$hi*100,r$estimate*100,r$rule)
   C(427,hi,paste0(ratio(r$estimate)," (",ratio(r$lo)," to ",ratio(r$hi),")"),9.1)
  }
 }

 seg(7,165,492,165)
 titleP(7,180,"B","Which comparisons entered the overall rate?")
 mcols=c("#C9DDE8","#9FC8D8","#2B7265","#E3A156")
 for(i in 1:2){
   v=u[u$rule==c("A","P")[i],]
   stopifnot(all(v$stratum==c("C0","C1","B","D")))
   y=220+25*(i-1);x=56+436*c(0,cumsum(v$totalWeight))
   for(j in 1:4){
    if(i==1)C(c(107,207,342,465)[j],200,c("Other unrecorded","Other recorded","Both vs neither","Direct")[j],9.1,TRUE)
    bg(x[j],y-10,x[j+1]-.6,y+10,mcols[j])
    C((x[j]+x[j+1])/2,y,pct(v$totalWeight[j]),9.3,TRUE,col=if(j==3)"white" else ink)
   }
   put(8,y,paste(c("A","P")[i],format(sum(v$pairs),big.mark=",")),9,TRUE)
 }
 put(8,269,"S averages the first two strata equally. The final stratum alone determines D.",9.4)
 seg(7,283,492,283)
 titleP(7,300,"C","When the two correct choices were different")
 id=ifelse(z$A==1,ifelse(z$P==1,1,2),ifelse(z$P==1,3,4))
 cnt=tabulate(id,nbins=4);stopifnot(all(cnt==c(62,85,96,23)))
 pal=c("#197563","#BAD8EE","#F4C490","#883659")
 b=8+484*c(0,cumsum(cnt)/sum(cnt))
 for(j in 1:4){
  bg(b[j],318,b[j+1]-.6,342,pal[j])
  C(mean(b[j:(j+1)]),330,cnt[j],10.5,TRUE,col=if(j%in%c(1,4))"white" else ink)
 }
 for(j in 1:4)key(c(8,132,257,390)[j],358,pal[j],c("Both correct","Only A correct","Only P correct","Both wrong")[j],104)
 bg(7,374,493,400,pale)
 put(16,387,"Same choice in direct pairs",10.2,TRUE);R(481,387,sprintf("(%d + %d) / %d = %.2f%%  (%d pairs)",cnt[2],cnt[3],sum(cnt),100*sum(cnt[2:3])/sum(cnt),sum(cnt[2:3])),10.2,TRUE)
 seg(7,411,493,411)
 titleP(7,428,"D","How much did separate rules add to one shared rule?")
 z=readF("F2_shared")
 z=z[z$series=="Primary"&substr(z$measure,1,1)=="S",]
 put(8,451,"Target",9.2,TRUE)
 C(88,451,"Separate S",9.2,TRUE)
 C(158,451,"Shared S",9.2,TRUE)
 C(280,451,"Difference (pp)",9.2,TRUE)
 R(492,451,"Paired 95% interval",9.2,TRUE)
 f=coord(202,354,-12,12)
 axisx(f,c(-10,-5,0,5,10),461,505,c("-10","-5","0","5","10"),0)
 for(j in 1:2){
   k=c("A","P")[j]
   r=z[z$measure==paste0("S_",k)&z$resampling=="Both",]
   e=r[r$method=="Separate_minus_mean",]
   m=r$estimate[r$method=="Mean"];a=r$estimate[r$method=="Separate"]
   stopifnot(length(m)==1,abs(a-m-e$estimate)<1e-10)
   y=472+21*(j-1)
   put(8,y,c("ARID1A","PIK3CA")[j],9.4,TRUE)
   C(88,y,pct(a),9.6)
   C(158,y,pct(m),9.6)
   ci(f,y,e$lower*100,e$upper*100,e$estimate*100,k)
   R(492,y,sprintf("%+.2f [%+.2f, %+.2f]",100*e$estimate,100*e$lower,100*e$upper),9.4)
 }
 put(8,534,"Post hoc. Both cohorts were resampled and the rules were refitted in each draw.",9.2)

})
pict(3,461,function(){
 d=readF("F3_profiles");o=readF("F3_shuffle");m=readF("F3_paired_change")
 m$label[2]="Same choice, A only vs P only"
 band=function(x,lo,hi,mid,y,cl=teal,pt=21,sz=1.13){
   seg(x(lo),y,x(hi),y,cl,1.65);seg(x(c(lo,hi)),y-2.1,x(c(lo,hi)),y+2.1,cl,1.12)
   points(x(mid),y,pch=pt,cex=sz,col=cl,bg=cl,lwd=1)
 }
 titleP(7,12,"A","How often both rules selected the same tumor within a group")
 put(9,34,"DNA records",9.3,TRUE);R(123,34,"Cases",9.2,TRUE)
 R(198,34,"Same / pairs",9.2,TRUE)
 C(305,34,"Same choice (%)",9.3,TRUE)
 R(492,34,"Rate (interval)",9.2,TRUE)
 bg(6,115,494,134,mint<-"#E0F1EA")
 bg(6,136,494,155,"#F2F5F7")
 seg(7,43,492,43,border);seg(7,114,492,114,border)
 scale=coord(214,394,.4,.925)
 axisx(scale,c(.4,.5,.6,.7,.8,.9),44,155,labels=seq(40,90,10),v=.5)
 for(i in seq_len(nrow(d))){
   h=c(53,70,87,104,124.5,145.5)[i];j=d[i,]
   put(9,h,j$label,9.4,i>=5,maxw=88);R(123,h,j$people,9.3)
   R(198,h,paste0(j$same," / ",format(j$pairs,big.mark=",")),9.35)
   band(scale,j$lo,j$hi,j$rate,h,if(i==6)wine else teal,if(i>=5)23 else 21)
   R(492,h,sprintf("%.2f [%.2f, %.2f]",100*j$rate,100*j$lo,100*j$hi),9.2,i>=5,maxw=94)
 }
 titleP(7,187,"B","Both training labels shuffled together within each source")
 put(9,208,"Test / training set",9.25,TRUE)
 R(182,208,"Observed",9.25,TRUE);C(275,208,"Shuffled training (%)",9.25,TRUE)
 R(490,208,"Median (middle 95%)",9.25,TRUE);seg(7,216,492,216,border)
 f=coord(202,379,.25,.83)
 axisx(f,seq(.3,.8,.1),219,291,labels=seq(30,80,10),v=.5)
 for(i in 1:4){
   h=228+17.4*(i-1);a=o[i,];cl=if(i==4)wine else teal
   put(9,h,a$label,9.2,maxw=121);R(182,h,pct(a$rate),9.4,TRUE)
   band(f,a$lo,a$hi,a$center,h,"#526875",22,.99)
   points(f(a$rate),h,pch=23,bg=cl,col=cl,cex=1.31)
   R(492,h,sprintf("%.2f [%.2f, %.2f]",100*a$center,100*a$lo,100*a$hi),9.2,maxw=94)
 }
 titleP(7,320,"C","Change after matching the other gene during training")
 put(9,341,"Primary series",9.25,TRUE)
 R(199,341,"Standard",9.2,TRUE);R(249,341,"Matched",9.2,TRUE);C(335,341,"Difference (pp)",9.25,TRUE)
 R(492,341,"Change (95% interval)",9.1,TRUE,maxw=99)
 bg(6,349,494,381,mint);seg(7,349,492,349,border);seg(7,381,492,381,border)
 f=coord(259,398,-.24,.2)
 axisx(f,c(-.2,-.1,0,.1,.2),350,445,labels=c(-20,-10,0,10,20),v=0)
 for(i in seq_len(nrow(m))){
   a=m[i,];h=c(357,373,391,407,423,439)[i]
   put(9,h,a$label,9.35,FALSE,maxw=149);R(199,h,pct(a$ordinary),9.17)
   R(249,h,pct(a$matched),9.17)
   band(f,a$lo,a$hi,a$rate,h,if(i<=2)teal else ink)
   R(492,h,sprintf("%+.2f [%+.2f, %+.2f]",100*a$rate,100*a$lo,100*a$hi),8.7,maxw=91)
 }
})
interval13=function(f,y,e,l,u,colour=teal,style=21){
 seg(f(l),y,f(u),y,colour,1.65)
 seg(f(c(l,u)),y-2.5,f(c(l,u)),y+2.5,colour,1.15)
 points(f(e),y,pch=style,cex=1.2,bg=colour,col=colour)
}
pict(4,421,function(){
 titleP(7,12,"A","PTEN or PIK3R1 records in five DNA series")
 z=readF("F4_context");d=readF("F4_extra");t=readF("F4_restrictions")
 stopifnot(nrow(z)==20,nrow(t)==45)
 put(9,34,"Study",9.2,TRUE)
 for(j in 1:4){
  x=97+(j-1)*100;C(x+47,34,c("Neither","ARID1A only","PIK3CA only","Both")[j],9.35,TRUE)
  for(i in 1:5){
   h=58+(i-1)*26
   r=z[(i-1)*4+j,]
   cl=c("#DEE6EC","#B5D6E9","#F7D1AA","#B4DAD0")[j]
   if(j==1)put(9,h,r$study,9.45,TRUE,maxw=84)
   bg(x,h-11,x+94,h+11,pale)
   bg(x,h-11,x+94*r$estimate,h+11,cl)
   C(x+47,h,sprintf("%d/%d  (%.1f%%)",r$k,r$n,100*r$estimate),9.3,j%in%c(2,3),maxw=90)
  }
 }
 put(8,185,"Each bar starts at zero and ends at the recorded fraction of that group.",9.1)
 seg(7,197,492,197)
 titleP(7,212,"B","A-only and P-only tumors in the primary external comparison")
 put(9,234,"Eligible records",9.05,TRUE)
 for(j in 1:4)C(c(200,283,360,450)[j],234,c("Patients","A correct","P correct","Same choice")[j],9.1,TRUE)
 for(i in 1:2){
  h=c(250,269)[i]
  q=d[d$training=="all"&d$test==c("all","noR")[i],]
  if(i==2)bg(7,h-9,493,h+9,pale)
  put(9,h,c("All direct pairs","No PTEN or PIK3R1 record")[i],9.45)
  C(200,h,paste(q$A_only,"vs",q$P_only),9.4)
  for(j in 1:3)C(c(283,360,450)[j],h,paste(c(q$A_wins,q$P_wins,q$same)[j],"/",q$pairs),9.4,j==3)
 }
 seg(7,288,492,288)
 titleP(7,303,"C","Agreement within the same ARID1A and PIK3CA groups")
 t=t[t$AP=="All",][c(1,3,4,7,9),]
 f=coord(235,420,.45,.85);axisx(f,seq(.5,.8,.1),319,397,seq(50,80,10),.5)
 for(i in 1:5){
  h=327+(i-1)*15.5;r=t[i,]
  put(9,h,c("No further restriction","PTEN and PIK3R1 fixed","TP53 fixed","Cell fraction gap at most 10 pp","All three conditions")[i],9.3,maxw=150)
  R(222,h,paste0(r$same," / ",format(r$pairs,big.mark=",")),9.35)
  seg(f(.5),h,f(r$W),h,teal,1.4);points(f(r$W),h,pch=21,bg=teal,col=teal,cex=1.16)
  R(491,h,pct(r$W),9.3,TRUE)
 }
})
pict(5,436,function(){
 a=readF("F5_capture");d=readF("F5_select");e=readF("F5_without")
 titleP(7,12,"A","Which records match one of 12 specified PIK3CA substitutions?")
 key(8,34,teal,"Any PIK3CA record",124);key(172,34,wine,"Any record in PIK3CA, PTEN or PIK3R1",294)
 put(8,53,"DNA series",9.3,TRUE);R(174,53,"Matches",9.3,TRUE);C(289,53,"Fraction matching (%)",9.3,TRUE);R(491,53,"Exact 95% interval",9.3,TRUE)
 f=coord(194,378,.2,1)
 axisx(f,seq(.2,1,.2),62,184,seq(20,100,20))
 for(i in 1:4){
  h=76+(i-1)*30
  r=a[2*i-1,];put(8,h,paste0(r$study," (",r$series_n,")"),9.6,TRUE)
  if(i<4)seg(7,h+15,493,h+15)
  for(j in 1:2){
   y=h+c(-6.2,6.2)[j];q=a[(i-1)*2+j,];cl=c(teal,wine)[j]
   R(174,y,paste(q$k,"/",q$n),9.3,TRUE,col=cl)
   interval13(f,y,q$estimate,q$lo95,q$hi95,cl,if(j==1)21 else 22)
   R(490,y,sprintf("%.1f [%.1f, %.1f]",q$estimate*100,q$lo95*100,q$hi95*100),9.25)
  }
 }
 seg(7,207,493,207);titleP(7,223,"B","Internal RNA comparison within PIK3CA-recorded tumors")
 put(8,243,"Train on",9.2,TRUE);R(209,243,"Selected / pairs",9.2,TRUE);C(306,243,"Selection rate (%)",9.2,TRUE);R(491,243,"95% interval",9.2,TRUE)
 f=coord(224,391,.2,.9);axisx(f,c(.2,.4,.6,.8),254,314,seq(20,80,20),.5)
 labs=c("Any PIK3CA record","Listed vs all others","Listed vs other PIK3CA")
 for(i in 1:3){
   r=d[i,];h=264+(i-1)*20
   put(8,h,labs[i],9.5,i==1);R(209,h,paste(r$wins,"/",r$pairs),9.4,TRUE)
   interval13(f,h,r$observed,r$lo95,r$hi95,c(P,teal,ink)[i])
   R(491,h,sprintf("%.1f [%.1f, %.1f]",r$observed*100,r$lo95*100,r$hi95*100),9.3)
 }
 titleP(7,345,"C","Excluding COEUR from both training and testing")
 e=e[e$source_removed_entirely=="COEUR",];stopifnot(nrow(e)==3)
 put(8,365,"Same three targets, 36 remaining pairs from five sources",9.4)
 for(i in 1:3){
  r=e[i,];h=384+(i-1)*17
  put(8,h,labs[i],9.4);R(209,h,paste(r$wins,"/",r$pairs),9.3,TRUE)
  bg(225,h-4,411,h+4,pale);bg(225,h-4,225+186*r$rate,h+4,c(P,teal,ink)[i])
  seg(318,h-6,318,h+6,ink,1.1,2);R(491,h,pct(r$rate),9.4,TRUE)
 }
})
pict(6,545,function(){
 t=readF("F2_estimates");d=readF("F6_scalar");b=readF("F6_auc");z=readF("F6_cycles")
 titleP(7,12,"A","Direct comparisons in the same 33 external cases")
 put(8,35,"Model",9.35,TRUE);C(166,35,"Rule",9.2,TRUE);C(270,35,"Direct concordance (%)",9.2,TRUE);R(492,35,"Estimate (interval)",9.2,TRUE)
 f=coord(185,375,.1,1);axisx(f,seq(.2,1,.2),45,200,seq(20,100,20),.5)
 for(i in 1:4){
   y=64+(i-1)*39
   put(8,y-6,c("Pairwise rule","Adapted mpmp","Elastic net","Elastic net")[i],9.6,TRUE)
   put(8,y+6,c("Primary, 97.5% intervals","Single score, 95%","Minimum deviance, 95%","One standard error, 95%")[i],9.0,maxw=128)
   if(i<4)seg(7,y+19,493,y+19)
   for(j in 1:2){
    k=c("A","P")[j];h=y+c(-7,7)[j]
    if(i==1){r=t[t$metric=="D"&t$rule==k,];v=c(r$estimate,r$lo,r$hi)}else{
     a=d[d$measure=="D"&d$rule==k&d$method==c("mpmp","min","1se")[i-1],];v=c(a$value,a$low,a$high)
    }
    C(166,h,k,9.4,TRUE,col=colr(k));ci(f,h,v[2],v[3],v[1],k)
    R(492,h,sprintf("%.2f [%.2f, %.2f]",v[1]*100,v[2]*100,v[3]*100),9.2)
   }
 }
 seg(7,223,492,223)
 titleP(7,240,"B","Why some pairwise choices cannot come from one score per tumor")
 xx=c(41,143,92);yy=c(326,326,271)
 for(i in 1:3){
   j=if(i==3)1 else i+1
   arrows(.83*xx[i]+.17*xx[j],.83*yy[i]+.17*yy[j],.17*xx[i]+.83*xx[j],.17*yy[i]+.83*yy[j],col=ink,lwd=1.55,length=.075,angle=24)
   points(xx[i],yy[i],pch=21,cex=3.08,col=ink,bg=pale);C(xx[i],yy[i],c("i","j","k")[i],10,TRUE)
 }
 put(185,265,"Arrows point to the specimen chosen in each pair.",9.4)
 put(185,284,"Cyclic choices among all 92 primary cases",9.6,TRUE)
 z=z[z$group=="All",]
 for(i in 1:2){r=z[i,];h=289+18*i
  put(186,h,c("ARID1A","PIK3CA")[i],9.5,TRUE,col=colr(r$target))
  R(487,h,paste0(format(r$cycles,big.mark=",")," of ",format(r$triples,big.mark=",")," triples (",pct(r$fraction),")"),9.4)
 }
 seg(7,351,493,351)
 titleP(7,369,"C","How often did the PIK3CA elastic net select the same genes?")
 z=readF("F6_stability")
 z=z[z$target=="P"&z$design=="Resample",]
 z=z[match(c("Reselect","Fixed"),z$penalty),]
 stopifnot(nrow(z)==2,all(z$number==500))
 put(8,390,"500 development resamples",9.4,TRUE)
 key(239,390,teal,"Penalty reselected",107);key(377,390,"#A8C7DD","Penalty fixed",94)
 f=coord(181,425,0,250);axisx(f,seq(0,250,50),403,499)
 t=as.matrix(z[,c("intercept_only","includes_BRCA1_FOXO1","exactly_BRCA1_FOXO1")])
 for(j in 1:3){
   y=418+33*(j-1)
   put(9,y,c("No RNA predictors","BRCA1 and FOXO1 included","BRCA1 and FOXO1 only")[j],9.45,TRUE,maxw=160)
   for(i in 1:2){
    h=y+c(-6.3,6.3)[i];v=t[i,j]
    bg(f(0),h-4.6,f(v),h+4.6,c(teal,"#A8C7DD")[i])
    put(f(v)+5,h,v,9.2,TRUE)
   }
 }
 put(8,530,"The last row is a subset of the middle row. Each refit was evaluated in the original 33 cases.",9.1)

})
pict("S1",304,function(){
 d=readF("S1_cases");u=readF("S1_variants")
 titleP(7,12,"A","Distribution of DNA records across cohorts")
 labels=c("Neither","ARID1A only","PIK3CA only","Both")
 for(j in 1:4)key(c(111,189,292,409)[j],36,four[j],labels[j])
 for(i in 1:3){
  y=63+(i-1)*34;cnt=as.numeric(d[i,2:5]);bd=110+378*c(0,cumsum(cnt))/sum(cnt)
  put(8,y-5,d$cohort[i],9.8,TRUE);put(8,y+7,paste("n =",sum(cnt)),9)
  for(j in 1:4){bg(bd[j]+.5,y-12,bd[j+1]-.5,y+12,four[j]);C(mean(bd[j:(j+1)]),y,cnt[j],10.6,TRUE,col=if(j==4)"white"else"black")}
 }
 seg(7,157,492,157)
 titleP(7,175,"B","Patients and variant entries in the development cohort")
 key(10,196,teal,"ARID1A frameshift or nonsense / PIK3CA missense",261);key(309,196,"#D6E1E4","Other types only",130)
 for(i in 1:2){
  y=224+46*(i-1);put(8,y+7,u$gene[i],10.2,TRUE)
  for(j in 1:2){
   h=y+17*(j-1);total=if(j==1)u$patients[i]else u$entries[i]
   spec=if(j==1)u$targetPatients[i]else u$targetEntries[i]
   put(70,h,if(j==1)"Patients"else"Entries",9.0)
   f=coord(115,415,0,136)
   bg(115,h-5,f(total),h+5,"#D6E1E4");bg(115,h-5,f(spec),h+5,teal)
   put(f(total)+7,h,paste0(spec," / ",total),9.1,TRUE)
  }
 }
})
pict("S2",311,function(){
 titleP(7,12,"A","Recurrent disease before the current immunotherapy course")
 labs=c("34 with trial data","29 pretreatment","27 listed profiles","7 A only, 3 P only")
 for(j in 1:4){
  x=6+(j-1)*125;bg(x,30,x+112,56,if(j<4)pale else honey)
  C(x+56,43,labs[j],9.4,TRUE,maxw=106)
  if(j<4)arrows(x+113,43,x+123,43,length=.048,angle=23,col=ink)
 }
 put(8,67,"Two profiles labeled NA were included only in the analysis of 29 pretreatment samples.",9.0)
 put(8,79,"Separate correction of a KRAS call misreported as PIK3CA left 18/34 PIK3CA records.",9.0,TRUE)
 seg(7,87,492,87)
 titleP(7,104,"B","Direct comparison",162)
 C(82,124,"3 P-only cases",9.6,TRUE);C(13,208,"7 A-only cases",9.5,TRUE,rot=90)
 ct=matrixPart(readF("S2_matrix"),32,145,29,16)
 matrixLegend(ct,129,162,22,103)
 titleP(257,104,"C","One case removed at a time",212)
 legendAP(328,126)
 r=readF("S2_loo");f=coord(316,480,0,100);axisx(f,seq(0,100,25),143,269,seq(0,100,25),50)
 for(i in 1:10){
  y=150+(i-1)*12.4;put(260,y,if(r$group[i]=="g10")paste0("A",i)else paste0("P",i-7),9.0)
  seg(f(r$DA[i]*100),y,f(r$DP[i]*100),y,border,1)
  dot(f(r$DA[i]*100),y,"A",.91);dot(f(r$DP[i]*100),y,"P",1)
 }
 seg(257,231,489,231)
 C(397,296,"Direct concordance (%)",9.5,TRUE)
})
pict("S3",342,function(){
 t=readF("S3_paths")
 titleP(7,12,"A","Continuous changes in stromal RNA share");seg(350,12,366,12,A,2);put(370,12,"ARID1A",9.2);seg(420,12,439,12,P,2,2);put(443,12,"PIK3CA",9.2)
 for(j in 1:2){
  h=c("allocation","shared")[j];x=if(j==1)45 else 286;xl=if(j==1)-20 else 0;xr=if(j==1)20 else 50
  C(x+99,36,c("Fixed mean of 20%","Equal shares on both sides")[j],10.1,TRUE)
  f=coord(x,x+195,xl,xr);v=coord(151,50,0,.25)
  axisx(f,seq(xl,xr,10),50,151,seq(xl,xr,10),if(j==1)0 else NA)
  for(z in c(0,.1,.2)){R(x-5,v(z),round(z*100),8.7);seg(x,v(z),x+195,v(z))}
  for(k in c("A","P")){
   d=t[t$path==h&t$rule==k,];lines(f(100*as.vector(rbind(d$start,d$end))),v(rep(d$rate,each=2)),lwd=1.8,col=colr(k),lty=if(k=="A")1 else 2)
  }
  C(x+97,178,c("Offset on the first side (pp)","Common stromal RNA share (%)")[j],9.25)
 }
 C(10,100,"Pairs reversed (%)",9.2,TRUE,rot=90)
 seg(7,194,492,194)
 titleP(7,210,"B","Resampling tissue regions within each OCCC section")
 points(112,231,pch=21,col=ink,bg="white",cex=1.1);put(122,231,"High to high",9.4)
 points(259,231,pch=21,col=ink,bg=ink,cex=1.1);put(269,231,"High to low",9.4)
 d=readF("S3_spatial")
 f=coord(139,469,0,100);axisx(f,seq(0,100,20),245,309,seq(0,100,20))
 for(i in 1:4){
  y=251+(i-1)*17.2;k=d$rule[i];x=f(100*d$hi[i]);x2=f(100*d$lo[i])
  put(9,y,paste0("Section ",d$section[i],"   /   ",if(k=="A")"ARID1A"else"PIK3CA"),9.4)
  seg(x,y,x2,y,colr(k),1.95)
  for(j in 1:2)points(c(x,x2)[j],y,pch=21,bg=if(j==1)"white"else colr(k),col=colr(k),cex=1.2,lwd=1.5)
 }
 C(303,334,"Change in direction across 100 draws (%)",9.3,TRUE)
})
pict("S4",366,function(){
 d=readF("S4_image")
 titleP(7,12,"A","Block correlations",163)
 titleP(240,12,"B","Added features",118)
 titleP(380,12,"C","Alignment",101)
 points(16,36,pch=21,col=ink,bg="white",cex=1.14)
 put(26,36,"Color and position",9.15)
 points(125,36,pch=21,col=teal,bg=teal,cex=1.13);put(134,36,"With image features",9.15)
 C(299,36,"Enhanced minus baseline",9.1);C(438,36,"Aligned minus shifted",9.1)
 f=coord(74,220,-.2,.7);v=coord(259,347,-.2,.25);z=coord(389,484,-.4,.6)
 cond=d$site
 off=(seq_len(nrow(d))-1)*13 + ifelse(cond=="AU",0,ifelse(cond=="JP",11,22))+60
 for(i in which(d$flag==1))bg(5,off[i]-6,494,off[i]+6,"#FCEFD8")
 for(i in c(9,17))seg(5,off[i]-12,494,off[i]-12,border,.8)
 axisx(f,c(-.2,0,.2,.4,.6),51,323,v=0)
 axisx(v,c(-.2,0,.2),51,323,v=0)
 axisx(z,c(-.4,0,.4,.6),51,323,v=0)
 for(i in seq_len(nrow(d))){
  y=off[i];label=paste0(c(AU="AU ",JP="JP ",OC="OCCC ")[cond[i]],d$case[i],if(d$flag[i])" *"else"")
  put(9,y,label,9.05,cond[i]=="OC")
  x=f(d$base[i]);x2=f(d$enhanced[i]);seg(x,y,x2,y,border,1.55)
  points(x,y,pch=21,cex=1.08,col=ink,bg="white",lwd=1.1)
  points(x2,y,pch=16,cex=1.03,col=teal)
  for(k in 1:2){
    g=if(k==1)v else z;a=if(k==1)d$gain[i]else d$shift[i]
    cl=if(a>0)A else P
    seg(g(0),y,g(a),y,cl,2.2);points(g(a),y,pch=if(a>0)16 else 17,cex=.92,col=cl)
  }
 }
 put(8,353,"* Image quality flagged at review. AU, development holdouts. JP, technical test. OCCC, transfer only.",9.4,maxw=481)
})
writeLines(capture.output(sessionInfo()),"out/R_session.txt")
pict("S5",310,function(){
 z=readF("S5_anchor");s=readF("S5_cells")
 titleP(7,12,"A","Selection of a fixed tumor across comparator groups")
 legendAP(368,12)
 C(305,32,"Selection difference (percentage points)",9.5,TRUE)
 f=coord(132,478,-45,45);axisx(f,seq(-40,40,10),43,116,seq(-40,40,10),0)
 for(j in 1:4){
  k=c("A","P","A","P")[j];h=c("g10","g10","g01","g01")[j];a=z[z$group==h&z$rule==k,]
  y=52+(j-1)*18.5
  put(8,y,paste0(if(j<=2)"14 A-only"else"9 P-only"," cases, rule ",k),9.4)
  ci(f,y,a$deleteMin*100,a$deleteMax*100,a$diff*100,k)
 }
 seg(7,139,492,139)
 titleP(7,155,"B","Within-donor replacement of 20% of epithelial RNA")
 points(155,177,pch=21,cex=.96,col="#668493",bg="#D7E2E7");put(162,177,"Epithelial control",9.0);points(256,177,pch=22,cex=.88,col=teal,bg=teal);put(264,177,"Fibroblast",9.0)
 for(k in 1:2){
  tag=c("A","P")[k];d1=s[s$rule==tag,];x0=if(k==1)0 else 249
  put(if(k==1)9 else 420,177,if(k==1)"ARID1A"else"PIK3CA",9.4,TRUE)
  
  f=coord(x0+40,x0+225,0,30);axisx(f,seq(0,30,5),191,275,seq(0,30,5))
  C(x0+130,299,"Direction changes (%)",9.5,TRUE)
  for(i in 1:6){
    y=193+(i-1)*15;put(x0+9,y,paste0("N",i),8.3)
    a=f(100*d1$E[i]);b=f(100*d1$F[i]);seg(a,y,b,y,"#708997",1.6)
    points(a,y,pch=21,cex=.88,col="#668493",bg="#D7E2E7");points(b,y,pch=22,cex=.8,col=teal,bg=teal)
  }
 }
})


pict("S6",296,function(){
 d=readF("S6_power")
 lv=sort(unique(d$true_A))
 grad=colorRampPalette(c("#F5F7F6","#BDDCE0","#569DAE","#166384","#11354D"))(101)
 for(b in 1:2){
  x0=c(56,296)[b]
  a=d[d$cross==c(-.25,.25)[b],]
  titleP(x0-20,14,c("A","B")[b],c("Cross-weight  −0.25","Cross-weight  +0.25")[b],186)
  C(x0+92,37,"PIK3CA concordance (%)",9.5,TRUE)
  for(j in 1:6)C(x0+(j-.5)*31,53,round(100*lv[j]),9.25)
  for(i in 1:6){
   y=62+(6-i)*30
   R(x0-6,y+15,round(100*lv[i]),9.25)
   for(j in 1:6){
    x=x0+(j-1)*31;v=a$pass_both[a$true_A==lv[i]&a$true_P==lv[j]]
    stopifnot(length(v)==1,is.finite(v))
    bg(x+.4,y+.4,x+30.6,y+29.6,grad[1+round(100*v)])
    if(i==4&&j==4)bg(x+.4,y+.4,x+30.6,y+29.6,NA,"#932D13",2.2)
    C(x+15.5,y+15,sprintf("%.1f",v*100),9.1,i==4&&j==4,col=if(v>=.59)"white"else"black")
   }
  }
 }
 C(12,152,"ARID1A concordance (%)",9.5,TRUE,rot=90)
 C(121,263,"Both rules met the criterion (%)",9.6,TRUE)
 for(i in 1:101)bg(219+2.48*(i-1),258,219+2.48*i,268,grad[i])
 for(j in 0:4)C(219+2.48*(j*25),278,j*25,8.9)
})

pict("S7",379,function(){
 z=readF("F2_matrix");d=readF("F2_estimates")
 titleP(7,12,"A","Direct comparisons between 33 patients")
 C(125,35,"PIK3CA-only cases (14)",9.4,TRUE);C(12,158,"ARID1A-only cases (19)",9.5,TRUE,rot=90)
 cts=matrixPart(z,37,59,13.1,10.35)
 stopifnot(all(cts==c(62,85,96,23)))
 matrixLegend(cts,251,54,17,221)
 seg(250,120,485,120)
 put(251,135,"Same specimen chosen",9.8,TRUE);R(478,135,paste0(sum(cts[2:3])," / 266"),9.8,TRUE)
 titleP(251,162,"B","Overall minus direct",213)
 f=coord(298,470,-10,35);axisx(f,seq(-10,30,10),200,246,seq(-10,30,10),0)
 C(371,184,"Difference in percentage points (95%)",9.25)
 for(j in 1:2){
  k=c("A","P")[j];r=d[d$metric=="T-D"&d$rule==k,]
  y=c(213,235)[j];put(256,y,k,10,TRUE);ci(f,y,r$lo*100,r$hi*100,r$estimate*100,k)
  put(f(100*r$estimate)+6,y-6,sgn(r$estimate),8.5,TRUE)
 }
 seg(7,276,492,276)
 titleP(7,292,"C","Worked example for one rule with three illustrative inputs")
 t=readF("S7_example");b=readF("S7_edges")
 for(i in seq_len(nrow(t))){
  a=t[i,];x=a$x+a$w/2;y=a$y+a$h/2-171
  bg(a$x,a$y-171,a$x+a$w,a$y+a$h-171,if(i==3)"#D9EEE7"else pale,border,.8)
  C(x,y-12,a$title,10.1,TRUE,maxw=a$w-11);C(x,y+1,a$first,9.35,maxw=a$w-11);C(x,y+13,a$second,9.35,maxw=a$w-11)
 }
 for(i in 1:2)arrows(b$x[i],b$y[i]-171,b$endx[i],b$endy[i]-171,length=.049,angle=25,col=ink)
})
pict("S8",335,function(){
 d=readF("S8_sites");z=readF("S8_null");w=readF("S8_weights")
 titleP(7,12,"A","Leave-one-source-out concordance")
 put(9,39,"Source",9.4,TRUE);R(105,39,"Cases",9.4,TRUE);R(160,39,"D pairs",9.4,TRUE)
 C(249,32,"Fixed background (S)",9.5,TRUE);C(419,32,"Direct (D)",9.5,TRUE)
 seg(175,42,322,42,border);seg(344,42,492,42,border)
 x=c(212,286,381,455)
 for(k in 1:4)C(x[k],52,if(k%%2)"ARID1A"else"PIK3CA",9.1,TRUE)
 id=unique(d$site)
 for(i in seq_along(id)){
  y=70+(i-1)*17;r=d[d$site==id[i],]
  if(i%%2)bg(5,y-8,166,y+8,pale)
  put(9,y,id[i],9.7,id[i]=="COEUR");R(105,y,r$n[1],9.4);R(160,y,r$pairs[1],9.4)
  for(j in 1:4){
   a=r$estimate[r$metric==c("S","S","D","D")[j]&r$rule==if(j%%2)"A"else"P"]
   cc=if(is.na(a))"#F4F6F7"else grDevices::colorRampPalette(c("#D87843","#FBF9F4","#3E819F"))(101)[1+round(a*100)]
   bg(x[j]-36.3,y-8,x[j]+36.3,y+8,cc)
   C(x[j],y,if(is.na(a))"NE"else sprintf("%.2f",a),9.4,col=if(!is.na(a)&&a>=.94)"white"else"black")
  }
 }
 seg(6,208,493,208)
 titleP(7,225,"B","Equal-source estimates against 1,000 joint label permutations")
 bg(10,244,31,250,blue);seg(10,247,31,247,A,2.6);put(36,247,"Middle 95% under permutation",9.1)
 points(217,247,pch=18,cex=1.3,col="black");put(225,247,"Observed, equal source weights",9.1)
 C(451,247,"By pair count",9.1,TRUE)
 f=coord(117,395,.2,.9);axisx(f,seq(.2,.9,.1),258,318,sprintf("%.1f",seq(.2,.9,.1)),.5)
 for(j in 1:4){
  k=c("A","P","A","P")[j];h=c("S","S","D","D")[j];r=z[z$rule==k&z$metric==h,]
  obs=r$estimate[1];s=quantile(r$estimate[-1],c(.025,.975));y=265+(j-1)*15.3
  put(9,y,paste(h,if(k=="A")"  ARID1A"else"  PIK3CA"),9.4);seg(f(s[1]),y,f(s[2]),y,colr(k),3.0)
  points(f(obs),y,pch=18,cex=1.38);R(101,y,pct(obs),9.1,TRUE); C(451,y,pct(w$pair_weighted[w$metric==h&w$rule==k]),9.1,TRUE)
 }
})

pict("S9",381,function(){
 d=readF("S9_sensitivity");g=readF("S9_compare");r=readF("S9_shuffle");t=readF("S9_preference")
 titleP(7,12,"A","Fixed-background training versus ordinary training")
 legendAP(370,12)
 f=coord(153,376,-12,13);axisx(f,seq(-10,10,5),44,112,seq(-10,10,5),0)
 put(9,32,"Contrast",9.4,TRUE);C(265,32,"Concordance difference (pp)",9.35,TRUE);C(435,32,"Observed (pp)",9.25,TRUE)
 for(j in 1:4){
  k=c("A","P","A","P")[j];h=c("S","S","D","D")[j];y=53+(j-1)*17
  a=g[g$method=="fixed"&g$ref=="five"&g$rule==k&g$metric==h,];rr=r[r$rule==k&r$metric==h,]
  put(9,y,paste(if(h=="S")"Other fixed"else"Direct"," / ",k),9.4)
  bg(f(rr$q025*100),y-5,f(rr$q975*100),y+5,"#DFE6E9")
  ci(f,y,100*a$lo,100*a$hi,100*a$diff,k);C(435,y,sgn(a$diff),9.4,TRUE)
 }
 key(9,139,"#DFE6E9","Middle 95% of 200 random groupings",210)
 seg(255,139,281,139,ink,1.6);points(268,139,pch=16,cex=.84)
 put(288,139,"Paired estimate and 95% interval",9.1)
 seg(7,154,492,154)
 titleP(7,170,"B","Direct pairs by tumor cell fraction",405)
 f=coord(155,435,15,95);axisx(f,seq(20,90,10),203,286,seq(20,90,10),50)
 C(295,191,"Concordance (%)",9.4,TRUE)
 for(j in 1:4){
  y=212+(j-1)*22;r0=d[d$metric=="D"&d$method==c("main","complete","gap10","gap5")[j],]
  put(9,y,c("All 266 pairs","Known, 252","Within 10 pp, 100","Within 5 pp, 71")[j],9.15)
  for(k in 1:2){a=r0[r0$rule==c("A","P")[k],];ci(f,y+c(-4.2,4.2)[k],100*a$lo,100*a$hi,100*a$estimate,a$rule);R(489,y+c(-4.2,4.2)[k],pct(a$estimate),8.6)}
 }
 seg(7,311,492,311)
 titleP(7,327,"C","Selection of the higher-fraction specimen within DNA groups")
 f=coord(155,435,30,80);axisx(f,seq(30,80,10),342,364,seq(30,80,10),50)
 for(j in 1:2){
  k=c("A","P")[j];a=t[t$condition=="gap20"&t$rule==k&t$group=="mean",];y=347+(j-1)*13
  put(9,y,paste(k," / 530 pairs"),9.3);ci(f,y,a$lo*100,a$hi*100,a$score*100,k);R(489,y,pct(a$score),9.1,TRUE)
 }
})
pict("S10",228,function(){
 d=readF("S10_comp");r=readF("S10_perm")
 titleP(7,12,"A","Unequal allocation at the same average stromal share")
 legendAP(370,12)
 C(126,36,"Reference",9.35,TRUE);C(267,36,"Allocation 1",9.35,TRUE);C(409,36,"Allocation 2",9.35,TRUE)
 for(i in 1:2){
  y=55+(i-1)*19;put(8,y,paste("Tumor",i),9.4)
  for(j in 1:3){
    x=c(69,210,352)[j];p=matrix(c(.2,.2,.1,.3,.3,.1),nrow=2)[i,j]
    bg(x,y-7,x+114,y+7,"#E4EBEE");bg(x+114*(1-p),y-7,x+114,y+7,teal)
    put(x+4,y,paste0(100*p,"% stroma"),9.2)
  }
 }
 seg(7,94,492,94)
 titleP(7,110,"B","Change in selection across 120 tumor pairs (%)")
 f=coord(162,434,0,18);axisx(f,seq(0,18,3),129,205,seq(0,18,3),0)
 for(j in 1:4){
  y=136+(j-1)*20;h=c("paired","common","permutation","control")[j]
  put(9,y,c("Matched stroma","Shared stroma","Reassigned stroma","Same epithelium")[j],9.4)
  for(k in 1:2){
   tag=c("A","P")[k];v=y+c(-4.1,4.1)[k]
   if(j==3){a=r[r$rule==tag,];lo=a$q025;hi=a$q975;b=a$q50}
   else{a=d[d$rule==tag&d$type==h&d$set==16,];lo=a$deleteMin;hi=a$deleteMax;b=a$score}
   ci(f,v,lo*100,hi*100,b*100,tag)
   R(491,v,pct(b),8.6)
  }
 }
 seg(7,227,492,227)
})


pict("S11",396,function(){
 z=readF("S11_qc");g=readF("S11_qc_summary")
 v=z[z$series=="Bolton",];w=z[z$series=="Struzinska",]
 stopifnot(all(v$symbol==w$symbol),nrow(v)==118)
 titleP(7,12,"A","Median ranks across 118 genes",210)
 titleP(256,12,"B","Expression ties across patients",212)
 xy=function(x,y,u,f,tx,ty,axisx,axisy,xlab,ylab,col,ord=FALSE){
  seg(tx(axisx),44,tx(axisx),200);seg(tx(min(axisx)),ty(axisy),tx(max(axisx)),ty(axisy))
  if(ord)seg(tx(0),ty(0),tx(120),ty(120),ink,1,2)
  seg(tx(min(axisx)),200,tx(max(axisx)),200,border)
  C(tx(axisx),211,axisx,8.7);R(u-4,ty(axisy),axisy,8.65)
  C(mean(tx(axisx)),227,xlab,9.2,TRUE);C(f,122,ylab,9.2,TRUE,rot=90)
  points(tx(x),ty(y),pch=21,col=col,bg="white",cex=.79,lwd=1)
 }
 xy(v$median_rank,w$median_rank,42,10,coord(42,235,0,120),coord(200,44,0,120),seq(0,120,30),seq(0,120,30),"Bolton median rank","External median rank",teal,TRUE)
 xy(v$tied_fraction*100,w$tied_fraction*100,291,262,coord(291,487,0,70),coord(200,44,0,5),seq(0,70,10),0:5,"Bolton tied pairs (%)","External tied pairs (%)",wine)
 put(45,32,sprintf("Spearman correlation  %.3f",g$median_rank_rho_vs_Bolton[2]),9.35)
 put(292,32,"One point per gene",9.35)
 seg(7,242,492,242)
 titleP(7,258,"C","Detection of both transcripts in epithelial-like nuclei")
 s=readF("S11_nuclei");s=s[s$gate=="base"&s$eligible==1&s$compartment=="epithelial-like",];stopifnot(nrow(s)==6)
 put(8,278,"GEO sample",9.3,TRUE);R(147,278,"Nuclei",9.2,TRUE)
 R(246,278,"Both / nuclei (%)",9.2,TRUE);R(363,278,"Depth reference (%)",9.2,TRUE);R(490,278,"Difference (pp)",9.2,TRUE)
 seg(7,287,492,287,border)
 for(i in 1:6){
  h=297+17*(i-1);r=s[i,];if(i%%2==0)bg(7,h-8,493,h+8,pale)
  put(8,h,r$sample,9.45);R(147,h,r$nuclei,9.45)
  R(246,h,ratio(r$AP_fraction),9.4,TRUE);R(363,h,ratio(r$AP_ref_fraction),9.4);R(490,h,sgn(r$excess),9.35)
 }
})
pict("S12",300,function(){
 d=readF("S12_planning");q=readF("S6_power");q=q[q$true_A==q$true_P,]
 leg=c("Cross-weight  −0.25","Cross-weight  +0.25")
 fy=coord(225,54,0,1)
 for(j in 1:2){
  x=c(40,284)[j];titleP(x-30,14,c("A","B")[j],c("Assumed 65% for each rule","Fixed groups of 19 and 14")[j],202)
  C(x+98,34,"Both criteria met (%)",9.35,TRUE)
  a=if(j==1)d[d$nA>19,]else rbind(q,d[d$nA==19,])
  a$ord=if(j==1)a$nA else 100*a$true_A
  gx=if(j==1)seq(50,120,10)else c(50,60,70,80,90);fx=coord(x,x+199,min(gx),if(j==1)120 else 95)
  seg(x,fy(seq(0,1,.2)),x+199,fy(seq(0,1,.2)));seg(x,fy(.8),x+199,fy(.8),ink,1.2,2)
  R(x-5,fy(seq(0,1,.2)),seq(0,100,20),8.9)
  C(fx(gx),235,gx,8.85)
  for(i in 1:2){
   cl=c(A,P)[i];b=a[a$cross==c(-.25,.25)[i],];b=b[order(b$ord),]
   lines(fx(b$ord),fy(b$pass_both),col=cl,lwd=1.5,lty=i)
   points(fx(b$ord),fy(b$pass_both),pch=c(21,23)[i],cex=1.16,col=cl,bg=if(i==2)"white"else cl,lwd=1.23)
   if(j==1){
    u=73+(i-1)*202
    seg(u,281,u+24,281,cl,1.65,i);points(u+12,281,pch=c(21,23)[i],cex=1.16,col=cl,bg=if(i==2)"white"else cl)
    put(u+30,281,leg[i],9.5)
   }
  }
  C(x+98,253,c("Patients per single-record group","Assumed concordance per rule (%)")[j],9.25,TRUE)
 }
})