suppressPackageStartupMessages({library(here); library(ggplot2)})
td <- here("output","production_v7","tables"); fd <- here("figures")
p <- read.csv(file.path(td,"pooled_all.csv"))
keep <- c(1,3,5,6,7,9,10,11)
lab <- c("Robust Wald z","Mancl-DeRouen t","Jackknife t","Robust score","NB Wald","Bias-reduced NB Wald","Quasi-Poisson t","Studentised permutation")
cols <- setNames(c("#000000","#E69F00","#009E73","#0072B2","#D55E00","#CC79A7","#56B4E9","#999999"),lab)
shp <- setNames(c(16,17,15,18,1,2,0,5),lab)
th <- theme_bw(base_size=10)+theme(legend.position="bottom",panel.grid.minor=element_blank(),strip.background=element_rect(fill="grey95"))
save_fig <- function(g,name,w,h) {
  ggsave(file.path(fd,paste0(name,".pdf")),g,width=w,height=h)
  ggsave(file.path(fd,paste0(name,".png")),g,width=w,height=h,dpi=300)
  ggsave(file.path(fd,paste0(name,".tiff")),g,width=w,height=h,dpi=800,compression="lzw")
}
core <- p[p$rr==1 & p$block %in% c("core","decision") & p$nu1>0 & p$method %in% keep,]
core$Method <- factor(lab[match(core$method,keep)],levels=lab)
core$het <- factor(paste("Frailty variance",core$nu1))
core$ev <- factor(paste("Expected control events",core$mu),levels=paste("Expected control events",c(2,8)))
g1 <- ggplot(core,aes(n,rej_two,colour=Method,shape=Method))+
  annotate("rect",xmin=11,xmax=165,ymin=0.035,ymax=0.06,fill="grey90")+
  geom_hline(yintercept=0.05,linetype=2,colour="grey40")+geom_line(linewidth=0.5)+geom_point(size=1.6)+
  facet_grid(ev~het)+scale_colour_manual(values=cols)+scale_shape_manual(values=shp)+
  scale_x_log10(breaks=c(12,20,40,100,150))+labs(x="Total number of patients (log scale)",y="Two-sided type I error rate",colour=NULL,shape=NULL)+
  guides(colour=guide_legend(nrow=2),shape=guide_legend(nrow=2))+th
save_fig(g1,"figure1_size",7.2,6.2)
st <- p[p$rr==1 & p$n %in% c(20,40) & p$mu==8 & p$method %in% c(3,5,6,10,11) &
        p$block %in% c("decision","alloc 2:1","alloc 3:1","unequal heterogeneity, experimental 0.5","unequal heterogeneity, experimental 1.5",
                       "2:1 and unequal heterogeneity, experimental 0.5","2:1 and unequal heterogeneity, experimental 1.5"),]
st$Method <- factor(lab[match(st$method,keep)],levels=rev(lab))
blk <- c("decision"="1 to 1, equal variance","alloc 2:1"="2 to 1","alloc 3:1"="3 to 1",
  "unequal heterogeneity, experimental 0.5"="1 to 1, experimental variance 0.5","unequal heterogeneity, experimental 1.5"="1 to 1, control variance 0.5",
  "2:1 and unequal heterogeneity, experimental 0.5"="2 to 1, experimental variance 0.5","2:1 and unequal heterogeneity, experimental 1.5"="2 to 1, control variance 0.5")
st$design <- factor(blk[st$block],levels=blk)
st$size <- factor(paste(st$n,"patients"))
ol <- rbind(transform(st,side="Lower (false benefit)",err=rej_lo),transform(st,side="Upper (false harm)",err=rej_hi))
g2 <- ggplot(ol,aes(err,Method,colour=side,shape=side))+geom_vline(xintercept=0.025,linetype=2,colour="grey40")+geom_vline(xintercept=0.0325,linetype=3,colour="grey40")+
  geom_point(size=1.8,position=position_dodge(width=0.6))+facet_grid(design~size)+
  scale_colour_manual(values=c("#0072B2","#D55E00"))+labs(x="One-sided error rate (nominal 0.025, pass mark 0.0325)",y=NULL,colour=NULL,shape=NULL)+
  th+theme(strip.text.y=element_text(angle=0,hjust=0))
save_fig(g2,"figure2_onesided",7.2,8.6)
x <- read.csv(file.path(td,"score_geometry_by_cell.csv")); x <- x[x$method==6 & x$cell<=8,]
a <- aggregate(n~cell+type,x,sum); a$tot <- ave(a$n,a$cell,FUN=sum); a$pct <- a$n/a$tot
gr <- p[p$method==6,c("cell","n","mu")]; gr <- gr[!duplicated(gr$cell),]; names(gr)[2] <- "patients"
a <- merge(a,gr,by="cell")
a$type[a$type %in% c("empty","empty with undefined point")] <- "empty"
a <- aggregate(pct~cell+patients+mu+type,a,sum)
lv <- c("bounded","unbounded below","unbounded above","whole line","disconnected","empty","unavailable")
lb <- c("1 bounded interval","Unbounded only below","Unbounded only above","Whole line","2 or more pieces","Empty","Unavailable")
use <- lv %in% a$type
a$Type <- factor(a$type,levels=lv[use],labels=lb[use])
cat("figure 3 categories:", paste(lb[use], collapse=", "), "\n")
a$ev <- factor(paste("Expected control events",a$mu),levels=paste("Expected control events",c(2,8)))
bd <- data.frame(patients=c(16,20,30,40,16,20),mu=c(2,2,2,2,8,8),bound=c(.05307640,.18597293,.65713321,.90440566,.14520671,.38594644))
bd$ev <- factor(paste("Expected control events",bd$mu),levels=levels(a$ev))
g3 <- ggplot(a,aes(factor(patients),pct,fill=Type))+geom_col(width=0.7,position=position_stack(reverse=TRUE))+
  geom_point(data=bd,aes(factor(patients),bound),inherit.aes=FALSE,shape=23,size=2.4,fill="white")+
  facet_wrap(~ev)+scale_fill_manual(values=c("#0072B2","#56B4E9","#E69F00","#999999","#D55E00","#000000","#FFFFFF")[use])+
  scale_y_continuous(labels=function(v) paste0(100*v,"%"))+labs(x="Total number of patients",y="Share of trials",fill=NULL)+
  guides(fill=guide_legend(nrow=2))+th
save_fig(g3,"figure3_score_sets",7.2,4.4)
cg <- read.csv(file.path(td,"cgd_example.csv")); cg <- cg[cg$method %in% c(1,3,5,7,9,10),]
cg$Method <- factor(lab[match(cg$method,keep)],levels=rev(lab))
cg$data <- factor(cg$data,levels=c("full trial","subsample of 30"),labels=c("Full trial (128 patients)","Subsample (30 patients)"))
g4 <- ggplot(cg,aes(rr,Method))+geom_vline(xintercept=1,linetype=2,colour="grey40")+
  geom_errorbarh(aes(xmin=lower,xmax=upper),height=0.25,colour="#0072B2")+geom_point(colour="#0072B2",size=2)+
  facet_wrap(~data,ncol=2)+scale_x_log10(breaks=c(0.03,0.1,0.3,1,3))+coord_cartesian(xlim=c(0.02,3))+
  labs(x="Rate ratio of serious infections, interferon gamma versus placebo (log scale)",y=NULL)+th
save_fig(g4,"figure4_cgd",7.2,3.4)
cat("figures done\n")
