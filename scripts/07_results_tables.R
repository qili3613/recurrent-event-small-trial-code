suppressPackageStartupMessages(library(here))
source(here("R","decide.R")); source(here("R","grid.R")); source(here("R","functions2.R"))
r <- readRDS(here("output","production_v7","decision_stream.rds"))
p <- r$pooled; g <- build_grid(); td <- here("output","production_v7","tables")
lab <- data.frame(method=1:19,label=method_names2)
p <- merge(p,lab,by="method"); p <- merge(p,g[c("cell","block","n","ptrt","mu","shape","frailty","nu1","nu0","rr","drop1","drop0","droptype","entry","death","kappa","delta","type","truth")],by="cell")
p <- p[order(p$cell,p$method),]
write.csv(p,file.path(td,"pooled_all.csv"),row.names=FALSE)
pc <- p[p$cell %in% c(rule$small_trial_cells,rule$primary_cells) & p$method %in% 1:19,
        c("cell","n","mu","method","label","reps","rej_two","rej_lo","rej_hi","avail_null","mcse_rej_two")]
write.csv(pc,file.path(td,"table_decision_cells.csv"),row.names=FALSE)
bc <- broader_cells(g)
b <- p[p$cell %in% bc & p$method %in% 1:19,]
bs <- do.call(rbind,lapply(split(b,b$method),function(d) data.frame(method=d$method[1],label=d$label[1],cells=nrow(d),
  pass=sum(d$rej_two<=rule$two_sided_max & d$rej_lo<=rule$one_sided_max & d$rej_hi<=rule$one_sided_max),
  min_two=min(d$rej_two),median_two=median(d$rej_two),max_two=max(d$rej_two),worst_cell=d$cell[which.max(d$rej_two)],
  conservative=sum(d$rej_two<rule$conservative_below))))
write.csv(bs,file.path(td,"table_broader_size.csv"),row.names=FALSE)
fails <- b[b$method %in% c(5,6,11) & !(b$rej_two<=rule$two_sided_max & b$rej_lo<=rule$one_sided_max & b$rej_hi<=rule$one_sided_max),
           c("cell","block","n","ptrt","mu","method","rej_two","rej_lo","rej_hi","avail_null")]
write.csv(fails,file.path(td,"broader_failures_recommended.csv"),row.names=FALSE)
ic <- interval_cells(g)
iv <- p[p$cell %in% ic & p$method %in% c(rule$interval_methods,17),c("cell","n","mu","rr","method","label","cover","cover_given_avail","single_bounded","median_width")]
write.csv(iv,file.path(td,"table_intervals.csv"),row.names=FALSE)
pw <- p[p$rr!=1 & p$method %in% 1:19,c("cell","block","n","ptrt","mu","nu1","rr","truth","method","label","rej_truth_dummy"=NULL,"rej_two","rej_target2","avail_null","cover","cover_given_avail","single_bounded")]
write.csv(pw,file.path(td,"table_power.csv"),row.names=FALSE)
cat("decision\n"); print(reshape(pc[pc$method<=11,c("cell","method","rej_two")],idvar="method",timevar="cell",direction="wide"),row.names=FALSE)
cat("broader\n"); print(bs,row.names=FALSE)
cat("fails of recommended\n"); print(fails,row.names=FALSE)
