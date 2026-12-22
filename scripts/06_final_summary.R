suppressPackageStartupMessages(library(here))
source(here("R","decide.R")); source(here("R","grid.R"))
r <- readRDS(here("output","production_v7","decision_stream.rds"))
p <- r$pooled; g <- build_grid()
cat("rule primary cells", rule$primary_cells, " small trial", rule$small_trial_cells, "\n")
cat("size band", unlist(rule[grep("size|band|lo|hi",names(rule))]), "\n")
print(names(rule))
pc <- p[p$cell %in% rule$primary_cells & p$method %in% 1:11, c("cell","method","rej_two","avail_null","reps")]
print(reshape(pc[c("cell","method","rej_two")],idvar="method",timevar="cell",direction="wide"),row.names=FALSE)
ic <- interval_cells(g)
iv <- p[p$cell %in% ic & p$method %in% rule$interval_methods,]
print(aggregate(cbind(cover_given_avail,single_bounded)~method,iv,function(v) round(c(min=min(v),max=max(v)),4)))
br <- p[p$cell %in% broader_cells(g) & p$method %in% c(5,6,11),]
print(aggregate(rej_two~method,br,function(v) round(c(min=min(v),max=max(v),n_out=sum(v>0.065|v<0.035)),4)))
