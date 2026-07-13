library(microeco)
library(phyloseq)
library(file2meco)
library(magrittr)
library(ggplot2)
library(aplot)
library(mice)

path <- "/home/bio/Genomics/dada2_github/Younes/results"
setwd(path)
list.files(path)
getwd()
load("physeq_obj515F.RData")
env_data <-read.csv("../env_metadata.csv",sep = "\t" , check.names = FALSE)
env <- env_data %>%
  column_to_rownames(var = "Days") %>%
  dplyr::mutate(across(where(is.character), ~ gsub(",", ".", .))) %>%
  dplyr::mutate(across(where(is.character), as.numeric))
ps <- physeq_obj
sample_data(ps)$group <- c("D1", "D2", "D12", "D60")
sample_data(ps) <- sample_data(ps)[, c("group", setdiff(names(sample_data(ps)), "group"))]
sample_data(ps)
mt <- phyloseq2meco(ps)

# Merge environmental data into the sample_table
mt$sample_table <- data.frame(mt$sample_table, env[rownames(mt$sample_table), ])

env_col_start <- ncol(mt$sample_table) - ncol(env) + 1
env_col_end <- ncol(mt$sample_table)
set.seed(123)

t1 <- trans_env$new(dataset = mt, env_cols = env_col_start:env_col_end, complete_na = TRUE)

t1$cal_diff(group = "group", method = "wilcox")
head(t1$res_diff)


# place all the plots into a list
tmp <- list()
for(i in colnames(t1$data_env)){
  tmp[[i]] <- t1$plot_diff(measure = i, add_sig_text_size = 5, xtext_size = 12) + theme(plot.margin = unit(c(0.1, 0, 0, 1), "cm"))
}
plot(gridExtra::arrangeGrob(grobs = tmp, ncol = 3))

# use bray-curtis distance for dbRDA
t1$cal_ordination(method = "dbRDA", use_measure = "bray")
# show the orginal results
t1$trans_ordination()
t1$plot_ordination(plot_color = "group")
# the main results of RDA are related with the projection and angles between arrows
# adjust the length of the arrows to show them better
t1$trans_ordination(adjust_arrow_length = TRUE, max_perc_env = 1.5)
# t1$res_rda_trans is the transformed result for plotting
t1$plot_ordination(plot_color = "group")


t1$cal_ordination_anova()
t1$cal_ordination_envfit()

