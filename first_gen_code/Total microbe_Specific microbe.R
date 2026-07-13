

path<-"/home/bio/Genomics/dada2_github/bulbul/results/ITS"
setwd(path)
ps = base::readRDS("physeq_obj_ITS.rds")

sample_data(ps)$Group <- sample_data(ps)$Type

gnum = phyloseq::sample_data(ps)$Group %>% unique() %>% length()
gnum
flowpath = paste(path,"/flowplot/",sep = "")
dir.create(flowpath)


group="Group"
#rep=6
m1=2
start=1
a=0.2
b=1
lab.leaf=1
col.cir="yellow"
a.cir=0.5
b.cir=0.5
m1.cir=2
N=0.5


mapping = as.data.frame(phyloseq::sample_data(ps))
aa = ggClusterNet::vegan_otu(ps)
otu_table = as.data.frame(t(aa))
count = aa
sub_design <- as.data.frame(phyloseq::sample_data(ps))
sub_design$SampleType = sub_design$Group
phyloseq::sample_data(ps ) = sub_design
count[count > 0] <- 1
count2 = as.data.frame(count)
# group
iris.split <- split(count2,as.factor(sub_design$Group))
#group mean
iris.apply <- lapply(iris.split,function(x)colSums(x[]))
# conbine result
iris.combine <- do.call(rbind,iris.apply)
ven2 = t(iris.combine)

for (i in 1:length(unique(phyloseq::sample_data(ps)$Group))) {
  aa <- as.data.frame(table(phyloseq::sample_data(ps)$Group))[i,1]
  bb =  as.data.frame(table(phyloseq::sample_data(ps)$Group))[i,2]
  ven2[,aa] = ven2[,aa]/bb
}

ven2[ven2 < N]  = 0
ven2[ven2 >=N]  = 1
ven2 = as.data.frame(ven2)
ven3 = as.list(ven2)
ven2 = as.data.frame(ven2)
all_num = dim(ven2[rowSums(ven2) == length(levels(sub_design$Group)),])[1]
ven2[,1] == 1

A = rep("A",length(colnames(ven2)))
B = rep(1,length(colnames(ven2)))
i = 1
for (i in 1:length(colnames(ven2))) {
  B[i] = length(ven2[rowSums(ven2) == 1,][,i][ven2[rowSums(ven2) == 1,][,i] == 1])
  A[i] = colnames(ven2)[i]
}
n   <- length(A)
deg <- 360 / n
t = 1:n
print(deg)
#> [1] 120

p <- ggplot() +
  # geom_point(aes(x = 5 + cos((start + deg * (t - 1)) * pi / 180) * lab.leaf, y = 5 + sin((start + deg * (t - 1)) * pi / 180) *lab.leaf)) +
  ggforce::geom_ellipse(aes(x0 = 5 + cos((start + deg * (t - 1)) * pi / 180),
                            y0 = 5 + sin((start + deg * (t - 1)) * pi / 180),
                            a = a,
                            b = b,
                            angle = (n/2 +seq(0,1000,2)[1:n])/n * pi,
                            m1 = m1,
                            fill = as.factor(1:n)),show.legend = F) +
  ggforce::geom_ellipse(aes(x0 = 5,y0 = 5,a = a.cir,b = b.cir,angle = 0,m1 = m1.cir),fill = col.cir) +
  geom_text(aes(x = 5,y = 5,label = paste("OVER :",all_num,sep = ""))) +
  geom_text(aes(
    x = 5 + cos((start + deg * (t - 1)) * pi / 180) * lab.leaf,
    y = 5 + sin((start + deg * (t - 1)) * pi / 180) * lab.leaf,
    label = paste(A,":",B,sep = "")),angle = 360/n*((1:n)-1)  ) +
  coord_fixed() + theme_void()




p0_2 = p

FileName1 <- paste(flowpath,"ggflowerGroup.pdf", sep = "")
ggsave(FileName1, p0_2, width = 14, height = 14)
FileName2 <- paste(flowpath,"ggflowerGroup.jpg", sep = "")
ggsave(FileName2, p0_2, width = 14, height = 14 )
