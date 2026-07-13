library(ggplot2)
library(edgeR)
library(DESeq2)
library(tidyr)
library(phyloseq)
library(writexl)
library(microbiome)

path<-"/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/16S" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
list.files()
ps <- base::readRDS("phyloseq_obj_16s.rds")
ps <- prune_samples(sample_sums(ps) > 100, ps)
sample_sums(ps)
#sample_data(ps)$Category <- trimws(sample_data(ps)$Category)
#table(sample_data(ps)$HPV.infection)
#ps <- prune_samples(sample_sums(ps) > 0, ps)
sample_data(ps)$Group <- sample_data(ps)$Plant
table(sample_data(ps)$Category)

# Script parameters
group  = "palnt"

matpath = paste(path,"/Machine_learing_Category/",sep = "")
dir.create(matpath )


MicroRF <- function(otu = NULL,tax = NULL,map = NULL,tree = NULL,
                    ps = NULL,group  = "Group",optimal = 20,rfcv = FALSE,nrfcvnum = 5,min = -1,max = 5
){
  
  
  ps = ggClusterNet::inputMicro(otu,tax,map,tree,ps,group  = group) %>% ggClusterNet::scale_micro()
  map = as.data.frame(phyloseq::sample_data(ps))
  #-scaleing relative abundancce#----
  mapping = as.data.frame(phyloseq::sample_data(ps))
  otutab = as.data.frame((ggClusterNet::vegan_otu(ps)))
  colnames(otutab) = paste("wentao",colnames(otutab),sep = "")
  
  
  # Set classification info.
  otutab$group = factor(mapping$Group)
  # colnames(otutab) <- gsub("-","_",colnames(otutab)) 
  model_rf= randomForest::randomForest(group ~ ., data=otutab, importance=TRUE, proximity=TRUE)
  print(model_rf)
  #--提取混淆矩阵
  Confusion_matrix <- as.data.frame(model_rf$confusion)
  Confusion_matrix$class.error <- round(Confusion_matrix$class.error,3)
  Confusion_matrix$Group = row.names(Confusion_matrix)
  
  Confusion_matrix <- dplyr::select(Confusion_matrix , Group, everything())  
  #-提取正确率
  model_Accuracy_rates <- paste(round(100-tail(model_rf$err.rate[,1],1)*100,2),"%",sep = "")
  model_Accuracy_rates = data.frame(ID = "model Accuracy rates",model_Accuracy_rates = model_Accuracy_rates)
  colnames(model_Accuracy_rates) = c("Random foreest","Fu wilt model")
  tab2 <- ggpubr::ggtexttable(Confusion_matrix, rows = NULL)
  tab1 <- ggpubr::ggtexttable(model_Accuracy_rates, rows = NULL)
  library(patchwork)
  pn <- tab1/tab2
  
  if (rfcv) {
    result = Micro.rfcv(otu = NULL,tax = NULL,map = NULL,tree = NULL ,ps = ps_rela,group  = "Group",optimal = 20,nrfcvnum = 6)
    
    prfcv = result[[1]]# plot rfcv
    # result[[2]]# plotdata
    rfcvtable = result[[3]]# table rfcv
  } else{
    prfcv = NULL
    rfcvtable = NULL
  }
  
  #------------k可视化
  ###### inportant OTU picked out and plot
  a=as.data.frame(round(randomForest::importance(model_rf), 2))
  a$id=row.names(a)
  
  row.names(a)  = gsub("wentao","",row.names(a))
  a$id = gsub("wentao","",a$id)
  a2<- dplyr::arrange(a, desc(MeanDecreaseAccuracy)) %>% as.data.frame()
  row.names(a2)=a2$id
  
  a3=head(a2,n=optimal)
  
  taxonomy <- as.data.frame( ggClusterNet::vegan_tax(ps))
  tax = taxonomy[rownames(a3),]
  a3 = merge(a3,tax,by = "row.names",all = F)
  row.names(a3) = a3$Row.names
  a3$Row.names = NULL
  
  OTU =  ggClusterNet::vegan_otu(ps)
  ### pice mapping
  design = as.data.frame(phyloseq::sample_data(ps))
  
  #mean abundance by groups
  iris.split <- split(as.data.frame(OTU),as.factor(design$Group))
  iris.apply <- lapply(iris.split,function(x)colMeans(x,na.rm = TRUE))
  norm2 <- do.call(rbind,iris.apply)%>% # combine result
    t()
  colnames(norm2) = paste(colnames(norm2),"mean",sep = "")
  
  ind_fal = merge(a3,norm2,by = "row.names",all = F)
  head(ind_fal)
  
  
  # plot fire bar 1
  
  p1 <- ggplot(a3, aes(x = MeanDecreaseAccuracy, y = reorder(id,MeanDecreaseAccuracy))) +
    geom_point(size=6,pch=21,fill = "#9ACD32",color = "#9ACD32")+
    geom_segment(aes(yend=id),xend=0,size=3,color = "#9ACD32")+
    geom_label(aes(x =MeanDecreaseAccuracy*1.1,  label = Phylum),size = 3)
  
  
  # plot 2
  a3<- dplyr::arrange(a3, desc(MeanDecreaseAccuracy))
  a3$iid = paste(1:length(a3$id))
  angle1 = 90 - 360 * ( as.numeric(a3$iid) - 0.5) /length(a3$id)
  a3$id = factor(a3$id,levels = a3$id)
  p2 = a3  %>%
    ggplot(aes(x = factor(id), y = MeanDecreaseAccuracy ,label = Phylum)) +
    geom_bar(stat = 'identity', position = 'dodge',fill = "blue") +
    # scale_fill_manual(values = mi)+
    geom_text(hjust = 0, angle = angle1, alpha = 1) +
    coord_polar() +
    ggtitle('') +
    ylim(c(min,max))+
    theme_void()
  p2
  
  return(list(p1,p2,prfcv,rfcvtable,a3,pn))
}


Micro.rfcv = function(otu = NULL,tax = NULL,map = NULL,tree = NULL,
                      ps = NULL,group  = "Group",optimal = 20,nrfcvnum = 5){
  
  
  ps = ggClusterNet::inputMicro(otu,tax,map,tree,ps,group  = group)
  otutab = as.data.frame((ggClusterNet::vegan_otu(ps)))
  # Set classification info.
  otutab$group = factor(mapping$Group)
  colnames(otutab) <- gsub("-","_",colnames(otutab)) 
  # rfcv for select···
  n = ncol(otutab)-1
  myotutab_t= otutab[1:n]
  set.seed(315)
  result= rfcv(myotutab_t, otutab$group, cv.fold=5, scale = "log", step = 0.9)
  # with(result, plot(n.var, error.cv, log="x", type="o", lwd=2))
  result1 = result
  error.cv = data.frame(num = result$n.var, error.1 =  result$error.cv)
  for (i in 316:(314+ nrfcvnum)){
    print(i)
    set.seed(i)
    result= rfcv(myotutab_t, otutab$group, cv.fold=5, scale = "log", step = 0.9)
    error.cv = cbind(error.cv, result$error.cv)
  }
  n.var = error.cv$num
  error.cv = error.cv[,2:6]
  colnames(error.cv) = paste('err',1:5,sep='.')
  err.mean = apply(error.cv,1,mean)
  allerr = data.frame(num=n.var,err.mean=err.mean,error.cv)
  head(allerr)
  data <- gather(allerr, key = "group", value = "value",-num)
  head(data)
  
  p <- ggplot() +
    geom_line(data = data,aes(x = num, y = value,group = group), colour = 'grey') +
    geom_line(aes(x = allerr$num, y = allerr$err.mean), colour = 'black') +
    coord_trans(x = "log2") +
    scale_x_continuous(breaks = c(1, 2, 5, 10, 20, 30, 50, 100, 200)) + # , max(allerr$num)
    labs(title=paste('Training set (n = ', dim(otutab)[1],')', sep = ''),
         x='Number of families ', y='Cross-validation error rate') +
    annotate("text", x = optimal, y = max(allerr$err.mean), label=paste("optimal = ", optimal, sep="")) 
  return(list(plot = p,plotdata = data,origdata = allerr))
}

MicroRoc <- function(otu = NULL,tax = NULL,map = NULL,tree = NULL,
                     ps = NULL,group  = "Group",repnum = 5){
  ps = ggClusterNet::inputMicro(otu,tax,map,tree,ps,group  = group)
  mapping = as.data.frame(phyloseq::sample_data(ps))
  otutab = as.data.frame(t(ggClusterNet::vegan_otu(ps)))
  colnames(otutab) <- gsub("-","_",colnames(otutab)) 
  test = as.data.frame(t(otutab))
  test$group = factor(mapping$Group)
  colnames(test) = paste("OTU",colnames(test),sep = "")
  
  # random forest
  
  test = dplyr::select(test,OTUgroup,everything())
  train = test
  folds <- createFolds(y=test[,1],k=repnum)
  AUC =c()
  
  max=0
  num=0
  fc<-as.numeric()#fc 为测试数据真实分组信息
  mod_pre<-as.numeric()
  for(i in 1:repnum){
    fold_test<-train[folds[[i]],]
    fold_train<-train[-folds[[i]],]
    
    
    colnames(fold_test) <- gsub("-","_",colnames(fold_test)) 
    colnames(fold_train) <- gsub("-","_",colnames(fold_train)) 
    
    model<-randomForest(OTUgroup~.,data=fold_train, importance=TRUE, proximity=TRUE)
    model_pre<-predict(model,newdata = fold_test,type="prob")
    fc<-append(fc,as.factor(fold_test$OTUgroup))
    mod_pre<-append(mod_pre,model_pre[,2])
  }
  
  #- pick data and plot
  pred <- prediction(mod_pre, fc)  
  perf <- performance(pred,"tpr","fpr") 
  x <- unlist(perf@x.values)  ##提取x值
  y <- unlist(perf@y.values)
  plotdata <- data.frame(x,y) 
  names(plotdata) <- c("x", "y")
  AUC[1] = paste("rf AUC:",round(performance(pred,'auc')@y.values[[1]],3),sep = " ")
  head(plotdata)
  g0 <- ggplot(plotdata) + 
    geom_path(aes(x = x, y = y, colour = x), size=1,color = "red") + 
    labs(x = "False positive rate", y = "Ture positive rate") + # , title ="Random Forest" 
    annotate("text", x=0.75, y=0.5, label=paste("Red: ",AUC[1],sep = ""))
  df<-cbind(fc,as.numeric(mod_pre))
  #-svm
  max=0
  num=0
  fc<-as.numeric()
  mod_pre<-as.numeric()
  
  for(i in 1:repnum){
    fold_test<-train[folds[[i]],]
    # head(fold_test)
    fold_train<-train[-folds[[i]],]
    model<-svm(OTUgroup~.,data=fold_train,probability=TRUE)
    model
    model_pre<-predict(model,newdata = fold_test,decision.values = TRUE, probability = TRUE)
    fc<-append(fc,as.numeric(fold_test$OTUgroup))
    mod_pre<-append(mod_pre,as.numeric(attr(model_pre, "probabilities")[,2]))
  }
  
  pred <- prediction(mod_pre, fc)  
  perf <- performance(pred,"tpr","fpr") 
  x <- unlist(perf@x.values)  
  y <- unlist(perf@y.values)
  plotdata <- data.frame(x,y) 
  names(plotdata) <- c("x", "y")
  AUC[2] = paste("svm AUC:",round(performance(pred,'auc')@y.values[[1]],3),sep = " ")
  
  
  g1 <- g0 + 
    geom_path(data = plotdata,aes(x = x, y = y, colour = x), size=1,color = "blue") + 
    # labs(x = "False positive rate", y = "Ture positive rate") +
    annotate("text", x=0.75, y=0.4, label=paste("Blue: ",AUC[2],sep = ""))
  
  df<-cbind(df,cbind(fc,mod_pre))
  
  #GLM
  max=0
  num=0
  fc<-as.numeric()
  mod_pre<-as.numeric()
  for(i in 1:repnum){
    fold_test<-train[folds[[i]],]
    fold_train<-train[-folds[[i]],]
    model<-glm(OTUgroup~.,family='binomial',data=fold_train)
    model
    model_pre<-predict(model,type='response',newdata=fold_test)
    model_pre
    
    fc<-append(fc,fold_test$OTUgroup)
    mod_pre<-append(mod_pre,as.numeric(model_pre))
  }
  
  pred <- prediction(mod_pre, fc)  
  perf <- performance(pred,"tpr","fpr") 
  x <- unlist(perf@x.values)  ##提取x值
  y <- unlist(perf@y.values)
  plotdata <- data.frame(x,y) 
  names(plotdata) <- c("x", "y")
  AUC[3] = paste("GLM AUC:",round(performance(pred,'auc')@y.values[[1]],3),sep = " ")
  
  g2 <- g1 + 
    geom_path(data = plotdata,aes(x = x, y = y, colour = x), size=1,color = "black") + 
    labs(x = "False positive rate", y = "Ture positive rate") +
    annotate("text", x=0.75, y=0.3, label=paste("Black: ",AUC[3],sep = ""))
  
  g2
  
  df<-cbind(df,cbind(fc,mod_pre))
  
  
  return(list(g2,AUC,df))
}

MicroRF_GC <- function(otu = NULL,tax = NULL,map = NULL,tree = NULL,
                       ps = NULL,group  = "Group",optimal = 20,rfcv = FALSE,nrfcvnum = 5,min = -1,max = 5
){
  
  
  ps = ggClusterNet::inputMicro(otu,tax,map,tree,ps,group  = group) %>% ggClusterNet::scale_micro()
  map = as.data.frame(phyloseq::sample_data(ps))
  #-scaleing relative abundancce#----
  mapping = as.data.frame(phyloseq::sample_data(ps))
  otutab = as.data.frame((ggClusterNet::vegan_otu(ps)))
  tem = colnames(otutab)
  colnames(otutab) = paste("RE",1:length(colnames(otutab)),sep = "")
  
  tem2 = data.frame(ID = colnames(otutab),name = tem)
  # colnames(otutab) = paste("wentao",colnames(otutab),sep = "")
  
  # Set classification info.
  otutab$group = factor(mapping$Group)
  # colnames(otutab) <- gsub("-","_",colnames(otutab)) 
  model_rf= randomForest::randomForest(group ~ ., data=otutab, importance=TRUE, proximity=TRUE)
  print(model_rf)
  #--提取混淆矩阵
  Confusion_matrix <- as.data.frame(model_rf$confusion)
  Confusion_matrix$class.error <- round(Confusion_matrix$class.error,3)
  Confusion_matrix$Group = row.names(Confusion_matrix)
  
  Confusion_matrix <- dplyr::select(Confusion_matrix , Group, everything())  
  #-提取正确率
  model_Accuracy_rates <- paste(round(100-tail(model_rf$err.rate[,1],1)*100,2),"%",sep = "")
  model_Accuracy_rates = data.frame(ID = "model Accuracy rates",model_Accuracy_rates = model_Accuracy_rates)
  colnames(model_Accuracy_rates) = c("Random foreest","Fu wilt model")
  tab2 <- ggpubr::ggtexttable(Confusion_matrix, rows = NULL)
  tab1 <- ggpubr::ggtexttable(model_Accuracy_rates, rows = NULL)
  library(patchwork)
  pn <- tab1/tab2
  
  if (rfcv) {
    result = Micro.rfcv(otu = NULL,tax = NULL,map = NULL,tree = NULL ,ps = ps_rela,group  = "Group",optimal = 20,nrfcvnum = 6)
    
    prfcv = result[[1]]# plot rfcv
    # result[[2]]# plotdata
    rfcvtable = result[[3]]# table rfcv
  } else{
    prfcv = NULL
    rfcvtable = NULL
  }
  
  #------------k可视化
  ###### inportant OTU picked out and plot
  a=as.data.frame(round(randomForest::importance(model_rf), 2))
  a$id=row.names(a)
  head(a)
  
  row.names(a)  = tem
  a$id = tem
  a2<- dplyr::arrange(a, desc(MeanDecreaseAccuracy)) %>% as.data.frame()
  row.names(a2)=a2$id
  # optimal = 40
  a3=head(a2,n=optimal)
  
  OTU =  ggClusterNet::vegan_otu(ps)
  ### pice mapping
  design = as.data.frame(phyloseq::sample_data(ps))
  
  #mean abundance by groups
  iris.split <- split(as.data.frame(OTU),as.factor(design$Group))
  iris.apply <- lapply(iris.split,function(x)colMeans(x,na.rm = TRUE))
  norm2 <- do.call(rbind,iris.apply)%>% # combine result
    t()
  colnames(norm2) = paste(colnames(norm2),"mean",sep = "")
  
  
  ind_fal = merge(a3,norm2,by = "row.names",all = F)
  head(ind_fal)
  
  # plot fire bar 1
  head(a3)
  p1 <- ggplot(a3, aes(x = MeanDecreaseAccuracy, y = reorder(id,MeanDecreaseAccuracy))) +
    geom_point(size=6,pch=21,fill = "#9ACD32",color = "#9ACD32")+
    geom_segment(aes(yend=id),xend=0,size=3,color = "#9ACD32")+
    geom_label(aes(x =MeanDecreaseAccuracy*1.1,  label = id),size = 3) + theme_classic()
  
  # plot 2
  a3<- dplyr::arrange(a3, desc(MeanDecreaseAccuracy))
  a3$iid = paste(1:length(a3$id))
  angle1 = 90 - 360 * ( as.numeric(a3$iid) - 0.5) /length(a3$id)
  a3$id = factor(a3$id,levels = a3$id)
  p2 = a3  %>%
    ggplot(aes(x = factor(id), y = MeanDecreaseAccuracy ,label = id)) +
    geom_bar(stat = 'identity', position = 'dodge',fill = "blue") +
    # scale_fill_manual(values = mi)+
    geom_text(hjust = 0, angle = angle1, alpha = 1) +
    coord_polar() +
    # ylim(c(min,max))+
    theme_void()
  p2
  
  return(list(p1,p2,prfcv,rfcvtable,a3,pn))
}


library(randomForest)
library(caret)
library(ROCR) ##用于计算ROC
library(e1071)
table(sample_data(ps)$Group)
ps = ps %>% subset_samples.wt("Group","Precancer",TRUE) %>% filter_OTU_ps(300)
table(sample_data(ps)$Group)
#ps = ps  %>% filter_OTU_ps(300)
#--三种机器学习方法评测
result = MicroRoc( ps = ps,group  = "Group")
#--提取roc曲线
p <- result[[1]] + 
  mytheme1
p

#提取AUC值
data <- result[[2]]

filename = paste(matpath,"three_method_AUCvalue.csv",sep = "")
write.csv(data,filename,quote = F)

data <- result[[3]]
filename = paste(matpath,"/three_method_AUCdata.csv",sep = "")
write.csv(data,filename,quote = F)

filename = paste(matpath,"/three_method_AUC_plot.pdf",sep = "")
ggsave(filename,p,width = 8,height = 8)
filename = paste(matpath,"/three_method_AUC_plot.jpg",sep = "")
ggsave(filename,p,width = 8,height = 8)




mapping = as.data.frame(phyloseq::sample_data(ps))
ps_rela = ps
#--随机森林全套-如果圈图尚未显示前面几个，就设定max大一点
result = MicroRF(ps = ps,
                 group  = "Group",
                 optimal = 40,rfcv = TRUE,nrfcvnum = 5,
                 min = -1,max = 5)
#> 
#> Call:
#>  randomForest(formula = group ~ ., data = otutab, importance = TRUE,      proximity = TRUE) 
#>                Type of random forest: classification
#>                      Number of trees: 500
#> No. of variables tried at each split: 17
#> 
#>         OOB estimate of  error rate: 0%
#> Confusion matrix:
#>        Group2 Group3 class.error
#> Group2      6      0           0
#> Group3      0      6           0
#> [1] 316
#> [1] 317
#> [1] 318
#> [1] 319
#> [1] 320
#火柴图展示前二十个重要的OTU
p <- result[[1]] + 
  mytheme1
p


optimal = 40
filename = paste(matpath,"/randonforest_loading.pdf",sep = "")
ggsave(filename,p,width = 8,height = optimal/2)
filename = paste(matpath,"/randonforest_loading.jpg",sep = "")
ggsave(filename,p,width = 8,height = optimal/2)
# 圈图展示
p <- result[[2]]
p

filename = paste(matpath,"/randonforest_loading_circle.pdf",sep = "")
ggsave(filename,p,width = 10,height = 15)
filename = paste(matpath,"/randonforest_loading_circle.jpg",sep = "")
ggsave(filename,p,width = 10,height = 15)

p <- result[[6]]
p

filename = paste(matpath,"/Show_model.pdf",sep = "")
ggsave(filename,p,width = 8,height = 4)
filename = paste(matpath,"/Show_model.jpg",sep = "")
ggsave(filename,p,width = 8,height = 4)


# 展示交叉验证结果
p <- result[[3]]
filename = paste(matpath,"/randonforest_cross_check.pdf",sep = "")
ggsave(filename,p,width = 8,height = 12)
data <- result[[4]]
filename = paste(matpath,"/randomforest_cross_data.csv",sep = "")
write.csv(data,filename,quote = F)

data <- result[[5]]
filename = paste(matpath,"/randomforest_data.csv",sep = "")
write.csv(data,filename,quote = F)
