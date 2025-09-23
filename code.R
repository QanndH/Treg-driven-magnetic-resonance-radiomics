
################################ Prognosis analysis   ################################

rm(list=ls())
library(pacman)
p_load(irr,stringr,caret,pROC,measures,glmnet,scales,rms,ResourceSelection
       ,ggsci,ggplot2,ggpubr,ComplexHeatmap,circlize
       ,CBCgrps,stats,dplyr,modEvA,data.table,sasLM,broom
       ,survival,survMisc,survminer,forestplot,cmprsk,rmda,MASS
       ,remotes,jskm,ggradar
       ,limma
)

######################################### CNS4 GBM   ################################

TCGA_analysis <- read.csv("CNS4_Treg_TCGA_analysis.csv",row.names = 1)
colnames(TCGA_analysis)
var1 <- names(TCGA_analysis)[c(1:6)]
for(i in var1){
  TCGA_analysis[,i]=as.factor(TCGA_analysis[,i])
} 


#########################################    baseline  #################################
library(CBCgrps)
A="CNS4"
OUTtab<-twogrps(TCGA_analysis[,var1],gvar ="Treg",ShowStatistic=T,cat.rd = 2)
OUTtab$Table
print(OUTtab$Table, quote = T)
write.csv(OUTtab$Table,file=paste0(A,"_Baseline data three-line table.csv"),row.names = F)

######################################### Kaplan-Meier curve  ################################
if(T){
  library(survival)
  library(survminer)
  library(dplyr)
  rc=c("#386CB0","#bd3106","#89a6bb","#f19685","#B5b1d1")
  KM=function(data,V,x,A=B,po=c(12,0.27),lo=c(0.82,0.83),break.time.by=12){
    var=V
    for(i in 1:length(var)){
      model2<-paste0("Surv(",yname1,",",yname2,")~",var[i])
      diff <- survdiff(formula(model2),data=data)
      pValue <- 1-pchisq(diff$chisq,df=1)
      pValue <- signif(pValue,4)
      fit <- survfit(formula(model2),data=data)
      P<-ggsurvplot(fit, 
                    data=data, 
                    palette=rc, 
                    legend=lo,
                    legend.labs=levels(data[,colnames(data)==var[i]]), 
                    legend.title=var[i], 
                    conf.int = F,
                    conf.int.style="ribbon",
                    pval=paste0("p value:",ifelse(round(pValue,3)<0.001,"< 0.001",round(pValue,3))), 
                    pval.size=5, 
                    pval.coord=po,
                    break.time.by=12,
                    risk.table = T, 
                    tables.height = 0.35,
                    risk.table.title="",
                    risk.table.col = 'black', 
                    xlab = "Overall Survival(month)", 
                    conf.int.alpha=0.1,
                    cumevents = FALSE,  ncensor.plot = FALSE,
                    ggtheme = theme_classic2()+
                      theme(plot.title = element_text(hjust = 0.5, size = 10,face = 'bold',color = 'black'),
                            axis.title.x = element_text(hjust = 0.5, size = 10,face = 'bold',color = 'black'), 
                            axis.title.y = element_text(hjust = 0.5, size = 10,face = 'bold',color = 'black'), 
                            
                            axis.text = element_text(size = 10, face = 'bold',colour = 'black'),
                            legend.title = element_text(size = 12,face = 'bold',  colour = 'black'),
                            legend.text = element_text(size = 12, face = 'bold', colour = 'black'),
                            legend.background = element_blank(),
                            legend.key = element_blank(),
                            legend.key.size = unit(1,'cm')))
      pdf(file = paste0(var[i],"_KM_",A,".pdf"),onefile = F, width =4.5,             
          height =4,
          family="serif")
      print(P)
      dev.off()
      
    }
  }
  KMdata=TCGA_analysis;dim(KMdata) 
  KMdata$Treg = relevel(KMdata$Treg,"Low")
  var1=c("Age","Gender","KPS","Radiation",             
         "Chemotherapy","Treg")
  yname1="time"
  yname2="status"
  model2=paste0("Surv(",yname1,",",yname2,")~",var1[1])
  #KM(KMdata,var1,A=A,po=c(55,0.25),lo = c(0.70,0.63),break.time.by =12 )  
}

######################################### COX analysis  ################################
#ForestPlot
ForestPlot=function(labeltext = row_name1,
                    new_page = TRUE,
                    graph.pos = 2,
                    MLU=forest3[,c("SHR.x", "lower.x", "upper.x")],
                    text_cex=c(1.1,1.35,1.2),
                    is.summary=!grepl("vs.",row_name1[,1])){
  forestplot(labeltext = labeltext,  
             MLU, 
             is.summary=is.summary,
             zero=1, 
             graph.pos = graph.pos,  
             xlog=T,  
             boxsize=0.3,  
             fn.ci_norm = fpDrawCircleCI,
             ci.vertices = T ,
             ci.vertices.height = 0.3,
             col=fpColors(box=rc[2],line='#333649',summary="#8B008B",zero = rc[1]), 
             ldata.ci=3, 
             lwd.ci = 2, 
             lty.ci = 1,
             grid = structure(c(1), gp =gpar(lty = 2,lwd=3, col = rc[1])), 
             line.margin=unit(13,"mm"), 
             lineheight=unit(8,"mm"), 
             colgap=unit(3,"mm"), 
             txt_gp=fpTxtGp(ticks=gpar(cex=text_cex[1]),summary=gpar(cex=text_cex[2]),cex=text_cex[3]),
             fontfamily= "Times New Roman",
             graphwidth=unit(80,"mm"), 
             lwd.xaxis = 1,
             hrzl_lines=list("2"=gpar(lty=1,lwd=2)),
             new_page = new_page) 
}

if(T){
  xvname1<-var1
  xvname2<-""
  names<-xvname1<-var1
  str(KMdata)
  data=KMdata
  surv<-paste0("Surv(",yname1,",",yname2,")~")
  univarcox<- function(x){
    if(x %in% xvname1 ){
      data[,colnames(data)==x]<-factor(data[,colnames(data)==x])
      n=table(data[,colnames(data)==x])
      N=sum(n)
      n=n[2:length(n)]
      pn=n/N*100
      category<-levels(data[,colnames(data)==x])
      characteristics<-c()
      for(i in 2:length(category)){
        characteristics[i-1]<-paste0(x,": ",category[i]," vs. ",category[1])
      }
    }else{
      characteristics=x
    }
    surv<-paste0("Surv(",yname1,",",yname2,")~")
    formu<-as.formula(paste0(surv,x))
    unicox<-coxph(formu,data=data)
    unisum<-summary(unicox)
    HR<-round(unisum$coefficients[,2],3)
    Pvalue<-unisum$coefficients[,5]
    lower<-round(unisum$conf.int[,"lower .95"],3)
    upper<-round(unisum$conf.int[,"upper .95"],3)
    CI95<-paste0(round(unisum$conf.int[,c(3,4)],3),collapse = '-') 
    univarcox<-data.frame("names"=x,
                          'characteristics'=characteristics,
                          "n"=as.numeric(n),
                          "pn"=as.numeric(round(pn,1)),
                          'HazardRatio'=HR,
                          'lower'=lower,
                          'upper'=upper,
                          'Pvalue'=ifelse(Pvalue < 0.001, "< 0.001", round(Pvalue,3)))
    return(univarcox)
  }
  (variable_names<-c(xvname1))
  univar<-lapply(variable_names,univarcox)
  univartable<-do.call(rbind,lapply(univar,data.frame))
  univartable$`n(%)`<-paste0(univartable$n,'(',univartable$pn,')')
  univartable$`HR(95%CI)`<-paste0(univartable$HazardRatio,'(',univartable$lower,"-",univartable$upper,')')
  univartable2<-dplyr::select(univartable,names,characteristics,`n(%)`,`HR(95%CI)`,Pvalue)
  characteristics<-c()
  characteristics2<-c()
  for (x in names) {
    if(x %in% xvname1 ){
      category<-levels(data[,colnames(data)==x])
      characteristics<-c()
      for(i in 2:length(category)){
        characteristics[i-1]<-paste0(x,": ",category[i]," vs. ",category[1])
      }
    }else{
      characteristics=x
    }
    characteristics2<-append(characteristics2,characteristics)
  }
  (form<-as.formula(paste0(surv,paste0(names,collapse = '+'))))
  multicox<-coxph(formula = form,data = data)
  multisum<-summary(multicox)
  muHR<-round(multisum$coefficients[,2],3)
  muPvalue<-multisum$coefficients[,5]
  muCIdown<-round(multisum$conf.int[,3],3)
  muCIup<-round(multisum$conf.int[,4],3)
  muCI<-paste0(muCIdown,'-',muCIup)
  multicox<-data.frame(
    'characteristics'=characteristics2,
    'HazardRatio'=muHR,
    'lower'=muCIdown,
    'upper'=muCIup,
    'Pvalue'=ifelse(muPvalue < 0.001, "< 0.001", round(muPvalue,3)))
  rownames(multicox)<-NULL
  multicox$`HR(95%CI)`<-paste0(multicox$HazardRatio,'(',multicox$lower,"-",multicox$upper,')')
  multicox2<-dplyr::select(multicox,characteristics,`HR(95%CI)`,Pvalue)
  uni_multi<-dplyr::full_join(univartable2,multicox2,by="characteristics")
  uni_multi$characteristics <- as.character(uni_multi$characteristics)
  uni_multi2<-uni_multi[,2:7]
  table_subtitle <- c(NA,"n(%)","HR (95% CI)","P value","HR (95% CI)","P value")
  comtable<-rbind(table_subtitle,uni_multi2,stringsAsFactors = F)
  colnames(comtable)<-c("","","Univariate analysis","","Multivariate analysis","")
  comtable[is.na(comtable)] <- ""
  write.csv(comtable,file=paste0(A,"_Uni_and_Multivariate.csv"), quote = F, row.names = F)
  
  forest<-dplyr::full_join(univartable,multicox,by="characteristics")
  forest[is.na(forest$`HR(95%CI).y`),"HR(95%CI).y"]<- ""
  forest[is.na(forest$HazardRatio.y),"HazardRatio.y"]<- 1
  forest
  forest2<-forest[,2:15]
  for(i in 1:length(xvname1)){
    
    forest2=rbind(forest2[1:min(grep(xvname1[i],forest2[,1]))-1,],
                  c(paste0(xvname1[i],"(ref=",str_split(forest2[grepl(xvname1[i],forest2[,1]),1][1],"vs. ",simplify = T)[,2],")"),rep("",ncol(forest2)-1)),
                  forest2[min(grep(xvname1[i],forest2[,1])):nrow(forest2),])
    
  }
  row_name1 <- cbind(c("Charateristics", forest2$characteristics),c("n(%)", forest2$`n(%)`),c("Unadj.HR(95%CI)",forest2$`HR(95%CI).x`),c("P value", forest2$Pvalue.x))
  
  tmp=str_split(row_name1[,1],": ",simplify = T)
  tmp[tmp[,2]!="",1]=tmp[tmp[,2]!="",2]
  tmp=str_split(tmp[,1]," vs. ",simplify = T)
  row_name1[,1]=tmp[,1]
  row_name2 <- cbind(c("Adj.HR(95%CI)",forest2$`HR(95%CI).y`),c("P value", forest2$Pvalue.y))
  forest3 <- rbind(rep(NA, 4), forest2)
  forest3$HazardRatio.x<-as.numeric(forest3$HazardRatio.x)
  forest3$lower.x<-as.numeric(forest3$lower.x)
  forest3$upper.x<-as.numeric(forest3$upper.x)
  
  forest3$HazardRatio.y<-as.numeric(forest3$HazardRatio.y)
  forest3$lower.y<-as.numeric(forest3$lower.y)
  forest3$upper.y<-as.numeric(forest3$upper.y)
  if(T){
    forest3$lower.y=ifelse(forest3$lower.y==0,1,forest3$lower.y)
    
    forest3$upper.y=ifelse(is.infinite(forest3$upper.y)|forest3$upper.y>100,1,forest3$upper.y)
    forest3$HazardRatio.y=ifelse(forest3$HazardRatio.y==0,1,forest3$HazardRatio.y)
    
    forest3$lower.x=ifelse(forest3$lower.x==0,1,forest3$lower.x)
    forest3$HazardRatio.x=ifelse(forest3$HazardRatio.x==0,1,forest3$HazardRatio.x)
    
    forest3$upper.x=ifelse(is.infinite(forest3$upper.x)|forest3$upper.x>100,1,forest3$upper.x)
  }
  if(A=="CNS4"){
    pdf(file=paste0(A,"_Uni_and_Multivariate.pdf"),onefile = FALSE,
        width = 24,             
        height =8,family="serif") 
    grid.newpage()
    borderWidth <- unit(4, "pt")
    width <- unit(convertX(unit(1, "npc") - borderWidth, unitTo = "npc", valueOnly = TRUE)/2, "npc")
    
    pushViewport(viewport(layout = grid.layout(nrow=1, ncol=3,widths = unit.c(width,borderWidth,width/2))))
    
    pushViewport(viewport(layout.pos.col = 1))
    
    p=ForestPlot(labeltext = row_name1,
                 new_page = F,
                 graph.pos = 4,
                 MLU=forest3[,c("HazardRatio.x", "lower.x", "upper.x")],
                 text_cex = c(1.3,1.5,1.4),
                 is.summary=c(T,grepl("ref=",row_name1[,1])[2:nrow(row_name1)]))
    print(p)
    upViewport()
    
    pushViewport(viewport(layout.pos.col = 3))
    
    p1=ForestPlot(labeltext = row_name2,
                  new_page = F,
                  graph.pos = 2,
                  MLU=forest3[,c("HazardRatio.y", "lower.y", "upper.y")],
                  text_cex = c(1.3,1.5,1.4),
                  is.summary=c(T,grepl("ref=",row_name1[,1])[2:nrow(row_name1)]))
    print(p1) 
    dev.off()
  }
  
}

######################################### CNS4 GBM Radiation subgroup   ################################

TCGA_analysis <- read.csv("CNS4_Treg_TCGA_analysis.csv",row.names = 1)
colnames(TCGA_analysis)
TCGA_analysis <- subset(TCGA_analysis,TCGA_analysis$Radiation=="YES");dim(TCGA_analysis)
var1 <- names(TCGA_analysis)[c(1:3,5:6)]
for(i in var1){
  TCGA_analysis[,i]=as.factor(TCGA_analysis[,i])
} 


#########################################    baseline  #################################
library(CBCgrps)
A="CNS4"
OUTtab<-twogrps(TCGA_analysis[,var1],gvar ="Treg",ShowStatistic=T,cat.rd = 2)
OUTtab$Table
print(OUTtab$Table, quote = T)
write.csv(OUTtab$Table,file=paste0(A,"_Baseline data three-line table.csv"),row.names = F)


######################################### COX analysis  ################################

if(T){
  xvname1<-var1
  xvname2<-""
  names<-xvname1<-var1
  str(KMdata)
  data=KMdata
  surv<-paste0("Surv(",yname1,",",yname2,")~")
  univarcox<- function(x){
    if(x %in% xvname1 ){
      data[,colnames(data)==x]<-factor(data[,colnames(data)==x])
      n=table(data[,colnames(data)==x])
      N=sum(n)
      n=n[2:length(n)]
      pn=n/N*100
      category<-levels(data[,colnames(data)==x])
      characteristics<-c()
      for(i in 2:length(category)){
        characteristics[i-1]<-paste0(x,": ",category[i]," vs. ",category[1])
      }
    }else{
      characteristics=x
    }
    surv<-paste0("Surv(",yname1,",",yname2,")~")
    formu<-as.formula(paste0(surv,x))
    unicox<-coxph(formu,data=data)
    unisum<-summary(unicox)
    HR<-round(unisum$coefficients[,2],3)
    Pvalue<-unisum$coefficients[,5]
    lower<-round(unisum$conf.int[,"lower .95"],3)
    upper<-round(unisum$conf.int[,"upper .95"],3)
    CI95<-paste0(round(unisum$conf.int[,c(3,4)],3),collapse = '-') 
    univarcox<-data.frame("names"=x,
                          'characteristics'=characteristics,
                          "n"=as.numeric(n),
                          "pn"=as.numeric(round(pn,1)),
                          'HazardRatio'=HR,
                          'lower'=lower,
                          'upper'=upper,
                          'Pvalue'=ifelse(Pvalue < 0.001, "< 0.001", round(Pvalue,3)))
    return(univarcox)
  }
  (variable_names<-c(xvname1))
  univar<-lapply(variable_names,univarcox)
  univartable<-do.call(rbind,lapply(univar,data.frame))
  univartable$`n(%)`<-paste0(univartable$n,'(',univartable$pn,')')
  univartable$`HR(95%CI)`<-paste0(univartable$HazardRatio,'(',univartable$lower,"-",univartable$upper,')')
  univartable2<-dplyr::select(univartable,names,characteristics,`n(%)`,`HR(95%CI)`,Pvalue)
  characteristics<-c()
  characteristics2<-c()
  for (x in names) {
    if(x %in% xvname1 ){
      category<-levels(data[,colnames(data)==x])
      characteristics<-c()
      for(i in 2:length(category)){
        characteristics[i-1]<-paste0(x,": ",category[i]," vs. ",category[1])
      }
    }else{
      characteristics=x
    }
    characteristics2<-append(characteristics2,characteristics)
  }
  (form<-as.formula(paste0(surv,paste0(names,collapse = '+'))))
  multicox<-coxph(formula = form,data = data)
  multisum<-summary(multicox)
  muHR<-round(multisum$coefficients[,2],3)
  muPvalue<-multisum$coefficients[,5]
  muCIdown<-round(multisum$conf.int[,3],3)
  muCIup<-round(multisum$conf.int[,4],3)
  muCI<-paste0(muCIdown,'-',muCIup)
  multicox<-data.frame(
    'characteristics'=characteristics2,
    'HazardRatio'=muHR,
    'lower'=muCIdown,
    'upper'=muCIup,
    'Pvalue'=ifelse(muPvalue < 0.001, "< 0.001", round(muPvalue,3)))
  rownames(multicox)<-NULL
  multicox$`HR(95%CI)`<-paste0(multicox$HazardRatio,'(',multicox$lower,"-",multicox$upper,')')
  multicox2<-dplyr::select(multicox,characteristics,`HR(95%CI)`,Pvalue)
  uni_multi<-dplyr::full_join(univartable2,multicox2,by="characteristics")
  uni_multi$characteristics <- as.character(uni_multi$characteristics)
  uni_multi2<-uni_multi[,2:7]
  table_subtitle <- c(NA,"n(%)","HR (95% CI)","P value","HR (95% CI)","P value")
  comtable<-rbind(table_subtitle,uni_multi2,stringsAsFactors = F)
  colnames(comtable)<-c("","","Univariate analysis","","Multivariate analysis","")
  comtable[is.na(comtable)] <- ""
  write.csv(comtable,file=paste0(A,"_Uni_and_Multivariate.csv"), quote = F, row.names = F)
  
  forest<-dplyr::full_join(univartable,multicox,by="characteristics")
  forest[is.na(forest$`HR(95%CI).y`),"HR(95%CI).y"]<- ""
  forest[is.na(forest$HazardRatio.y),"HazardRatio.y"]<- 1
  forest
  forest2<-forest[,2:15]
  for(i in 1:length(xvname1)){
    
    forest2=rbind(forest2[1:min(grep(xvname1[i],forest2[,1]))-1,],
                  c(paste0(xvname1[i],"(ref=",str_split(forest2[grepl(xvname1[i],forest2[,1]),1][1],"vs. ",simplify = T)[,2],")"),rep("",ncol(forest2)-1)),
                  forest2[min(grep(xvname1[i],forest2[,1])):nrow(forest2),])
    
  }
  row_name1 <- cbind(c("Charateristics", forest2$characteristics),c("n(%)", forest2$`n(%)`),c("Unadj.HR(95%CI)",forest2$`HR(95%CI).x`),c("P value", forest2$Pvalue.x))
  
  tmp=str_split(row_name1[,1],": ",simplify = T)
  tmp[tmp[,2]!="",1]=tmp[tmp[,2]!="",2]
  tmp=str_split(tmp[,1]," vs. ",simplify = T)
  row_name1[,1]=tmp[,1]
  row_name2 <- cbind(c("Adj.HR(95%CI)",forest2$`HR(95%CI).y`),c("P value", forest2$Pvalue.y))
  forest3 <- rbind(rep(NA, 4), forest2)
  forest3$HazardRatio.x<-as.numeric(forest3$HazardRatio.x)
  forest3$lower.x<-as.numeric(forest3$lower.x)
  forest3$upper.x<-as.numeric(forest3$upper.x)
  
  forest3$HazardRatio.y<-as.numeric(forest3$HazardRatio.y)
  forest3$lower.y<-as.numeric(forest3$lower.y)
  forest3$upper.y<-as.numeric(forest3$upper.y)
  if(T){
    forest3$lower.y=ifelse(forest3$lower.y==0,1,forest3$lower.y)
    
    forest3$upper.y=ifelse(is.infinite(forest3$upper.y)|forest3$upper.y>100,1,forest3$upper.y)
    forest3$HazardRatio.y=ifelse(forest3$HazardRatio.y==0,1,forest3$HazardRatio.y)
    
    forest3$lower.x=ifelse(forest3$lower.x==0,1,forest3$lower.x)
    forest3$HazardRatio.x=ifelse(forest3$HazardRatio.x==0,1,forest3$HazardRatio.x)
    
    forest3$upper.x=ifelse(is.infinite(forest3$upper.x)|forest3$upper.x>100,1,forest3$upper.x)
  }
  if(A=="CNS4"){
    pdf(file=paste0(A,"_Uni_and_Multivariate.pdf"),onefile = FALSE,
        width = 24,             
        height =8,family="serif") 
    grid.newpage()
    borderWidth <- unit(4, "pt")
    width <- unit(convertX(unit(1, "npc") - borderWidth, unitTo = "npc", valueOnly = TRUE)/2, "npc")
    
    pushViewport(viewport(layout = grid.layout(nrow=1, ncol=3,widths = unit.c(width,borderWidth,width/2))))
    
    pushViewport(viewport(layout.pos.col = 1))
    
    p=ForestPlot(labeltext = row_name1,
                 new_page = F,
                 graph.pos = 4,
                 MLU=forest3[,c("HazardRatio.x", "lower.x", "upper.x")],
                 text_cex = c(1.3,1.5,1.4),
                 is.summary=c(T,grepl("ref=",row_name1[,1])[2:nrow(row_name1)]))
    print(p)
    upViewport()
    
    pushViewport(viewport(layout.pos.col = 3))
    
    p1=ForestPlot(labeltext = row_name2,
                  new_page = F,
                  graph.pos = 2,
                  MLU=forest3[,c("HazardRatio.y", "lower.y", "upper.y")],
                  text_cex = c(1.3,1.5,1.4),
                  is.summary=c(T,grepl("ref=",row_name1[,1])[2:nrow(row_name1)]))
    print(p1) 
    dev.off()
  }
  
}


######################################### CNS5 GBM Radiation subgroup   ################################

TCGA_analysis <- read.csv("CNS5_Treg_TCGA_analysis.csv",row.names = 1)
colnames(TCGA_analysis)
TCGA_analysis <- subset(TCGA_analysis,TCGA_analysis$Radiation=="YES");dim(TCGA_analysis)
var1 <- names(TCGA_analysis)[c(1:3,5:6)]
for(i in var1){
  TCGA_analysis[,i]=as.factor(TCGA_analysis[,i])
} 


#########################################    baseline  #################################
library(CBCgrps)
A="CNS5"
OUTtab<-twogrps(TCGA_analysis[,var1],gvar ="Treg",ShowStatistic=T,cat.rd = 2)
OUTtab$Table
print(OUTtab$Table, quote = T)
write.csv(OUTtab$Table,file=paste0(A,"_Baseline data three-line table.csv"),row.names = F)


######################################### COX analysis  ################################

if(T){
  xvname1<-var1
  xvname2<-""
  names<-xvname1<-var1
  str(KMdata)
  data=KMdata
  surv<-paste0("Surv(",yname1,",",yname2,")~")
  univarcox<- function(x){
    if(x %in% xvname1 ){
      data[,colnames(data)==x]<-factor(data[,colnames(data)==x])
      n=table(data[,colnames(data)==x])
      N=sum(n)
      n=n[2:length(n)]
      pn=n/N*100
      category<-levels(data[,colnames(data)==x])
      characteristics<-c()
      for(i in 2:length(category)){
        characteristics[i-1]<-paste0(x,": ",category[i]," vs. ",category[1])
      }
    }else{
      characteristics=x
    }
    surv<-paste0("Surv(",yname1,",",yname2,")~")
    formu<-as.formula(paste0(surv,x))
    unicox<-coxph(formu,data=data)
    unisum<-summary(unicox)
    HR<-round(unisum$coefficients[,2],3)
    Pvalue<-unisum$coefficients[,5]
    lower<-round(unisum$conf.int[,"lower .95"],3)
    upper<-round(unisum$conf.int[,"upper .95"],3)
    CI95<-paste0(round(unisum$conf.int[,c(3,4)],3),collapse = '-') 
    univarcox<-data.frame("names"=x,
                          'characteristics'=characteristics,
                          "n"=as.numeric(n),
                          "pn"=as.numeric(round(pn,1)),
                          'HazardRatio'=HR,
                          'lower'=lower,
                          'upper'=upper,
                          'Pvalue'=ifelse(Pvalue < 0.001, "< 0.001", round(Pvalue,3)))
    return(univarcox)
  }
  (variable_names<-c(xvname1))
  univar<-lapply(variable_names,univarcox)
  univartable<-do.call(rbind,lapply(univar,data.frame))
  univartable$`n(%)`<-paste0(univartable$n,'(',univartable$pn,')')
  univartable$`HR(95%CI)`<-paste0(univartable$HazardRatio,'(',univartable$lower,"-",univartable$upper,')')
  univartable2<-dplyr::select(univartable,names,characteristics,`n(%)`,`HR(95%CI)`,Pvalue)
  characteristics<-c()
  characteristics2<-c()
  for (x in names) {
    if(x %in% xvname1 ){
      category<-levels(data[,colnames(data)==x])
      characteristics<-c()
      for(i in 2:length(category)){
        characteristics[i-1]<-paste0(x,": ",category[i]," vs. ",category[1])
      }
    }else{
      characteristics=x
    }
    characteristics2<-append(characteristics2,characteristics)
  }
  (form<-as.formula(paste0(surv,paste0(names,collapse = '+'))))
  multicox<-coxph(formula = form,data = data)
  multisum<-summary(multicox)
  muHR<-round(multisum$coefficients[,2],3)
  muPvalue<-multisum$coefficients[,5]
  muCIdown<-round(multisum$conf.int[,3],3)
  muCIup<-round(multisum$conf.int[,4],3)
  muCI<-paste0(muCIdown,'-',muCIup)
  multicox<-data.frame(
    'characteristics'=characteristics2,
    'HazardRatio'=muHR,
    'lower'=muCIdown,
    'upper'=muCIup,
    'Pvalue'=ifelse(muPvalue < 0.001, "< 0.001", round(muPvalue,3)))
  rownames(multicox)<-NULL
  multicox$`HR(95%CI)`<-paste0(multicox$HazardRatio,'(',multicox$lower,"-",multicox$upper,')')
  multicox2<-dplyr::select(multicox,characteristics,`HR(95%CI)`,Pvalue)
  uni_multi<-dplyr::full_join(univartable2,multicox2,by="characteristics")
  uni_multi$characteristics <- as.character(uni_multi$characteristics)
  uni_multi2<-uni_multi[,2:7]
  table_subtitle <- c(NA,"n(%)","HR (95% CI)","P value","HR (95% CI)","P value")
  comtable<-rbind(table_subtitle,uni_multi2,stringsAsFactors = F)
  colnames(comtable)<-c("","","Univariate analysis","","Multivariate analysis","")
  comtable[is.na(comtable)] <- ""
  write.csv(comtable,file=paste0(A,"_Uni_and_Multivariate.csv"), quote = F, row.names = F)
  
  forest<-dplyr::full_join(univartable,multicox,by="characteristics")
  forest[is.na(forest$`HR(95%CI).y`),"HR(95%CI).y"]<- ""
  forest[is.na(forest$HazardRatio.y),"HazardRatio.y"]<- 1
  forest
  forest2<-forest[,2:15]
  for(i in 1:length(xvname1)){
    
    forest2=rbind(forest2[1:min(grep(xvname1[i],forest2[,1]))-1,],
                  c(paste0(xvname1[i],"(ref=",str_split(forest2[grepl(xvname1[i],forest2[,1]),1][1],"vs. ",simplify = T)[,2],")"),rep("",ncol(forest2)-1)),
                  forest2[min(grep(xvname1[i],forest2[,1])):nrow(forest2),])
    
  }
  row_name1 <- cbind(c("Charateristics", forest2$characteristics),c("n(%)", forest2$`n(%)`),c("Unadj.HR(95%CI)",forest2$`HR(95%CI).x`),c("P value", forest2$Pvalue.x))
  
  tmp=str_split(row_name1[,1],": ",simplify = T)
  tmp[tmp[,2]!="",1]=tmp[tmp[,2]!="",2]
  tmp=str_split(tmp[,1]," vs. ",simplify = T)
  row_name1[,1]=tmp[,1]
  row_name2 <- cbind(c("Adj.HR(95%CI)",forest2$`HR(95%CI).y`),c("P value", forest2$Pvalue.y))
  forest3 <- rbind(rep(NA, 4), forest2)
  forest3$HazardRatio.x<-as.numeric(forest3$HazardRatio.x)
  forest3$lower.x<-as.numeric(forest3$lower.x)
  forest3$upper.x<-as.numeric(forest3$upper.x)
  
  forest3$HazardRatio.y<-as.numeric(forest3$HazardRatio.y)
  forest3$lower.y<-as.numeric(forest3$lower.y)
  forest3$upper.y<-as.numeric(forest3$upper.y)
  if(T){
    forest3$lower.y=ifelse(forest3$lower.y==0,1,forest3$lower.y)
    
    forest3$upper.y=ifelse(is.infinite(forest3$upper.y)|forest3$upper.y>100,1,forest3$upper.y)
    forest3$HazardRatio.y=ifelse(forest3$HazardRatio.y==0,1,forest3$HazardRatio.y)
    
    forest3$lower.x=ifelse(forest3$lower.x==0,1,forest3$lower.x)
    forest3$HazardRatio.x=ifelse(forest3$HazardRatio.x==0,1,forest3$HazardRatio.x)
    
    forest3$upper.x=ifelse(is.infinite(forest3$upper.x)|forest3$upper.x>100,1,forest3$upper.x)
  }
  if(A=="CNS5"){
    pdf(file=paste0(A,"_Uni_and_Multivariate.pdf"),onefile = FALSE,
        width = 24,             
        height =8,family="serif") 
    grid.newpage()
    borderWidth <- unit(4, "pt")
    width <- unit(convertX(unit(1, "npc") - borderWidth, unitTo = "npc", valueOnly = TRUE)/2, "npc")
    
    pushViewport(viewport(layout = grid.layout(nrow=1, ncol=3,widths = unit.c(width,borderWidth,width/2))))
    
    pushViewport(viewport(layout.pos.col = 1))
    
    p=ForestPlot(labeltext = row_name1,
                 new_page = F,
                 graph.pos = 4,
                 MLU=forest3[,c("HazardRatio.x", "lower.x", "upper.x")],
                 text_cex = c(1.3,1.5,1.4),
                 is.summary=c(T,grepl("ref=",row_name1[,1])[2:nrow(row_name1)]))
    print(p)
    upViewport()
    
    pushViewport(viewport(layout.pos.col = 3))
    
    p1=ForestPlot(labeltext = row_name2,
                  new_page = F,
                  graph.pos = 2,
                  MLU=forest3[,c("HazardRatio.y", "lower.y", "upper.y")],
                  text_cex = c(1.3,1.5,1.4),
                  is.summary=c(T,grepl("ref=",row_name1[,1])[2:nrow(row_name1)]))
    print(p1) 
    dev.off()
  }
  
}
######################################### CNS5 FJMU Radiation subgroup   ################################
FJMU_analysis <- read.csv("CNS5-FJMU-Treg-analysis.csv",row.names = 1)
colnames(FJMU_analysis)
var1 <- names(FJMU_analysis)[c(1:10)]
yname1 <- "Survival.time"
yname2 <-"Outcome"
for(i in colnames(FJMU_analysis)){
  if(is.character(FJMU_analysis[,i])){FJMU_analysis[,i]=as.factor(FJMU_analysis[,i])}
}
#########################################    baseline  #################################
library(CBCgrps)
A="FJMU"
OUTtab<-twogrps(FJMU_analysis[,var1],gvar ="Treg",ShowStatistic=T,cat.rd = 2)
OUTtab$Table
print(OUTtab$Table, quote = T)
write.csv(OUTtab$Table,file=paste0(A,"_Baseline data three-line table.csv"),row.names = F)
######################################### COX analysis  ################################
if(T){
  names<-xvname1<-var1
  xvname2<-""
  data=FJMU_analysis
  surv<-paste0("Surv(",yname1,",",yname2,")~")
  univarcox<- function(x){
    if(x %in% xvname1 ){
      if (length(table(data[,x]))>5){
        characteristics=x
      }
      else{
        data[,colnames(data)==x]<-factor(data[,colnames(data)==x])
        category<-levels(data[,colnames(data)==x])
        characteristics<-c()
        for(i in 2:length(category)){
          characteristics[i-1]<-paste0(x,": ",category[i]," vs. ",category[1])
        }
      }
    }
    surv<-paste0("Surv(",yname1,",",yname2,")~")
    formu<-as.formula(paste0(surv,x))
    unicox<-coxph(formu,data=data)
    unisum<-summary(unicox)
    HR<-round(unisum$coefficients[,2],3)
    Pvalue<-unisum$coefficients[,5]
    lower<-round(unisum$conf.int[,"lower .95"],3)
    upper<-round(unisum$conf.int[,"upper .95"],3)
    CI95<-paste0(round(unisum$conf.int[,c(3,4)],3),collapse = '-') 
    univarcox<-data.frame("names"=x,
                          'Characteristics'=characteristics,
                          'HazardRatio'=HR,
                          'lower'=lower,
                          'upper'=upper,
                          'Pvalue'=ifelse(Pvalue < 0.001, "< 0.001", round(Pvalue,3)))
    return(univarcox)
  }
  (variable_names<-c(xvname1))
  univar<-lapply(variable_names,univarcox)
  univartable<-do.call(rbind,lapply(univar,data.frame))
  univartable$`HR(95%CI)`<-paste0(univartable$HazardRatio,'(',univartable$lower,"-",univartable$upper,')')
  univartable2<-dplyr::select(univartable,names,Characteristics,`HR(95%CI)`,Pvalue)
}

if(T){
  characteristics<-c()
  characteristics2<-c()
  for (x in names) {
    if(x %in% xvname1 ){
      if (length(table(data[,x]))>5){
        characteristics=x
      }
      else{
        category<-levels(data[,colnames(data)==x])
        characteristics<-c()
        for(i in 2:length(category)){
          characteristics[i-1]<-paste0(x,": ",category[i]," vs. ",category[1])
        }
      }
    }
    characteristics2<-append(characteristics2,characteristics)
  }
}
if(T){
surv<-paste0("Surv(",yname1,",",yname2,")~")
(form<-as.formula(paste0(surv,paste0(names,collapse = '+'))))
multicox<-coxph(formula = form,data = data)
multisum<-summary(multicox)
muHR<-round(multisum$coefficients[,2],3)
muPvalue<-multisum$coefficients[,5]
muCIdown<-round(multisum$conf.int[,3],3)
muCIup<-round(multisum$conf.int[,4],3)
muCI<-paste0(muCIdown,'-',muCIup)
multicox<-data.frame(
  'Characteristics'=characteristics2,
  'HazardRatio'=muHR,
  'lower'=muCIdown,
  'upper'=muCIup,
  'Pvalue'=ifelse(muPvalue < 0.001, "< 0.001", round(muPvalue,3)))
rownames(multicox)<-NULL
multicox$`HR(95%CI)`<-paste0(multicox$HazardRatio,'(',multicox$lower,"-",multicox$upper,')')
multicox2<-dplyr::select(multicox,Characteristics,`HR(95%CI)`,Pvalue)
}

if(T){
  uni_multi<-dplyr::full_join(univartable2,multicox2,by="Characteristics")
  uni_multi$characteristics <- as.character(uni_multi$Characteristics)
  uni_multi2<-uni_multi[,2:6]
  table_subtitle <- c(NA,"HR (95% CI)","P value","HR (95% CI)","P value")
  comtable<-rbind(table_subtitle,uni_multi2,stringsAsFactors = F)
  colnames(comtable)<-c("","Univariate analysis","","Multivariate analysis","")
  comtable[is.na(comtable)] <- ""
  str(comtable)
}
write.csv(comtable,"Uni_and_Multivariate.csv", quote = F, row.names = F)#   ### 森林图


if(T){
  forest<-dplyr::full_join(univartable,multicox,by="Characteristics")
  forest[is.na(forest$`HR(95%CI).y`),"HR(95%CI).y"]<- ""
  forest[is.na(forest$HazardRatio.y),"HazardRatio.y"]<- 1
  forest
  forest2<-forest[,2:12]
  for(i in 1:length(xvname1)){
    
    forest2=rbind(forest2[1:min(grep(xvname1[i],forest2[,1]))-1,],
                  c(xvname1[i],rep("",ncol(forest2)-1)),
                  forest2[min(grep(xvname1[i],forest2[,1])):nrow(forest2),])
    
  }
  row_name1 <- cbind(c("Characteristics", forest2$Characteristics),c("Unadj.HR(95%CI)",forest2$`HR(95%CI).x`),c("P value", forest2$Pvalue.x))
  
  tmp=str_split(row_name1[,1],": ",simplify = T)
  tmp[tmp[,2]!="",1]=tmp[tmp[,2]!="",2]
  row_name1[,1]=tmp[,1]
  row_name2 <- cbind(c("Adj.HR(95%CI)",forest2$`HR(95%CI).y`),c("P value", forest2$Pvalue.y))
  forest3 <- rbind(rep(NA, 11), forest2)
  forest3$HazardRatio.x<-as.numeric(forest3$HazardRatio.x)
  forest3$lower.x<-as.numeric(forest3$lower.x)
  forest3$upper.x<-as.numeric(forest3$upper.x)
  
  forest3$HazardRatio.y<-as.numeric(forest3$HazardRatio.y)
  forest3$lower.y<-as.numeric(forest3$lower.y)
  forest3$upper.y<-as.numeric(forest3$upper.y)
}

if(T){
  pdf(file=paste0("Forestplot_multivariate.pdf"),onefile = FALSE,
      width = 22,             
      height =10,family="serif") 
  grid.newpage()
  borderWidth <- unit(4, "pt")
  width <- unit(convertX(unit(1, "npc") - borderWidth, unitTo = "npc", valueOnly = TRUE)/2, "npc")
  
  pushViewport(viewport(layout = grid.layout(nrow=1, ncol=3,widths = unit.c(width,borderWidth,width/2))))
  
  pushViewport(viewport(layout.pos.col = 1))
  
  p=ForestPlot(labeltext = row_name1,
               new_page = F,
               graph.pos = 4,
               MLU=forest3[,c("HazardRatio.x", "lower.x", "upper.x")],
               text_cex = c(1.3,1.5,1.4),
               is.summary=c(T,grepl("ref=",row_name1[,1])[2:nrow(row_name1)]))
  print(p)
  upViewport()
  
  pushViewport(viewport(layout.pos.col = 3))
  
  p1=ForestPlot(labeltext = row_name2,
                new_page = F,
                graph.pos = 2,
                MLU=forest3[,c("HazardRatio.y", "lower.y", "upper.y")],
                text_cex = c(1.3,1.5,1.4),
                is.summary=c(T,grepl("ref=",row_name1[,1])[2:nrow(row_name1)]))
  print(p1) 
  dev.off()
}

######################################### radiomics  ################################

rm(list=ls())
getwd()

path_data="E:\\01-data"
path_r="E:\\02-result"
setwd(path_r)
cancer='GBM'  
target.gene="Treg"  
A='OS'  
path_result=paste0(cancer,'_',
                   A,'_',target.gene,
                   "_Radiomics");path_result
path=paste0(path_r,"\\",path_result)
if(!file.exists(path_result)){dir.create(path_result);setwd(path)
}else{setwd(path)}
pathF=paste0(path,"\\code")
if(!file.exists("code")){dir.create("code")}

setwd(path)
file_names=c("1-data","2-ICC"
             ,"3-feature Extraction"
             ,"4-Model Building","5-Evaluation","6-RS-Prognosis analysis")
path_files=c()
for (file_name in file_names){
  path_file=paste0(path,"\\",file_name)
  if(!file.exists(file_name)){dir.create(file_name)}
  path_files=cbind(path_files,path_file)
}


library(pacman)
p_load(irr,stringr,caret,pROC,measures,glmnet,scales,rms,ResourceSelection
       ,ggsci,ggplot2,ggpubr,ComplexHeatmap,circlize
       ,CBCgrps,stats,dplyr,modEvA,data.table,sasLM,broom
       ,survival,survMisc,survminer,forestplot,cmprsk,rmda,MASS
       ,remotes,jskm,ggradar, parallel
       ,limma,PNWColors,MetBrewer
       ,FSelector 
       ,mRMRe,ggsci,scales)

if(T){
  setwd(path_data)
  inputFile_FJMU='01-20240819-FJMU-features-1967.csv'
  inputFile_FJMU_sec='01-20220723-FJMU_features_sec_1967.csv'
  feature_A_all <- read.csv(inputFile_FJMU,header=T,check.names=F,row.names=1);dim(feature_A_all)
  colnames(feature_A_all) <- gsub("-","_",colnames(feature_A_all))
  feature_B_all <- read.csv(inputFile_FJMU_sec, header = T,check.names=F, row.names=1);dim(feature_B_all)
  colnames(feature_A_all) <- gsub("\\.", "-", colnames(feature_B_all))
  colnames(feature_B_all) <- gsub("-","_",colnames(feature_B_all))
  co_rows_all=rownames(feature_B_all)[rownames(feature_B_all) %in% rownames(feature_A_all)];length(co_rows_all)
  all(colnames(feature_A_all) == colnames(feature_B_all))
  setwd(path_files[2])
  if(T){
    co_rows=co_rows_all
    write.csv(co_rows,paste0(cancer,'_',target.gene, '_co_rows.csv'))  
    feature_A <- feature_A_all[co_rows,];dim(feature_A)
    feature_B <- feature_B_all[co_rows,];dim(feature_B)
    all(colnames(feature_A) == colnames(feature_B))
    diff_A_to_B <- setdiff(colnames(feature_A), colnames(feature_B))
    diff_B_to_A <- setdiff(colnames(feature_B), colnames(feature_A))
    print(diff_A_to_B)
    print(diff_B_to_A)
    write.csv(feature_A_all,'feature_first.csv',row.names=T)
    write.csv(feature_B,'feature_sec.csv',row.names=T)
    len <- dim(feature_A)[2];len
    len <- dim(feature_B)[2];len
    high_cutoff=0.75  
    low_cutoff=0.5
    Iccs<- matrix(nrow = 1,ncol=len,dimnames=list('value', colnames(feature_B))) 
    for (j in colnames(feature_A)){
      feature_AB <- cbind(feature_A[,j], feature_B[,j])
      Icc <- icc(feature_AB, model = "twoway", type = "agreement", 
                 unit = "single", r0 = 0, conf.level = 0.95)
      Iccs [1,j] <- Icc$value
    }
    write.csv(Iccs,"Iccs.csv",row.names = T)
  }
  
  char_vector_rownames<-c('Percentage','Number')
  char_vector_colnames<-c(paste0('ICC≥',high_cutoff),
                          paste0(low_cutoff,'≤ICC<',high_cutoff),paste0('ICC<',low_cutoff),'ICC_Mean','ICC_Median')
  ICC_all<-matrix(nrow = 2,ncol=5,dimnames=list(char_vector_rownames, char_vector_colnames)) 
  
  if(T){

    h <- length (which(Iccs >= high_cutoff))
    ICC_all[1,1]<-h/length(Iccs)
    ICC_all[2,1]<-h
    print(paste('≥',high_cutoff,'的特征有：'));print(h/length(Iccs))
    m <- length (which(Iccs >= low_cutoff)) - length(which(Iccs >= high_cutoff)) 
    ICC_all[1,2]<-m/length(Iccs)
    ICC_all[2,2]<-m
    print(paste(low_cutoff,'-',high_cutoff,'的特征有：')); print(m/length(Iccs))
    l <- length (which(Iccs < low_cutoff))
    ICC_all[1,3]<-l/length(Iccs)
    ICC_all[2,3]<-l
    print(paste('<',low_cutoff,'的特征有：')); print(l/length(Iccs))
    ICC_all[1,4]<-mean(Iccs)
    ICC_all[1,5]<-median(Iccs)
    ICC_all[1,]=round(ICC_all[1,],3)
    ICC_all[2,]=round(ICC_all[2,])
    ICC_all
  }
  write.csv(ICC_all,"ICC_all.csv",row.names = T)
  ICC_all
  Index <- which(Iccs >= high_cutoff);Index
  length(Index)
  feature_ICC <- feature_A_all[,Index]  
  dim(feature_ICC)
  setwd(path_files[1])
  write.csv(feature_ICC,"FJMU_features_ICC.csv",row.names = T)
  
}
if(T){
  setwd(path_files[1])
  FJMU_clinic <- read.csv('FJMU_clinic.csv', header=TRUE, check.names=FALSE, row.names=1)
  FJMU_features <- read.csv('FJMU_features_ICC.csv', header=TRUE, check.names=FALSE, row.names=1)
  FJMU_clinic$Treg_cat <- relevel(as.factor(FJMU_clinic$Treg_cat), 'Low');table(FJMU_clinic$Treg_cat)
  target.gene_cat= paste0(target.gene,'_cat');target.gene_cat
  data <- cbind(label=FJMU_clinic[rownames(FJMU_features), target.gene_cat]
                ,FJMU_features
  ) 
  data$label = as.factor(data$label) 
  data$label <- relevel(data$label, ref = "Low")
  table(data$label)
  data1 <- read.csv("train.csv",row.names = 1)
  trainIndex <- rownames(data1)
  trainIndex
  data1 <- read.csv("test.csv",row.names = 1)
  testIndex <- rownames(data1)
  testIndex
  train=data[trainIndex,];dim(train) 
  test=data[testIndex,];dim(test) 
  table(train$label)
  table(test$label)

  value<- preProcess(train[-1],method = c("center", "scale"))
  train_<-predict(value,train[-1])
  train<-cbind(train[1],train_)
  test_<-predict(value,test[-1]) 
  test<-cbind(test[1],test_)
  
}

if(T){
  setwd(path_files[1])
  rc=c("#386CB0","#bd3106","#89a6bb","#f19685","#B5b1d1")
  rt <- train
  rt[1:5,1:5]
  y=rt[,'label'];table(y)
  rt$label=ifelse(rt$label=='Low',0,1);table(rt$label)
  target_indices = which(names(rt)=='label');target_indices
  for (m in which(sapply(rt, class)!="numeric")){
    rt[,m]=as.numeric(rt[,m])
  }
  Data <- mRMR.data(data = data.frame(rt))
  mrmr <-  mRMR.classic("mRMRe.Filter", data = Data, target_indices = 1,
                        feature_count = 20);mrmr
  index=mrmr@filters[[as.character(mrmr@target_indices)]];index
  var_mRMR=names(rt[,c(index)]);var_mRMR
  summary(rt[var_mRMR])
  
  setwd(path_files[3])
  write.csv(var_mRMR,'mRMR_feature.csv')
  rt <- train[var_mRMR]
  colnames(rt)
  x=as.matrix(rt)
  summary(x)
  y=train[,'label'];table(y)
  y=ifelse(y=='Low',0,1)
  y=as.factor(y);table(y)
  ctrl <- rfeControl(functions = rfFuncs,  
                     method = "CV",
                     number=10,
                     repeats = 1,
                     verbose = FALSE)
  metric = ifelse(is.factor(y), "Accuracy", "RMSE");metric
  rfe_n=c(2:9)
  lmProfile <- rfe(x=x, y=y, 
                   sizes = rfe_n,
                   metric = metric,
                   maximize = ifelse(metric %in% c("RMSE", "MAE", "logLoss"), FALSE, TRUE),
                   rfeControl = ctrl)
  lmProfile
  var_RFE<-predictors(lmProfile);var_RFE
  cat("length:", length(var_RFE), "\n")
  length(var_RFE)
  var=var_RFE
  write.csv(var,'select_feature.csv')
  trellis.par.set(caretTheme())
  pdf("Select_features.pdf",height = 3,width = 3)
  plot(lmProfile, type = c( "g","l"),col=rc[2])
  dev.off()
}

if(T){
  setwd(path_files[3])
  fitControl <- trainControl(
    method = "CV",
    number = 10,
    classProbs = TRUE,
    summaryFunction = twoClassSummary,
    selectionFunction = "tolerance"
  )
  
  rt=train[,c('label',var)]
  (formula<-as.formula(paste0('label',"~",paste0(var,collapse = '+'))))
  
  rf_Fit <- train(
    formula,
    data = rt,
    method = "rf",
    trControl = fitControl,
    ntree = 100,          
    maxnodes = 3,        
    nodesize = 5,          
    metric = "ROC",       
    verbose = FALSE
  )

  rt <- train
  probs <- predict(rf_Fit, newdata = rt, type = "prob")[, 2]  
  rf_roc = roc(rt$label, as.numeric(probs), direction = "<")
  rf_auc = round(rf_roc$auc, 3)
  print(paste('FJMU_train_rf:', rf_auc))
  probs

  probs_ <- predict(rf_Fit, newdata = test, type = "prob")[, 2]  
  rf_roc_ = roc(test$label, as.numeric(probs_), direction = "<")
  rf_auc_ = round(rf_roc_$auc, 3)
  setwd(path_files[3])
  print(paste('FJMU_test_rf:', rf_auc_))
  probs_

  if(T){
  Feature_lollipop <- function(data, name, colors, width, height) {
    data$Feature <- rownames(data)
    data <- data[order(data[,1]), ]
    data$Feature <- factor(data$Feature, levels = data$Feature)
    data$Importance <- data[, 1]
    if(length(colors) < nrow(data)){
      colors <- rep(colors, length.out = nrow(data))
    }
    file_name <- paste0(name, "_feature_lollipop_Importance")
    pdf(paste0(file_name, ".pdf"), family = "Times", width = width, height = height)
    
    p <- ggplot(data, aes(x = Importance, y = Feature)) +
      geom_segment(aes(x = 0, xend = Importance, y = Feature, yend = Feature, color = Feature), linewidth = 1) +
      geom_point(aes(color = Feature), size = 6, shape = 21, fill = "white") +
      geom_point(aes(color = Feature), size = 4) +
      geom_text(aes(label = round(Importance, 2)), hjust = -0.3, size = 5) +
      scale_color_manual(values = colors) +
      theme_classic() +
      theme(
        legend.position = "none", 
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1),  
        axis.line = element_line(color = "black"), 
        axis.text.y = element_text(size = 12, face = "bold"),  
        axis.text.x = element_text(size = 12),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold"),
        panel.grid.major = element_blank(),  
        panel.grid.minor = element_blank()
      ) +
      labs(x = "Importance", y = "") +
      xlim(0, max(data$Importance) * 1.1)
    print(p)
    dev.off()
  }
  
}
if(T){
  setwd(path_files[4])
  vimp <- caret::varImp(rf_Fit, scale = FALSE); vimp
  plot(vimp)
  name = target.gene
  rt = vimp[1]
  rt = data.frame(rt)
  rownames(rt) = gsub('original_', '', rownames(rt))
  write.csv(rt, 'feature_importance.csv')
  rt = data.frame(rt)
  colors = rc[2]
  show_col(rc)
  Feature_lollipop(rt, name, colors, width = 10, height = 7)
}

}

if(T){
  setwd(path_files[5])
  target.gene_cat= paste0(target.gene,'_cat');target.gene_cat
  name=paste0(target.gene_cat,'_RS')
  figure.seed = 668
  rc3=c("#386CB0","#bd3106","#89a6bb","#f19685","#B5b1d1")
  if(T){
    ROC_train_test=function(name,color,train_label,train_prob,test_label,test_prob){
      #train
      train_label_prob<-cbind(train_label,train_prob) 
      summary(train_label_prob)
      colnames(train_label_prob)<-c('label','prob')
      rownames(train_label_prob)=rownames(train)
      write.csv(train_label_prob, paste0(name,"_train_labels_probs.csv"))
      
      train_roc<-roc(train_label,train_prob, direction = "<")
      train_auc <- round(train_roc[["auc"]],3)
      train_ci<-round(ci.auc(train_roc),3)
      train_ci_l <- round(train_ci[1],3)
      train_ci_u <- round(train_ci[3],3)
      train_ci<-paste(train_ci_l,train_ci_u,sep = "-") 
      train_roc_result<-coords(train_roc, "best", ret=c("threshold", 'acc',"sens", "spec", "ppv", "npv"))
      names(train_roc_result) <- c("Train_thre", 'Train_acc', "Train_sens", "Train_spec","Train_ppv", "Train_npv")
      train_brierScore <- round(Brier(train_prob, train_label, 0, 1),3)
      train_roc_result<-cbind(name,train_auc,train_ci,round(train_roc_result,3),train_brierScore)
      print(train_roc_result)
      write.csv(train_roc_result,paste0(name,"_train_roc_result.csv")) 
      
      #test
      test_label_prob<-cbind(test_label,test_prob) 
      colnames(test_label_prob)<-c('label','prob')
      rownames(test_label_prob)=rownames(test)
      write.csv(test_label_prob, paste0(name,"_test_labels_probs.csv"))
      
      test_roc<-roc(test_label,test_prob, direction = "<")
      test_auc <- round(test_roc[["auc"]],3)
      test_ci<-round(ci.auc(test_roc),3)
      test_ci_l <- round(test_ci[1],3)
      test_ci_u <- round(test_ci[3],3)
      test_ci<-paste(test_ci_l,test_ci_u,sep = "-") 
      test_roc_result<-coords(test_roc, "best", ret=c('acc',"sens", "spec", "ppv", "npv"))
      colnames(test_roc_result) <- c('Test_acc', "Test_sens", "Test_spec","Test_ppv", "Test_npv")
      test_brierScore <- round(Brier(test_prob, test_label, 0, 1),3)
      test_roc_result<-cbind(name,test_auc,test_ci,round(test_roc_result,3),test_brierScore)
      print(test_roc_result)
      write.csv(test_roc_result,paste0(name,"_test_roc_result.csv")) 
      
      roc_results<-cbind(train_roc_result,test_roc_result)
      write.csv(roc_results,paste0(name,"_roc_result.csv")) 
      arg.list<-list(legacy.axes=as.logical(c("T")),
                     lwd=c(2,3),
                     auc.polygon=as.logical(c("F")),
                     grid=as.logical(c("F")),
                     grid.row=c(4:12),
                     grid.lwd=c(1,2),
                     grid.lty=c(1:6),
                     text.labels.index=c(1,2,3),
                     text.x=c(0.4),  
                     text.y=c(0.2),  
                     text.cex=c(1,1.1,1.2),  
                     abline.lwd=c(1,2,3),
                     abline.col=c('grey','black'),
                     abline.lty=1:6,
                     xlab=c('1-Specificity'),
                     ylab=c('Sensitivity') 
      ) 
      for(i in 1:length(arg.list)){set.seed(figure.seed);assign(names(arg.list[i]),sample(arg.list[[i]],1));figure.seed=figure.seed+1}
      if(!legacy.axes){xlab<-'Specificity';ylab<-'Sensitivity'}
      if(train_ci_l<0.7 | test_ci_l<0.7){text.labels.index<-sample(c(1,2),1)} 
      text.train.labels=c(paste0("AUC: ",sprintf("%.3f",train_auc)),
                          paste0("AUC = ",sprintf("%.3f",train_auc)),
                          paste0("AUC(CI): ",sprintf("%.3f",train_auc),"(",sprintf("%.3f",train_ci_l),"-",sprintf("%.3f",train_ci_u),")"))[text.labels.index]
      text.test.labels=c(paste0("AUC: ",sprintf("%.3f",test_auc)),
                         paste0("AUC = ",sprintf("%.3f",test_auc)),
                         paste0("AUC(CI): ",sprintf("%.3f",test_auc),"(",sprintf("%.3f",test_ci_l),"-",sprintf("%.3f",test_ci_u),")"))[text.labels.index]
      
      #train ROC
      cairo_pdf(paste0(name,"_train_ROC.pdf"), width=4.5, height=4.5,family="serif")
      plot(train_roc, legacy.axes=legacy.axes, col=color[2], lwd=lwd, 
           auc.polygon=auc.polygon,auc.polygon.col=color[2],xlab=xlab,ylab=ylab,
           main="Training ROC Curve")
      if(grid){grid(grid.row,grid.row,lwd = 2,equilogs=TRUE)}
      text(text.x,text.y, labels=text.train.labels,cex=text.cex)
      abline(1,-1,lty=abline.lty,lwd=abline.lwd,col=abline.col)
      dev.off()
      
      #test ROC
      cairo_pdf(paste0(name,"_test_ROC.pdf"), width=4.5, height=4.5,family="serif")
      plot(test_roc, legacy.axes=legacy.axes, col=color[1],lwd=lwd, 
           auc.polygon=auc.polygon,auc.polygon.col=color[1],xlab=xlab,ylab=ylab,
           main="Validation ROC Curve")
      if(grid){grid(grid.row,grid.row,lwd = grid.lwd,lty=grid.lty,equilogs=TRUE)}
      text(text.x,text.y, labels=text.test.labels,cex=text.cex)
      abline(1,-1,lty=abline.lty,lwd=abline.lwd,col=abline.col)
      dev.off()
      
      return(roc_results)
    } 
    
  }
  if(T){
    probs
    rt <- train
    rt$label=gsub('Low',0,rt$label)
    rt$label=gsub('High',1,rt$label)
    table(rt$label)
    roc(rt$label,as.numeric(unlist(probs)))
    
    probs_
    rt_=test
    rt_$label=gsub('Low',0,rt_$label)
    rt_$label=gsub('High',1,rt_$label)
    table(rt_$label)
    roc(rt_$label ,as.numeric(unlist(probs_)))
    library(tdROC)
    setwd(path_files[5])
    ROC_train_vali_result=ROC_train_test(name,rc3[1:2],
                                         as.numeric(rt$label),as.numeric(unlist(probs)),
                                         as.numeric(rt_$label),as.numeric(unlist(probs_)))
    ROC_train_vali_result$Train_thre
  }


  
  if(T){
    setwd(path_files[5])
    rt_train <- read.csv(paste0(name,"_train_labels_probs.csv"),row.names=1)
    (form<-as.formula(paste0("label","~",paste0(names(rt_train)[-1],collapse = '+'))))
    ?decision_curve
    
    dca=decision_curve(form,
                       data = rt_train,family = "binomial",
                       thresholds = seq(0, 1.0, by = .07),
                       confidence.intervals = F,bootstraps = 1000,fitted.risk = F)
    cairo_pdf(file=paste0("DCA_train",".pdf"),  width=5, height=5,family="serif")
    
    plot_decision_curve(dca, col = rc[2],
                        curve.names = "Training DCA")
    
    dev.off()
  }
  
  if(T){
    rt_vali <- read.csv(paste0(name,"_test_labels_probs.csv"),row.names=1)
    rt_train <- read.csv(paste0(name,"_train_labels_probs.csv"),row.names=1)
    (form<-as.formula(paste0("label","~",paste0(names(rt_vali)[-1],collapse = '+'))))
    dca=decision_curve(form,
                       data = rt_vali,family = "binomial",
                       thresholds = seq(0, 1.0, by = .07),
                       confidence.intervals = F,bootstraps = 1000,fitted.risk = F)
    cairo_pdf(file=paste0("DCA_test",".pdf"),  width=5, height=5,family="serif")
    plot_decision_curve(dca,col=rc[1],
                        curve.names = "Validation DCA"
    )
    dev.off()
  }
}

######################################### FJMU RS   ################################

if(T){
  setwd(path_files[1])
  KMdata=read.csv("FJMU_data.csv",row.names = 1)
  mypal = rc
  for(i in colnames(KMdata)){
    if(is.character(KMdata[,i])){KMdata[,i]=as.factor(KMdata[,i])}
  }
  var1 <- names(KMdata)[c(-10,-11)];var1
  yname1="OS.time"
  yname2="OS"
  model2=paste0("Surv(",yname1,",",yname2,")~",var1[1]);model2
  KM=function(data,V,x,A=B,po=c(12,0.27),lo=c(0.82,0.83),break.time.by=12){
    var=V
    for(i in 1:length(var)){
      model2<-paste0("Surv(",yname1,",",yname2,")~",var[i])
      diff <- survdiff(formula(model2),data=data)
      pValue <- 1-pchisq(diff$chisq,df=1)
      pValue <- signif(pValue,4)
      fit <- survfit(formula(model2),data=data)
      P<-ggsurvplot(fit, 
                    data=data, 
                    palette=rc, 
                    legend=lo,
                    legend.labs=levels(data[,colnames(data)==var[i]]), 
                    legend.title=var[i], 
                    conf.int = F,
                    conf.int.style="ribbon",
                    pval=paste0("p value:",ifelse(round(pValue,3)<0.001,"< 0.001",round(pValue,3))), 
                    pval.size=5, 
                    pval.coord=po,
                    break.time.by=12,
                    risk.table = T, 
                    tables.height = 0.35,
                    risk.table.title="",
                    risk.table.col = 'black', 
                    xlab = "Overall Survival(month)", 
                    conf.int.alpha=0.1,
                    cumevents = FALSE,  ncensor.plot = FALSE,
                    ggtheme = theme_classic2()+
                      theme(plot.title = element_text(hjust = 0.5, size = 10,face = 'bold',color = 'black'),
                            axis.title.x = element_text(hjust = 0.5, size = 10,face = 'bold',color = 'black'), 
                            axis.title.y = element_text(hjust = 0.5, size = 10,face = 'bold',color = 'black'), 
                            
                            axis.text = element_text(size = 10, face = 'bold',colour = 'black'),
                            legend.title = element_text(size = 12,face = 'bold',  colour = 'black'),
                            legend.text = element_text(size = 12, face = 'bold', colour = 'black'),
                            legend.background = element_blank(),
                            legend.key = element_blank(),
                            legend.key.size = unit(1,'cm')))
      pdf(file = paste0(var[i],"_KM_",A,".pdf"),onefile = F, width =4.5,             
          height =4,
          family="serif")
      print(P)
      dev.off()
      
    }
  }
  setwd(path_files[6])
  KM(KMdata,var1[1],A = "FJMU",po=c(40,0.5),lo = c(0.8,0.83),break.time.by =40) 
}

if(T){
    A = "FJMU"
    xvname2<-""
    names<-xvname1<-var1
    data=KMdata
    surv<-paste0("Surv(",yname1,",",yname2,")~")
    if(T){
      univarcox<- function(x){
        
        if(x %in% xvname1 ){
          if (length(table(data[,x]))>5){
            characteristics=x
          }
          else{
            data[,colnames(data)==x]<-factor(data[,colnames(data)==x])
            category<-levels(data[,colnames(data)==x])
            characteristics<-c()
            for(i in 2:length(category)){
              characteristics[i-1]<-paste0(x,": ",category[i]," vs. ",category[1])
            }
          }
        }
        surv<-paste0("Surv(",yname1,",",yname2,")~")
        formu<-as.formula(paste0(surv,x))
        unicox<-coxph(formu,data=data)
        unisum<-summary(unicox)
        HR<-round(unisum$coefficients[,2],3)
        Pvalue<-unisum$coefficients[,5]
        lower<-round(unisum$conf.int[,"lower .95"],3)
        upper<-round(unisum$conf.int[,"upper .95"],3)
        CI95<-paste0(round(unisum$conf.int[,c(3,4)],3),collapse = '-') 
        univarcox<-data.frame("names"=x,
                              'Characteristics'=characteristics,
                              'HazardRatio'=HR,
                              'lower'=lower,
                              'upper'=upper,
                              'Pvalue'=ifelse(Pvalue < 0.001, "< 0.001", round(Pvalue,3)))
        return(univarcox)
      }
      
      (variable_names<-c(xvname1))
      univar<-lapply(variable_names,univarcox)
      univartable<-do.call(rbind,lapply(univar,data.frame))
      univartable$`HR(95%CI)`<-paste0(univartable$HazardRatio,'(',univartable$lower,"-",univartable$upper,')')
      univartable2<-dplyr::select(univartable,names,Characteristics,`HR(95%CI)`,Pvalue)
    }
    
    if(T){
      characteristics<-c()
      characteristics2<-c()
      for (x in names) {
        if(x %in% xvname1 ){
          if (length(table(data[,x]))>5){
            characteristics=x
          }
          else{
            data[,colnames(data)==x]<-factor(data[,colnames(data)==x])
            category<-levels(data[,colnames(data)==x])
            characteristics<-c()
            for(i in 2:length(category)){
              characteristics[i-1]<-paste0(x,": ",category[i]," vs. ",category[1])
            }
          }
        }
        characteristics2<-append(characteristics2,characteristics)
      }
    }
    surv<-paste0("Surv(",yname1,",",yname2,")~")
    (form<-as.formula(paste0(surv,paste0(names,collapse = '+'))))
    multicox<-coxph(formula = form,data = data)
    multisum<-summary(multicox)
    muHR<-round(multisum$coefficients[,2],3)
    muPvalue<-multisum$coefficients[,5]
    muCIdown<-round(multisum$conf.int[,3],3)
    muCIup<-round(multisum$conf.int[,4],3)
    muCI<-paste0(muCIdown,'-',muCIup)
    multicox<-data.frame(
      'Characteristics'=characteristics2,
      'HazardRatio'=muHR,
      'lower'=muCIdown,
      'upper'=muCIup,
      'Pvalue'=ifelse(muPvalue < 0.001, "< 0.001", round(muPvalue,3)))
    rownames(multicox)<-NULL
    multicox$`HR(95%CI)`<-paste0(multicox$HazardRatio,'(',multicox$lower,"-",multicox$upper,')')
    multicox2<-dplyr::select(multicox,Characteristics,`HR(95%CI)`,Pvalue)
  }
  if(T){
    uni_multi<-dplyr::full_join(univartable2,multicox2,by="Characteristics")
    uni_multi$characteristics <- as.character(uni_multi$Characteristics)
    uni_multi2<-uni_multi[,2:6]
    table_subtitle <- c(NA,"HR (95% CI)","P value","HR (95% CI)","P value")
    comtable<-rbind(table_subtitle,uni_multi2,stringsAsFactors = F)
    colnames(comtable)<-c("","Univariate analysis","","Multivariate analysis","")
    comtable[is.na(comtable)] <- ""
    str(comtable)
  }
  write.csv(comtable,file=paste0("Uni_and_Multivariate_",A,".csv"), quote = F, row.names = F)
  
  
  if(T){
    forest<-dplyr::full_join(univartable,multicox,by="Characteristics")
    forest[is.na(forest$`HR(95%CI).y`),"HR(95%CI).y"]<- ""
    forest[is.na(forest$HazardRatio.y),"HazardRatio.y"]<- 1
    forest
    forest2<-forest[,2:12]
    for(i in 1:length(xvname1)){
      
      forest2=rbind(forest2[1:min(grep(xvname1[i],forest2[,1]))-1,],
                    c(xvname1[i],rep("",ncol(forest2)-1)),
                    forest2[min(grep(xvname1[i],forest2[,1])):nrow(forest2),])
      
    }
    row_name1 <- cbind(c("Characteristics", forest2$Characteristics),c("Unadj.HR(95%CI)",forest2$`HR(95%CI).x`),c("P value", forest2$Pvalue.x))
    
    tmp=str_split(row_name1[,1],": ",simplify = T)
    tmp[tmp[,2]!="",1]=tmp[tmp[,2]!="",2]
    row_name1[,1]=tmp[,1]
    row_name2 <- cbind(c("Adj.HR(95%CI)",forest2$`HR(95%CI).y`),c("P value", forest2$Pvalue.y))
    forest3 <- rbind(rep(NA, 11), forest2)
    forest3$HazardRatio.x<-as.numeric(forest3$HazardRatio.x)
    forest3$lower.x<-as.numeric(forest3$lower.x)
    forest3$upper.x<-as.numeric(forest3$upper.x)
    
    forest3$HazardRatio.y<-as.numeric(forest3$HazardRatio.y)
    forest3$lower.y<-as.numeric(forest3$lower.y)
    forest3$upper.y<-as.numeric(forest3$upper.y)
  }
  
  if(T){
    ForestPlot=function(labeltext = row_name1,
                        new_page = TRUE,
                        graph.pos = 2,
                        MLU=forest3[,c("SHR.x", "lower.x", "upper.x")],
                        text_cex=c(1.1,1.35,1.2),
                        is.summary=!grepl("vs.",row_name1[,1])){
      forestplot(labeltext = labeltext,  
                 MLU, 
                 is.summary=is.summary,
                 zero=1,  
                 graph.pos = graph.pos,  
                 xlog=T,  
                 boxsize=0.3,  
                 fn.ci_norm = fpDrawCircleCI,
                 ci.vertices = T , 
                 ci.vertices.height = 0.3,
                 col=fpColors(box=rc[2],line='#333649',summary="#8B008B",zero = rc[1]), 
                 ldata.ci=3, 
                 lwd.ci = 2, 
                 lty.ci = 1,
                 grid = structure(c(1), gp =gpar(lty = 2,lwd=3, col = rc[1])), 
                 line.margin=unit(13,"mm"), 
                 lineheight=unit(8,"mm"), 
                 colgap=unit(3,"mm"), 
                 txt_gp=fpTxtGp(ticks=gpar(cex=text_cex[1]),summary=gpar(cex=text_cex[2]),cex=text_cex[3]),
                 fontfamily= "Times New Roman",
                 graphwidth=unit(80,"mm"), 
                 lwd.xaxis = 1,
                 hrzl_lines=list("2"=gpar(lty=1,lwd=2)),
                 new_page = new_page) 
    }
    pdf(file=paste0("Forestplot_multivariate_",A,".pdf"),onefile = FALSE,
        width = 22,             
        height =10,family="serif") 
    grid.newpage()
    borderWidth <- unit(4, "pt")
    width <- unit(convertX(unit(1, "npc") - borderWidth, unitTo = "npc", valueOnly = TRUE)/2, "npc")
    
    pushViewport(viewport(layout = grid.layout(nrow=1, ncol=3,widths = unit.c(width,borderWidth,width/2))))
    
    pushViewport(viewport(layout.pos.col = 1))
    
    p=ForestPlot(labeltext = row_name1,
                 new_page = F,
                 graph.pos = 3,
                 MLU=forest3[,c("HazardRatio.x", "lower.x", "upper.x")],
                 text_cex = c(1.3,1.5,1.4),
                 is.summary=c(T,grepl("ref=",row_name1[,1])[2:nrow(row_name1)]))
    print(p)
    upViewport()
    
    pushViewport(viewport(layout.pos.col = 3))
    
    p1=ForestPlot(labeltext = row_name2,
                  new_page = F,
                  graph.pos = 2,
                  MLU=forest3[,c("HazardRatio.y", "lower.y", "upper.y")],
                  text_cex = c(1.3,1.5,1.4),
                  is.summary=c(T,grepl("ref=",row_name1[,1])[2:nrow(row_name1)]))
    print(p1) 
    dev.off()
  }
  
  ######################################### TCGA RS   ################################
if(T){
  setwd(path_files[1])
  KMdata=read.csv("TCGA_data.csv",row.names = 1)
  for(i in colnames(KMdata)){
  if(is.character(KMdata[,i])){KMdata[,i]=as.factor(KMdata[,i])}
}
  var1 <- names(KMdata)[c(3,6:10)];var1
  setwd(path_files[6])
  yname1="Survival.time"
  yname2="Outcome"
  model2=paste0("Surv(",yname1,",",yname2,")~",var1);model2
  KM(KMdata,var1[1],A = "TCGA",po=c(40,0.5),lo = c(0.8,0.83),break.time.by =40) 
}
if(T){
  A = "TCGA"
  xvname2<-""
  names<-xvname1<-var1
  data=KMdata
  surv<-paste0("Surv(",yname1,",",yname2,")~")
  if(T){
    univarcox<- function(x){
      
      if(x %in% xvname1 ){
        if (length(table(data[,x]))>5){
          characteristics=x
        }
        else{
          data[,colnames(data)==x]<-factor(data[,colnames(data)==x])
          category<-levels(data[,colnames(data)==x])
          characteristics<-c()
          for(i in 2:length(category)){
            characteristics[i-1]<-paste0(x,": ",category[i]," vs. ",category[1])
          }
        }
      }
      surv<-paste0("Surv(",yname1,",",yname2,")~")
      formu<-as.formula(paste0(surv,x))
      unicox<-coxph(formu,data=data)
      unisum<-summary(unicox)
      HR<-round(unisum$coefficients[,2],3)
      Pvalue<-unisum$coefficients[,5]
      lower<-round(unisum$conf.int[,"lower .95"],3)
      upper<-round(unisum$conf.int[,"upper .95"],3)
      CI95<-paste0(round(unisum$conf.int[,c(3,4)],3),collapse = '-') 
      univarcox<-data.frame("names"=x,
                            'Characteristics'=characteristics,
                            'HazardRatio'=HR,
                            'lower'=lower,
                            'upper'=upper,
                            'Pvalue'=ifelse(Pvalue < 0.001, "< 0.001", round(Pvalue,3)))
      return(univarcox)
    }
    
    (variable_names<-c(xvname1))
    univar<-lapply(variable_names,univarcox)
    univartable<-do.call(rbind,lapply(univar,data.frame))
    univartable$`HR(95%CI)`<-paste0(univartable$HazardRatio,'(',univartable$lower,"-",univartable$upper,')')
    univartable2<-dplyr::select(univartable,names,Characteristics,`HR(95%CI)`,Pvalue)
  }
  
  if(T){
    characteristics<-c()
    characteristics2<-c()
    for (x in names) {
      if(x %in% xvname1 ){
        if (length(table(data[,x]))>5){
          characteristics=x
        }
        else{
          data[,colnames(data)==x]<-factor(data[,colnames(data)==x])
          category<-levels(data[,colnames(data)==x])
          characteristics<-c()
          for(i in 2:length(category)){
            characteristics[i-1]<-paste0(x,": ",category[i]," vs. ",category[1])
          }
        }
      }
      characteristics2<-append(characteristics2,characteristics)
    }
  }
  surv<-paste0("Surv(",yname1,",",yname2,")~")
  (form<-as.formula(paste0(surv,paste0(names,collapse = '+'))))
  multicox<-coxph(formula = form,data = data)
  multisum<-summary(multicox)
  muHR<-round(multisum$coefficients[,2],3)
  muPvalue<-multisum$coefficients[,5]
  muCIdown<-round(multisum$conf.int[,3],3)
  muCIup<-round(multisum$conf.int[,4],3)
  muCI<-paste0(muCIdown,'-',muCIup)
  multicox<-data.frame(
    'Characteristics'=characteristics2,
    'HazardRatio'=muHR,
    'lower'=muCIdown,
    'upper'=muCIup,
    'Pvalue'=ifelse(muPvalue < 0.001, "< 0.001", round(muPvalue,3)))
  rownames(multicox)<-NULL
  multicox$`HR(95%CI)`<-paste0(multicox$HazardRatio,'(',multicox$lower,"-",multicox$upper,')')
  multicox2<-dplyr::select(multicox,Characteristics,`HR(95%CI)`,Pvalue)
}
  if(T){
    uni_multi<-dplyr::full_join(univartable2,multicox2,by="Characteristics")
    uni_multi$characteristics <- as.character(uni_multi$Characteristics)
    uni_multi2<-uni_multi[,2:6]
    table_subtitle <- c(NA,"HR (95% CI)","P value","HR (95% CI)","P value")
    comtable<-rbind(table_subtitle,uni_multi2,stringsAsFactors = F)
    colnames(comtable)<-c("","Univariate analysis","","Multivariate analysis","")
    comtable[is.na(comtable)] <- ""
    str(comtable)
  }
  write.csv(comtable,file=paste0("Uni_and_Multivariate_",A,".csv"), quote = F, row.names = F)
  
  if(T){
    forest<-dplyr::full_join(univartable,multicox,by="Characteristics")
    forest[is.na(forest$`HR(95%CI).y`),"HR(95%CI).y"]<- ""
    forest[is.na(forest$HazardRatio.y),"HazardRatio.y"]<- 1
    forest
    forest2<-forest[,2:12]
    for(i in 1:length(xvname1)){
      
      forest2=rbind(forest2[1:min(grep(xvname1[i],forest2[,1]))-1,],
                    c(xvname1[i],rep("",ncol(forest2)-1)),
                    forest2[min(grep(xvname1[i],forest2[,1])):nrow(forest2),])
      
    }
    row_name1 <- cbind(c("Characteristics", forest2$Characteristics),c("Unadj.HR(95%CI)",forest2$`HR(95%CI).x`),c("P value", forest2$Pvalue.x))
    
    tmp=str_split(row_name1[,1],": ",simplify = T)
    tmp[tmp[,2]!="",1]=tmp[tmp[,2]!="",2]
    row_name1[,1]=tmp[,1]
    row_name2 <- cbind(c("Adj.HR(95%CI)",forest2$`HR(95%CI).y`),c("P value", forest2$Pvalue.y))
    forest3 <- rbind(rep(NA, 11), forest2)
    forest3$HazardRatio.x<-as.numeric(forest3$HazardRatio.x)
    forest3$lower.x<-as.numeric(forest3$lower.x)
    forest3$upper.x<-as.numeric(forest3$upper.x)
    
    forest3$HazardRatio.y<-as.numeric(forest3$HazardRatio.y)
    forest3$lower.y<-as.numeric(forest3$lower.y)
    forest3$upper.y<-as.numeric(forest3$upper.y)
  }
  
  if(T){
    pdf(file=paste0("Forestplot_multivariate_",A,".pdf"),onefile = FALSE,
        width = 22,             
        height =10,family="serif") 
    grid.newpage()
    borderWidth <- unit(4, "pt")
    width <- unit(convertX(unit(1, "npc") - borderWidth, unitTo = "npc", valueOnly = TRUE)/2, "npc")
    
    pushViewport(viewport(layout = grid.layout(nrow=1, ncol=3,widths = unit.c(width,borderWidth,width/2))))
    
    pushViewport(viewport(layout.pos.col = 1))
    
    p=ForestPlot(labeltext = row_name1,
                 new_page = F,
                 graph.pos = 3,
                 MLU=forest3[,c("HazardRatio.x", "lower.x", "upper.x")],
                 text_cex = c(1.3,1.5,1.4),
                 is.summary=c(T,grepl("ref=",row_name1[,1])[2:nrow(row_name1)]))
    print(p)
    upViewport()
    
    pushViewport(viewport(layout.pos.col = 3))
    
    p1=ForestPlot(labeltext = row_name2,
                  new_page = F,
                  graph.pos = 2,
                  MLU=forest3[,c("HazardRatio.y", "lower.y", "upper.y")],
                  text_cex = c(1.3,1.5,1.4),
                  is.summary=c(T,grepl("ref=",row_name1[,1])[2:nrow(row_name1)]))
    print(p1) 
    dev.off()
  }

  ######################################### ZJU RS   ################################
  if(T){
    setwd(path_files[1])
    KMdata=read.csv("ZJU_data.csv",row.names = 1)
    for(i in colnames(KMdata)){
      if(is.character(KMdata[,i])){KMdata[,i]=as.factor(KMdata[,i])}
    }
    var1 <- names(KMdata)[-c(9,10)];var1
    yname1="Survival.time"
    yname2="Outcome"
    model2=paste0("Surv(",yname1,",",yname2,")~",var1);model2
    setwd(path_files[6])
    KM(KMdata,var1[1],A = "ZJU",po=c(40,0.5),lo = c(0.8,0.83),break.time.by =40) 

}
if(T){
  A = "ZJU"
  xvname2<-""
  names<-xvname1<-var1
  data=KMdata
  surv<-paste0("Surv(",yname1,",",yname2,")~")
  if(T){
    univarcox<- function(x){
      
      if(x %in% xvname1 ){
        if (length(table(data[,x]))>5){
          characteristics=x
        }
        else{
          data[,colnames(data)==x]<-factor(data[,colnames(data)==x])
          category<-levels(data[,colnames(data)==x])
          characteristics<-c()
          for(i in 2:length(category)){
            characteristics[i-1]<-paste0(x,": ",category[i]," vs. ",category[1])
          }
        }
      }
      surv<-paste0("Surv(",yname1,",",yname2,")~")
      formu<-as.formula(paste0(surv,x))
      unicox<-coxph(formu,data=data)
      unisum<-summary(unicox)
      HR<-round(unisum$coefficients[,2],3)
      Pvalue<-unisum$coefficients[,5]
      lower<-round(unisum$conf.int[,"lower .95"],3)
      upper<-round(unisum$conf.int[,"upper .95"],3)
      CI95<-paste0(round(unisum$conf.int[,c(3,4)],3),collapse = '-') 
      univarcox<-data.frame("names"=x,
                            'Characteristics'=characteristics,
                            'HazardRatio'=HR,
                            'lower'=lower,
                            'upper'=upper,
                            'Pvalue'=ifelse(Pvalue < 0.001, "< 0.001", round(Pvalue,3)))
      return(univarcox)
    }
    
    (variable_names<-c(xvname1))
    univar<-lapply(variable_names,univarcox)
    univartable<-do.call(rbind,lapply(univar,data.frame))
    univartable$`HR(95%CI)`<-paste0(univartable$HazardRatio,'(',univartable$lower,"-",univartable$upper,')')
    univartable2<-dplyr::select(univartable,names,Characteristics,`HR(95%CI)`,Pvalue)
  }
  
  if(T){
    characteristics<-c()
    characteristics2<-c()
    for (x in names) {
      if(x %in% xvname1 ){
        if (length(table(data[,x]))>5){
          characteristics=x
        }
        else{
          data[,colnames(data)==x]<-factor(data[,colnames(data)==x])
          category<-levels(data[,colnames(data)==x])
          characteristics<-c()
          for(i in 2:length(category)){
            characteristics[i-1]<-paste0(x,": ",category[i]," vs. ",category[1])
          }
        }
      }
      characteristics2<-append(characteristics2,characteristics)
    }
  }
  surv<-paste0("Surv(",yname1,",",yname2,")~")
  (form<-as.formula(paste0(surv,paste0(names,collapse = '+'))))
  multicox<-coxph(formula = form,data = data)
  multisum<-summary(multicox)
  muHR<-round(multisum$coefficients[,2],3)
  muPvalue<-multisum$coefficients[,5]
  muCIdown<-round(multisum$conf.int[,3],3)
  muCIup<-round(multisum$conf.int[,4],3)
  muCI<-paste0(muCIdown,'-',muCIup)
  multicox<-data.frame(
    'Characteristics'=characteristics2,
    'HazardRatio'=muHR,
    'lower'=muCIdown,
    'upper'=muCIup,
    'Pvalue'=ifelse(muPvalue < 0.001, "< 0.001", round(muPvalue,3)))
  rownames(multicox)<-NULL
  multicox$`HR(95%CI)`<-paste0(multicox$HazardRatio,'(',multicox$lower,"-",multicox$upper,')')
  multicox2<-dplyr::select(multicox,Characteristics,`HR(95%CI)`,Pvalue)
}
  if(T){
    uni_multi<-dplyr::full_join(univartable2,multicox2,by="Characteristics")
    uni_multi$characteristics <- as.character(uni_multi$Characteristics)
    uni_multi2<-uni_multi[,2:6]
    table_subtitle <- c(NA,"HR (95% CI)","P value","HR (95% CI)","P value")
    comtable<-rbind(table_subtitle,uni_multi2,stringsAsFactors = F)
    colnames(comtable)<-c("","Univariate analysis","","Multivariate analysis","")
    comtable[is.na(comtable)] <- ""
    str(comtable)
  }
  write.csv(comtable,file=paste0("Uni_and_Multivariate_",A,".csv"), quote = F, row.names = F)
  
  if(T){
    forest<-dplyr::full_join(univartable,multicox,by="Characteristics")
    forest[is.na(forest$`HR(95%CI).y`),"HR(95%CI).y"]<- ""
    forest[is.na(forest$HazardRatio.y),"HazardRatio.y"]<- 1
    forest
    forest2<-forest[,2:12]
    for(i in 1:length(xvname1)){
      
      forest2=rbind(forest2[1:min(grep(xvname1[i],forest2[,1]))-1,],
                    c(xvname1[i],rep("",ncol(forest2)-1)),
                    forest2[min(grep(xvname1[i],forest2[,1])):nrow(forest2),])
      
    }
    row_name1 <- cbind(c("Characteristics", forest2$Characteristics),c("Unadj.HR(95%CI)",forest2$`HR(95%CI).x`),c("P value", forest2$Pvalue.x))
    
    tmp=str_split(row_name1[,1],": ",simplify = T)
    tmp[tmp[,2]!="",1]=tmp[tmp[,2]!="",2]
    row_name1[,1]=tmp[,1]
    row_name2 <- cbind(c("Adj.HR(95%CI)",forest2$`HR(95%CI).y`),c("P value", forest2$Pvalue.y))
    forest3 <- rbind(rep(NA, 11), forest2)
    forest3$HazardRatio.x<-as.numeric(forest3$HazardRatio.x)
    forest3$lower.x<-as.numeric(forest3$lower.x)
    forest3$upper.x<-as.numeric(forest3$upper.x)
    
    forest3$HazardRatio.y<-as.numeric(forest3$HazardRatio.y)
    forest3$lower.y<-as.numeric(forest3$lower.y)
    forest3$upper.y<-as.numeric(forest3$upper.y)
  }
  
  if(T){
    pdf(file=paste0("Forestplot_multivariate_",A,".pdf"),onefile = FALSE,
        width = 22,             
        height =10,family="serif") 
    grid.newpage()
    borderWidth <- unit(4, "pt")
    width <- unit(convertX(unit(1, "npc") - borderWidth, unitTo = "npc", valueOnly = TRUE)/2, "npc")
    
    pushViewport(viewport(layout = grid.layout(nrow=1, ncol=3,widths = unit.c(width,borderWidth,width/2))))
    
    pushViewport(viewport(layout.pos.col = 1))
    
    p=ForestPlot(labeltext = row_name1,
                 new_page = F,
                 graph.pos = 3,
                 MLU=forest3[,c("HazardRatio.x", "lower.x", "upper.x")],
                 text_cex = c(1.3,1.5,1.4),
                 is.summary=c(T,grepl("ref=",row_name1[,1])[2:nrow(row_name1)]))
    print(p)
    upViewport()
    
    pushViewport(viewport(layout.pos.col = 3))
    
    p1=ForestPlot(labeltext = row_name2,
                  new_page = F,
                  graph.pos = 2,
                  MLU=forest3[,c("HazardRatio.y", "lower.y", "upper.y")],
                  text_cex = c(1.3,1.5,1.4),
                  is.summary=c(T,grepl("ref=",row_name1[,1])[2:nrow(row_name1)]))
    print(p1) 
    dev.off()
  }


  ###### save R.data ##################
  setwd(pathF)
  save.image(file = paste0(path_result,".RData"))
  