
################################################
rm(list=ls())
library(survminer)
library(survival)
library(survcomp)
library(prodlim)
library(ggplot2)
library(RColorBrewer)
library(MetBrewer)
library(coxphf)
setwd('E:/work/250324_sleep/21_risk_score_survival/')
load('E:/work/250324_sleep/20_machine_learning/data/RS_train_test_all.rda')
data<-cbind(RS_train$OS.time,RS_train$OS,RS_train$`Lasso + RSF`)
colnames(data)<-c("times","status","risk_score")
data<-as.data.frame(data)
data$risk_score<-as.numeric(as.character(data$risk_score))
data$times<-data$times/30


sur.cut <- surv_cutpoint(data,time="times",event="status",variables="risk_score",minprop=0.5)
summary(sur.cut)
# cutpoint statistic
#risk_score 8.774723   31.8939
sur.cat <- surv_categorize(sur.cut)
head(sur.cat)
sur.cat <- as.data.frame(sur.cat)
sur.cat$risk_score <- factor(sur.cat$risk_score, levels = c('low', 'high'))
fit1 <- survfit(Surv(times, status) ~risk_score, data = sur.cat)  
Bcox<-coxph(Surv(times, status)~risk_score, data = sur.cat)
cox.zph(Bcox)      # 各变量及全局 P 值；P>0.05 支持 PH
plot(cox.zph(Bcox)) # 看 Schoenfeld 残差是否随时间漂移
table(sur.cat$risk_score, sur.cat$status)
prop.table(table(sur.cat$risk_score, sur.cat$status), 1) 
summcph<-summary(Bcox)
summcph
summcph$sctest[3]

fit_firth <- coxphf(Surv(times, status) ~ risk_score,
                    data    = sur.cat,
                    pl      = TRUE,    # TRUE = profile penalized likelihood CI（默认）
                    maxit   = 50)      # 不收敛时调大
summary(fit_firth)

surv_obj <- Surv(time=sur.cat$times, event=sur.cat$status)
fit <- survfit(surv_obj ~ risk_score, data=sur.cat)
MaleMod <- coxph(surv_obj ~ risk_score, data = sur.cat)
summary(MaleMod)
library(draw)
pv <- surv_pvalue(fit, data = sur.cat)
pv
fmt_p <- function(p, digits = 3) {
  if (is.na(p))        return("p = NA")
  if (p < 2.2e-16)     return("p < 2.2e-16")   # 双精度下限
  if (p < 0.001)       return(sprintf("p = %.2e", p))
  sprintf("p = %.*f", digits, p)
}
p <- ggsurvplot(fit,
                data = sur.cat,
                conf.int = TRUE, pval = fmt_p(pv$pval),
                surv.median.line = "hv",
                risk.table = TRUE,
                risk.table.col = "strata",
                xlab = "Follow up time(month)",
                legend = c(0.8, 0.3),
                legend.title = "Kaplan-Meier",
                break.x.by = 10, break.y.by = 0.1,
                palette = c("#63B2EE", "#F8CB7F"),
                ggtheme = theme_bw() +
                  theme(panel.grid.major = element_blank(),
                        panel.grid.minor = element_blank()))
p$plot <- p$plot +
  annotate("text",
           x = Inf, y = Inf,
           label = "HR= 355.3 CI:114.3-1104",
           hjust = 2, vjust = 10,   # 离右上角留点边距
           size = 5,                    # ≈14pt，按需调
           colour = "black")

p
drawExport("E:/work/250324_sleep/21_risk_score_survival/result/survival/trainKM lasso_RSF.pdf",height = 10,width = 10)



#mypalette<-brewer.pal(8,"Dark2")[c(5,6)]
#mypalette<-met.brewer("VanGogh2")[c(1,5)]
mypalette<-c("#63B2EE", "#F8CB7F")
p1<-ggsurvplot(fit1,legend.title="Group",
               main="Overall survival",
               legend.labs=c("Low","High"),
               pval=F, conf.int = T,#
               risk.table =T, # Add risk table
               #risk.table.col = "strata", # Change risk table color by groups
               linetype = "strata", # Change line type by groups
               palette = c("#63B2EE", "#F8CB7F"),
               surv.median.line = "hv", # Specify median survival
               ggtheme=theme_survminer(base_size=13,base_family="serif",
                                       font.main=c(15, "bold","black"),
                                       font.submain= c(14, "bold", "black"),
                                       font.caption = c(14, "bold", "black"),
                                       font.x=c(15, "bold", "black"),font.legend = c(14,"bold"),
                                       font.y=c(15, "bold", "black"),
                                       font.tickslab=c(14, "bold")))

p2<-p1+labs(x="Month")
p3<-p2$plot+ # ggtitle("Kaplan-Meier Curve based on risk score grouping in train set")+
  theme(plot.title=element_text(size=15,family="serif",color="black",face="bold",hjust=0.5 ))
p4<-p3+annotate("text", x=23.5, y=0.2, label="P<2.00e-16 ",color="black",cex=5) +  #计算得到p值为0，改为P-value<2.20e-16
  annotate("text", x=23.5, y=0.3, label="HR(high risk score)=124.3",color="black",cex=5)
p5<-p2$table+theme(legend.position="none")
p6<-ggarrange(p4,p5,heights=c(5,1.8),ncol=1,nrow=2, align = "v")
p6
sleep_train_rs<-p6
save(sleep_train_rs,file="result/survival/sleep_train_rs.rda")
ggsave("result/survival/sleep_train_rs.pdf",width=6,height=6)

#################################cox
load("e:/work/250324_sleep/20_machine_learning/data/RS_train_test.rda")
phenoTest$OS_days <- as.numeric(phenoTest$OS_days)
is_same <- identical(RS_test$OS.time, phenoTest$OS_days)
data <- cbind(RS_test$OS.time,RS_test$OS,RS_test$`Lasso + Enet[α=0]`)
colnames(data)<-c("times","status","risk_score")
data <- cbind(data,phenoTest)
data$times <- data$times/30
colnames(data)[colnames(data) == "Age..5.year.range..e.g...35.31.35...40.36.40...45.41.45..etc.."] <- "age"
multi_cox <- coxph(Surv(times, status) ~ risk_score + age + Size.mm + pT + LN + NHG + ER + PR + HER2 + NCN.PAM50, data = data)
summary(multi_cox)
survminer::ggforest(model = multi_cox, 
                    data =as.data.frame(data), 
                    cpositions= c(0.01, 0.15, 0.35),
                    refLabel= "Reference", 
                    fontsize= 1, 
                    noDigits= 2, 
                    main = "Hazard Ratio")

model_summary <- summary(multi_cox)
result_table <- data.frame(
  Variable = rownames(model_summary$conf.int),
  HR       = round(model_summary$conf.int[, "exp(coef)"], 3),
  HR.95L = round(model_summary$conf.int[, "lower .95"], 3),
  HR.95H = round(model_summary$conf.int[, "upper .95"], 3),
  pvalue  = model_summary$coefficients[, "Pr(>|z|)"]
)
# 提取结果
rt <- result_table
gene <- rownames(rt)
hr <- as.numeric(rt$HR)
hrLow <- as.numeric(rt$HR.95L)
hrHigh <- as.numeric(rt$HR.95H)
pvalue <- as.numeric(rt$pvalue)
Hazard.ratio <- sprintf("%.3f (%.3f-%.3f)", hr, hrLow, hrHigh)
pVal <- ifelse(
  pvalue < 0.001,
"<0.001",
  sprintf("%.3f", pvalue)
)

# 根据基因数量自动设置图片高度
n <- nrow(rt)
plot_height <- max(5, n * 0.30)

# 输出 PDF
pdf(
  file = "E:/work/250324_sleep/21_risk_score_survival/result/survival/multicox_test.pdf",
  width = 7.5,
  height = plot_height
)

nRow <- n + 1
ylim <- c(1, nRow)

layout(
  matrix(c(1, 2), ncol = 2),
  widths = c(3.4, 2.2)
)

# ----------------------------
# 左侧文字信息
# ----------------------------
par(mar = c(4, 1, 2, 0))
plot(
1,
  xlim = c(0, 4),
  ylim = ylim,
  type = "n",
  axes = FALSE,
  xlab = "",
  ylab = ""
)

text.cex <- 0.78

# 表头
text(
0,
  n + 1,
"Gene",
  adj = 0,
  cex = 0.85,
  font = 2
)

text(
2.0,
  n + 1,
"P value",
  adj = 1,
  cex = 0.85,
  font = 2
)

text(
4,
  n + 1,
"HR (95% CI)",
  adj = 1,
  cex = 0.85,
  font = 2
)

# 数据内容
text(
0,
  n:1,
  gene,
  adj = 0,
  cex = text.cex
)

text(
2.0,
  n:1,
  pVal,
  adj = 1,
  cex = text.cex
)

text(
4,
  n:1,
  Hazard.ratio,
  adj = 1,
  cex = text.cex
)

# 表头分隔线
segments(
  x0 = 0,
  y0 = n + 0.55,
  x1 = 4,
  y1 = n + 0.55,
  col = "grey75"
)
par(
  mar = c(4, 0, 2, 1.5),
  mgp = c(2.2, 0.6, 0)
)

x_min <- min(hrLow) * 0.90
x_max <- max(hrHigh) * 1.08

plot(
  hr,
  n:1,
  xlim = c(x_min, x_max),
  ylim = ylim,
  type = "n",
  axes = FALSE,
  xlab = "Hazard ratio",
  ylab = "",
  xaxs = "i"
)

# HR = 1 参考线
abline(
  v = 1,
  col = "grey35",
  lty = 2,
  lwd = 1.5
)

# 置信区间
segments(
  hrLow,
  n:1,
  hrHigh,
  n:1,
  col = "#355C7D",
  lwd = 2.5
)
boxcolor <- ifelse(
  hr > 1,
"#D1495B",
"#2878B5"
)
points(
  hr,
  n:1,
  pch = 15,
  col = boxcolor,
  cex = 1.25
)
axis(
  side = 1,
  cex.axis = 0.8
)
box(
  bty = "l",
  col = "grey40"
)
dev.off()
openxlsx::write.xlsx(result_table, 
           file = "E:/work/250324_sleep/21_risk_score_survival/result/survival/Multivariate_Cox_test.xlsx", # 设置保存的文件名
            colNames = TRUE, rowNames = FALSE)                       # 不导出行号
############################################################train cox
load("e:/work/250324_sleep/20_machine_learning/data/RS_train_test.rda")
load("e:/work/250324_sleep/1_data_prepare/data/train.rda")
data <- cbind(RS_train$OS.time,RS_train$OS,RS_train$`StepCox[backward] + RSF`)
colnames(data)<-c("times","status","risk_score")
data <- cbind(data,phenoTrain)
data$times <- data$times/30
colnames(data)[colnames(data) == "Age..5.year.range..e.g...35.31.35...40.36.40...45.41.45..etc.."] <- "age"
multi_cox <- coxph(Surv(times, status) ~ risk_score + age + Size.mm + pT + LN + NHG + ER + PR + HER2 + NCN.PAM50, data = data)
summary(multi_cox)
survminer::ggforest(model = multi_cox, 
                    data =as.data.frame(data), 
                    cpositions= c(0.01, 0.15, 0.35),
                    refLabel= "Reference", 
                    fontsize= 1, 
                    noDigits= 2, 
                    main = "Hazard Ratio")

model_summary <- summary(multi_cox)
result_table <- data.frame(
  Variable = rownames(model_summary$conf.int),
  HR       = round(model_summary$conf.int[, "exp(coef)"], 3),
  HR.95L = round(model_summary$conf.int[, "lower .95"], 3),
  HR.95H = round(model_summary$conf.int[, "upper .95"], 3),
  pvalue  = model_summary$coefficients[, "Pr(>|z|)"]
)
# 提取结果
rt <- result_table
gene <- rownames(rt)
hr <- as.numeric(rt$HR)
hrLow <- as.numeric(rt$HR.95L)
hrHigh <- as.numeric(rt$HR.95H)
pvalue <- as.numeric(rt$pvalue)
Hazard.ratio <- sprintf("%.3f (%.3f-%.3f)", hr, hrLow, hrHigh)
pVal <- ifelse(
  pvalue < 0.001,
"<0.001",
  sprintf("%.3f", pvalue)
)

# 根据基因数量自动设置图片高度
n <- nrow(rt)
plot_height <- max(5, n * 0.30)

# 输出 PDF
pdf(
  file = "E:/work/250324_sleep/21_risk_score_survival/result/survival/multicox.pdf",
  width = 7.5,
  height = plot_height
)

nRow <- n + 1
ylim <- c(1, nRow)

layout(
  matrix(c(1, 2), ncol = 2),
  widths = c(3.4, 2.2)
)

# ----------------------------
# 左侧文字信息
# ----------------------------
par(mar = c(4, 1, 2, 0))
plot(
1,
  xlim = c(0, 4),
  ylim = ylim,
  type = "n",
  axes = FALSE,
  xlab = "",
  ylab = ""
)

text.cex <- 0.78

# 表头
text(
0,
  n + 1,
"Gene",
  adj = 0,
  cex = 0.85,
  font = 2
)

text(
2.0,
  n + 1,
"P value",
  adj = 1,
  cex = 0.85,
  font = 2
)

text(
4,
  n + 1,
"HR (95% CI)",
  adj = 1,
  cex = 0.85,
  font = 2
)

# 数据内容
text(
0,
  n:1,
  gene,
  adj = 0,
  cex = text.cex
)

text(
2.0,
  n:1,
  pVal,
  adj = 1,
  cex = text.cex
)

text(
4,
  n:1,
  Hazard.ratio,
  adj = 1,
  cex = text.cex
)

# 表头分隔线
segments(
  x0 = 0,
  y0 = n + 0.55,
  x1 = 4,
  y1 = n + 0.55,
  col = "grey75"
)
par(
  mar = c(4, 0, 2, 1.5),
  mgp = c(2.2, 0.6, 0)
)

x_min <- min(hrLow) * 0.90
x_max <- max(hrHigh) * 1.08

plot(
  hr,
  n:1,
  xlim = c(x_min, x_max),
  ylim = ylim,
  type = "n",
  axes = FALSE,
  xlab = "Hazard ratio",
  ylab = "",
  xaxs = "i"
)

# HR = 1 参考线
abline(
  v = 1,
  col = "grey35",
  lty = 2,
  lwd = 1.5
)

# 置信区间
segments(
  hrLow,
  n:1,
  hrHigh,
  n:1,
  col = "#355C7D",
  lwd = 2.5
)
boxcolor <- ifelse(
  hr > 1,
"#D1495B",
"#2878B5"
)
points(
  hr,
  n:1,
  pch = 15,
  col = boxcolor,
  cex = 1.25
)
axis(
  side = 1,
  cex.axis = 0.8
)
box(
  bty = "l",
  col = "grey40"
)
dev.off()
openxlsx::write.xlsx(result_table, 
           file = "E:/work/250324_sleep/21_risk_score_survival/result/survival/Multivariate_Cox_train.xlsx", # 设置保存的文件名
            colNames = TRUE, rowNames = FALSE)  
