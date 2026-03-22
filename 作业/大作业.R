# 相关性 ---------------------------------------------------------------------
data = read.csv("C:/Users/20688/Desktop/生物统计/database/glucose.csv")
data = data[,-1]  
#去掉数据第一列
#去掉前3列可写为data=data[,-(1:3)]
data[(1:3),(1:3)]
#显示前3行前3列数据
lxy <- function(x,y)
  sum(x*y)-sum(x)*sum(y)/length(x)
#定义离均差积和公式
r = lxy(data[,1],data[,2])/sqrt(lxy(data[,1],data[,1])*lxy(data[,2],data[,2]))
r
#求x1与x2的相关系数
jianyan <- function(r,n)
  r*sqrt((n-2)/(1-r*r))
t = jianyan(r,length(data[,1]))
t
#假设检验t统计量
cor.test(data[,1],data[,2])
cor(data)
#计算数据框中各列之间的相关性
library(psych)
corr.test(data)
#计算相关系数矩阵并进行显著性检验

# 一元线性回归 ----------------------------------------------------------------
fm1 = lm(formula=y~x1,data=data)
plot(y~x1,data=data)#做散点图
abline(fm1)#添加回归线
anova(fm1)#模型方差分析
summary(fm1)#回归系数t检验

fm2 = lm(formula=y~x2,data=data)
plot(y~x2,data=data)#做散点图
abline(fm2)#添加回归线
anova(fm2)#模型方差分析
summary(fm2)#回归系数t检验

fm3 = lm(formula=y~x3,data=data)
plot(y~x3,data=data)#做散点图
abline(fm3)#添加回归线
anova(fm3)#模型方差分析
summary(fm3)#回归系数t检验

fm4 = lm(formula=y~x4,data=data)
plot(y~x4,data=data)#做散点图
abline(fm4)#添加回归线
anova(fm4)#模型方差分析
summary(fm4)#回归系数t检验

# 多元线性回归 ----------------------------------------------------------------
fm_all = lm(y~x1+x2+x3+x4,data=data)
fm_all
anova(fm_all)#模型方差分析
summary(fm_all)#回归系数t检验
# 多元线性回归（详） ----------------------------------------------------------
w <- array(0, dim=4)
b = 0
x1 = data[,1]
x2 = data[,2]
x3 = data[,3]
x4 = data[,4]
y = data[,5]
n=length(x1)
learning_rate = 1e-4
ny <- array(0, dim=c(n))
dw <- array(0, dim=c(4))
db <- 0
while(1){
  for(i in 1:n){
    ny[i] <- b+w[1]*x1[i]+w[2]*x2[i]+w[3]*x3[i]+w[4]*x4[i]
  }
  db <- sum(y-ny)
  dw[1] <- sum(x1*(y-ny),na.rm = TRUE)
  dw[2] <- sum(x2*(y-ny),na.rm = TRUE)
  dw[3] <- sum(x3*(y-ny),na.rm = TRUE)
  dw[4] <- sum(x4*(y-ny),na.rm = TRUE)
  w <- w+learning_rate*dw
  b <- b+learning_rate*db
  L_2 <- sqrt(sum(dw^2)+db^2)
  if(is.na(L_2)){
    print("L_2 is NA!")
    break
  }else{
    if(L_2<=1e-6){break}
  }
}
w
b
# 最优模型 --------------------------------------------------------------------
library(leaps)
varsel=regsubsets(y~x1+x2+x3+x4,data=data) 
result=summary(varsel)
data.frame(result$outmat,RSS=result$rss,R2=result$rsq) 
data.frame(result$outmat,
           adjR2=result$adjr2,Cp=result$cp,
           BIC=result$bic)
# 向前引入法变量选择结果
fm=lm(y~x1+x2+x3+x4, data=data) 
fm.step=step(fm,direction="forward") 
#向后剔除法变量选择结果
fm.step=step(fm,direction="backward") 
#逐步筛选法变量选择结果
fm.step=step(fm,direction="both")

# 逻辑回归 --------------------------------------------------------------------
data_2 = read.csv("C:/Users/20688/Desktop/生物统计/database/heart.csv")
glm1 <- glm(heart ~ male + age + education + currentSmoker +diabetes + BMI + heartRate + glucose,
            family = binomial, 
            data = data_2)
summary(glm1)
glm1.step = step(glm1,direction = "both")
glm2 <- step(glm1, trace = FALSE)
summary(glm2)
drop1(glm2)
anova(glm1, glm2, test = "Chisq")
anova(glm1, glm2, test = "LRT")
AIC(glm1, glm2)
coef(glm1)  
exp(coef(glm2))
confint(glm2)
exp(confint(glm2))
# 模型结果的汇总输出
library(epiDisplay)
logistic.display(glm2)
# 逻辑回归（详） -----------------------------------------------------------------
zbt = 0
n = length(data_2[1,])-1
y <- data_2[,n+1]
beita <- array(0, dim=n)
xun = 0.8*length(data_2[,1])
z <- array(1, dim=xun)
dbeita <- array(0, dim=n)
dzbt = 0
learning_rate_2 = 1e-5
while(1){
  for(i in 1:xun) {
    z[i] <- zbt + sum(beita * data_2[i, (1:n)],na.rm = TRUE)
    dzbt = dzbt + 1/(1+exp(-z[i])) - y[i]
  }
  for(j in 1:n){
    for(i in 1:xun){
      dbeita[j] = dbeita[j] + (1/(1+exp(-z[i]))-y[i])*data_2[i,j]
    }
  }
  beita = beita - learning_rate_2 * dbeita
  zbt = zbt - learning_rate_2 * dzbt
  print(dbeita)
  print(dzbt)
  fan = sqrt(sum(dbeita^2)+dzbt^2)
  if(is.na(fan)){
    print("fan is NA!")
    break
  }else{
    if(fan<=1e-6){break}
  }
}
beita
zbt
# 聚类 ----------------------------------------------------------------------
data_2.scaled <- scale(data_2)

d.eu <- dist(data_2.scaled, method = "euclidean") 
hc1_av <- hclust(d.eu, method = "average") 
plot(hc1_av, hang = - 1) 
hc1_min <- hclust(d.eu, method = "single") 
plot(hc1_min, hang = - 1) 
hc1_max <- hclust(d.eu, method = "complete") 
plot(hc1_max, hang = - 1) 

d.ma <- dist(data_2.scaled, method = "manhattan")
hc2_av <- hclust(d.ma, method = "average")
plot(hc2_av, hang = - 1)
hc2_min <- hclust(d.ma, method = "single") 
plot(hc2_min, hang = - 1) 
hc2_max <- hclust(d.ma, method = "complete") 
plot(hc2_max, hang = - 1)

library(proxy)
d.ch <- dist(data_2.scaled, method = "chebyshev")
hc3_av <- hclust(d.ch, method = "average")
plot(hc3_av, hang = - 1)
hc3_min <- hclust(d.ch, method = "single") 
plot(hc3_min, hang = - 1) 
hc3_max <- hclust(d.ch, method = "complete") 
plot(hc3_max, hang = - 1)

AIC(hc1_av,hc1_max,hc1_min,hc2_av,hc2_max,hc2_min,hc3_av,hc3_max,hc3_min)

