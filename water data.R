rm(list=ls())
set.seed(1990)
library(MASS)
p=4                                      #No of explanatory variables
I=diag(p)
setwd("E:/PHD/Real data")      #To change working directory
data=read.csv("water.data.csv",header=TRUE)
data=data[1:25,]
x1=data$EC
x2=data$HCO3
x3=data$HARD
x4=data$PH
n<- length(x1) #Sample size
x<-cbind(x1,x2,x3,x4)
x=scale(x,center = TRUE,scale = TRUE)   #Scaling x,,, standardizing x and y
y=data$TDS
y=(y-mean(y))/sd(y)
y[3]=y[3]+5
y[8]=y[8]-5
y[16]=y[16]+10
y[21]=y[21]-3
y[25]=y[25]+3

#y=scale(x,center = TRUE,scale = TRUE)
eigen(cor(x))
ev=eigen(cor(x))$values
vec=eigen(cor(x))$vectors
which.max(ev)
CN=max(ev)/min(ev)        #Computing condition number
CI=sqrt(max(ev)/min(ev))
beta=vec[,which.max(ev)]
C=t(x)%*%(x)
D=eigen(C)$vectors
Z=x%*%D
lam=t(Z)%*%Z
lam=round(lam,4)
lamda=diag(lam)
alpha=t(D)%*%beta
betahat=solve(t(x)%*%x)%*%t(x)%*%y
yhat=x%*%betahat
sigmahat=(sum((y-yhat)^2))/(n-p)
alphahat=solve(lam)%*%t(Z)%*%y
#Estimation of ridge parameter
#OLS estimator
alphahat.ols=alphahat
alphahat.ols=c(alphahat.ols)
#Ridge Regression estimator of HKB method (1975)
HKB=(p*sigmahat)/(sum(alphahat^2))
K1=HKB
T1=solve(lam+I*K1)%*%lam
alphahat.RR=T1%*%alphahat.ols
alphahat.RR = c(alphahat.RR)
# M-estimator denoted by alphahat.m of Huber 1981
r.fit=rlm(y~x-1,psi=psi.huber,k=1.345,maxit = 1000)
alphahat.m=as.vector(r.fit$coefficients)
alphahat.m=c(alphahat.m)
a.huber=r.fit$k

# To obtain A2
e=r.fit$residuals
s=r.fit$s
u=e/s
w.psi=psi.huber(u)
u.psi=u*w.psi
deriv.psi=psi.huber(u,deriv = 1)
num.a2=((s^2)*sum(u.psi^2))/(n-p)
denum.a2=(sum(deriv.psi)/n)^2
A2=num.a2/denum.a2
# Silvapulle (1991) Proposed M-estimator of HKB(1975) & LW(1976)

  MHKB=(p*A2)/(sum(alphahat.m^2))
  K2=MHKB
  T2=solve(lam+I*K2)%*%lam
  alphahat.MHKB=T2%*%alphahat.m
  alphahat.MHKB=c(alphahat.MHKB)
  
  MLW=(p*A2)/(sum(ev*(alphahat.m^2)))
  K3=MLW
  T3=solve(lam+I*K3)%*%lam
  alphahat.MLW=T3%*%alphahat.m
  alphahat.MLW=c(alphahat.MLW)
  
  #Abdul Majid (2021)
  
  MAJ1=sum(A2/(alphahat.m^2))/p
  K4=MAJ1
  T4=solve(lam+I*K4)%*%lam
  alphahat.MKAM=T4%*%alphahat.m
  alphahat.MKAM=c(alphahat.MKAM)
  
  MAJ2=A2/(prod(alphahat.m^2))^(1/p)
  K5=MAJ2
  T5=solve(lam+I*K5)%*%lam
  alphahat.MKGM=T5%*%alphahat.m
  alphahat.MKGM=c(alphahat.MKGM)
  
  MHK=A2/(alphahat.m^2)
  MAJ3=max(MHK)
  K6=MAJ3
  T6=solve(lam+I*K6)%*%lam
  alphahat.MAM1=T6%*%alphahat.m
  alphahat.MAM1=c(alphahat.MAM1)
  
  MAJ4=p*sum(MHK)
  K7=MAJ4
  T7=solve(lam+I*K7)%*%lam
  alphahat.MAM2=T7%*%alphahat.m
  alphahat.MAM2=c(alphahat.MAM2)
  
  MAM3=diag(MHK)
  K8=matrix(0,p,p)
  diag(K8)=MHK
  T8=solve(lam+I*K8)%*%lam
  alphahat.MAM3=T8%*%alphahat.m
  alphahat.MAM3=c(alphahat.MAM3)
   #Qasim 2021 
  QM=max(ev*A2/alphahat.m^2)
  K9=QM
  T9=solve(lam+I*K9)%*%lam
  alphahat.MTH=T9%*%alphahat.m
  alphahat.MTH=c(alphahat.MTH)      
  
  # Naz et al., 2025
  KB23.1=(A2/alphahat.m^2)+(1/ev)
  NM=(prod(KB23.1))^(1/p)
  K10=NM
  T10=solve(lam+I*K10)%*%lam
  alphahat.MHSL=T10%*%alphahat.m
  alphahat.MHSL=c(alphahat.MHSL)      
  
 
  # Zubair adenomon 2021 
  
  ZAM=min(A2/((2*alphahat.m^2)+(A2/ev)))
  K12=ZAM
  T12=solve(lam+I*K12)%*%lam
  alphahat.MHMO=T12%*%alphahat.m
  alphahat.MHMO=c(alphahat.MHMO)            
  
   #(Dar et al., 2023
  
 DM=(p^0.5)*A2*sqrt(max(ev)/min(ev))
  K13=DM
  T13=solve(lam+I*K13)%*%lam
  alphahat.MVB=T13%*%alphahat.m
  alphahat.MVB=c(alphahat.MVB)
  
    #Suhail Quantile  2020
  
  SCAM=quantile((A2/(alphahat.m^2)),probs = 0.75)
  K14=SCAM
  T14=solve(lam+I*K14)%*%lam
  alphahat.MKS=T14%*%alphahat.m
  alphahat.MKS=c(alphahat.MKS)
  
  #...................Proposed estimator by Muhammad khan
  # Note KKS4,KKS5,KKS6 not included in this paper only KKS1,KKS2,KKS3 are include
  W= sd(ev)/sum(abs(alphahat.m))      #Khalaf mansson and shukur 2013
  PMHK=(A2/(alphahat.m^2))*W
  KKS4=median(PMHK)
  K15=KKS4
  T15=solve(lam+I*K15)%*%lam
  alphahat.MUS1=T15%*%alphahat.m
  alphahat.MUS1=c(alphahat.MUS1)
  
  KKS5=sum(PMHK)
  K16=KKS5
  T16=solve(lam+I*K16)%*%lam
  alphahat.MUS2=T16%*%alphahat.m
  alphahat.MUS2=c(alphahat.MUS2)
  
 KKS6=min(PMHK)
  #K17=matrix(0,p,p)
  #diag(K17)=PMHK
  K17=KKS6
  T17=solve(lam+I*K17)%*%lam
  alphahat.MUS3=T17%*%alphahat.m
  alphahat.MUS3=c(alphahat.MUS3)
  
  ###############Proposed Estimators by Muhammad khan###############
DSM1=(p^0.7)*A2*sqrt(max(ev)-min(ev))
KKS1=(DSM1)*p
KKS2=(DSM1)*p^2
KKS3=(DSM1)*p^3
  
  K18=KKS1
  T18=solve(lam+I*K18)%*%lam
  alphahat.MUS4=T18%*%alphahat.m
  alphahat.MUS4=c(alphahat.MUS4)
  
  K19=KKS2
  T19=solve(lam+I*K19)%*%lam
  alphahat.MUS5=T19%*%alphahat.m
  alphahat.MUS5=c(alphahat.MUS5)
  
  K20=KKS3
  T20=solve(lam+I*K20)%*%lam
  alphahat.MUS6=T20%*%alphahat.m
  alphahat.MUS6=c(alphahat.MUS6)
  
############################################################################################################

comb.coeff=rbind(alphahat.ols,alphahat.RR,alphahat.m,alphahat.MHKB,alphahat.MLW,alphahat.MKAM,alphahat.MKGM,alphahat.MAM1,
                 alphahat.MAM2,alphahat.MAM3,alphahat.MTH,alphahat.MHSL,alphahat.MHMO,alphahat.MVB,alphahat.MKS,
                 alphahat.MUS1,alphahat.MUS2,alphahat.MUS3,alphahat.MUS4,alphahat.MUS5,alphahat.MUS6)
comb.coeff=round(comb.coeff,6)


write.csv(comb.coeff,file ="E:/Coeff.water data.csv")

cor.x=round(cor(x),5)
cor.y=round(cor(x,y),5)
cor.xy=cbind(cor.x,cor.y)
write.csv(cor.xy,file = "E:/Corr.water.csv")
CN
CI
ev
#Prediction Summ of Square 

x0=c(120,118,2510,3222)

yhat.OLS=c(x0%*%alphahat.ols)
yhat.RR=c(x0%*%alphahat.RR)
yhat.HUB.M=c(x0%*%alphahat.m)
yhat.MHKB=c(x0%*%alphahat.MHKB)
yhat.MLW=c(x0%*%alphahat.MLW)
yhat.MKAM=c(x0%*%alphahat.MKAM)
yhat.MKGM=c(x0%*%alphahat.MKGM)
yhat.MAM1=c(x0%*%alphahat.MAM1)
yhat.MAM2=c(x0%*%alphahat.MAM2)
yhat.MAM3=c(x0%*%alphahat.MAM3)
yhat.MTH=c(x0%*%alphahat.MTH)
yhat.MHSL=c(x0%*%alphahat.MHSL)
#yhat.MSC=c(x0%*%alphahat.MSC)
yhat.MHMO=c(x0%*%alphahat.MHMO)
yhat.MVB=c(x0%*%alphahat.MVB)
yhat.MKS=c(x0%*%alphahat.MKS)

yhat.MUS1=c(x0%*%alphahat.MUS1)
yhat.MUS2=c(x0%*%alphahat.MUS2)
yhat.MUS3=c(x0%*%alphahat.MUS3)
yhat.MUS4=c(x0%*%alphahat.MUS4)
yhat.MUS5=c(x0%*%alphahat.MUS5)
yhat.MUS6=c(x0%*%alphahat.MUS6)

yhat.vector=c(yhat.OLS,yhat.RR,yhat.HUB.M,yhat.MHKB,yhat.MLW,yhat.MKAM,yhat.MKGM,yhat.MAM1,
           yhat.MAM2,yhat.MAM3,yhat.MTH,yhat.MHSL,yhat.MHMO,yhat.MVB,yhat.MKS,yhat.MUS1,yhat.MUS2,yhat.MUS3,yhat.MUS4,yhat.MUS5,yhat.MUS6)
yhat.vector=as.vector(yhat.vector)

PSS1=sum((y-yhat.OLS)^2)
PSS2=sum((y-yhat.RR)^2)

PSS3=sum((y-yhat.HUB.M)^2)
PSS4=sum((y-yhat.MHKB)^2)
PSS5=sum((y-yhat.MLW)^2)

PSS6=sum((y-yhat.MKAM)^2)
PSS7=sum((y-yhat.MKGM)^2)
PSS8=sum((y-yhat.MAM1)^2)
PSS9=sum((y-yhat.MAM2)^2)
PSS10=sum((y-yhat.MAM3)^2)
PSS11=sum((y-yhat.MTH)^2)
PSS12=sum((y-yhat.MHSL)^2)
#PSS13=sum((y-yhat.MSC)^2)
PSS14=sum((y-yhat.MHMO)^2)
PSS15=sum((y-yhat.MVB)^2)
PSS16=sum((y-yhat.MKS)^2)
PSS17=sum((y-yhat.MUS1)^2)
PSS18=sum((y-yhat.MUS2)^2)
PSS19=sum((y-yhat.MUS3)^2)
PSS20=sum((y-yhat.MUS4)^2)
PSS21=sum((y-yhat.MUS5)^2)
PSS22=sum((y-yhat.MUS6)^2)
PSSE=c(PSS1,PSS2,PSS3,PSS4,PSS5,PSS6,PSS7,PSS8,PSS9,PSS10,PSS11,PSS12,PSS14,PSS15,PSS16,PSS17,PSS18,PSS19,PSS20,PSS21,PSS22)
PSSE=as.matrix(PSSE)
row.names(PSSE)=c("OLS","RR","HUB.M","MHKB","MLW","MAJI","MAJ2",
                 "MAJ3","MAJ4","MAJ5","QM","NM","ZAM","DM",
                 "SCAM","KKS4","KKS5","KKS6","KKS1","KKS2","KKS3")
colnames(PSSE)=c("PSSE")
write.csv(PSSE,file ="E:/PSSE.water data.csv")
PSSE
min(PSSE)
CN
AIC_values <- n * log(PSSE / n) + 2 * p
BIC_values <- n * log(PSSE / n) + p * log(n)

# --- Combine all results ---
AIC_BIC <- data.frame(
  #Estimator = row.names(PSSE),
  PSSE = round(PSSE, 6),
  AIC = round(AIC_values, 6),
  BIC = round(BIC_values, 6)
)
colnames(AIC_BIC)=c("PSSE","AIC","BIC")
AIC_BIC
# --- Save results ---
write.csv(AIC_BIC, file = "E:/AIC_BIC_water data.csv", row.names = FALSE)



