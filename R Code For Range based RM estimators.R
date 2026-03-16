###################################################################
# R-Code for Robust Ridge Regression #
# In presence of multicollinearity and y-direction outlier #
# Authors: Muhammad khan, Dr. Umair khalil & Dr. Muhammad Suhail #
###################################################################

rm(list=ls())
set.seed(7860)
library(MASS)

sigma1 = c(.1,1,2,5)
ssize=c(25,50,100)
pred=c(4,10)
corr=c(0.85,0.95,0.99,0.999)
N=10000                                  #Simulation runs

MSE.r=matrix(0,21,length(corr))
MSE.s=array(0,dim = c(21,length(corr),length(sigma1)))
MSE.n=array(0,dim = c(21,length(corr),length(sigma1),length(ssize)))
MSE.p=array(0,dim = c(21,length(corr),length(sigma1),length(ssize),length(pred)))

#-----------------------
#Predictors loop
for(b in 1:length(pred)){
  p=pred[b]
  I=diag(p)
  
  #------------------------
  #Sample size loop
  for(a in 1:length(ssize)){
    n=ssize[a]
    
z=matrix(0,n,p)
for (i in 1:p) {
  z[,i]=rnorm(n,0,1)                     #Random no generation   
}
x=matrix(0,n,p)
#--------------------------
#Error variance loop
for(S in 1:length(sigma1)){
  sigma=sigma1[S]
for(j in 1:length(corr)){
  r=corr[j]
  
  for (i in 1:p) {
    x[,i]=sqrt(1-r^2)*z[,i]+r*z[,p]    #Generating x-matrix
  }
  
  x=scale(x,center = TRUE,scale = TRUE)    #standardizing x-matrix
  c=t(x)%*%x
  D=eigen(c)$vectors
  ev=eigen(c)$values
  beta=D[,which.max(ev)]
  Z=x%*%D
  lam=t(Z)%*%Z
  lam=round(lam,5)
  lamda=diag(lam)
  alpha=t(D)%*%beta
  
  #Defining Vectors
  K1=rep(0,N)
  K2=rep(0,N)
  K3=rep(0,N)
  K4=rep(0,N)
  K5=rep(0,N)
  K6=rep(0,N)
  K7=rep(0,N)
  # K8=rep(0,N)
  K9=rep(0,N)
  K10=rep(0,N)
  #K11=rep(0,N)
  K12=rep(0,N)
  K13=rep(0,N)
  K14=rep(0,N)
  K15=rep(0,N)
  K16=rep(0,N)
  #K17=rep(0,N)
  K18=rep(0,N)
  K19=rep(0,N)
  K20=rep(0,N)
  
  #Defining matrices
  
  alphahat.ols=matrix(0,nrow = p,ncol = N)
  alphahatk.RR=matrix(0,nrow = p,ncol = N)
  alphahat.m=matrix(0,nrow = p,ncol = N)
  alphahat.MHKB=matrix(0,nrow = p,ncol = N)
  alphahat.MLW=matrix(0,nrow = p,ncol = N)
  alphahat.MKAM=matrix(0,nrow = p,ncol = N)
  alphahat.MKGM=matrix(0,nrow = p,ncol = N)
  alphahat.MAM1=matrix(0,nrow = p,ncol = N)
  alphahat.MAM2=matrix(0,nrow = p,ncol = N)
  alphahat.MAM3=matrix(0,nrow = p,ncol = N)
  alphahat.MTH=matrix(0,nrow = p,ncol = N)
  alphahat.MHSL=matrix(0,nrow = p,ncol = N)
  #alphahat.MSC=matrix(0,nrow = p,ncol = N)
  alphahat.MHMO=matrix(0,nrow = p,ncol = N)
  alphahat.MVB=matrix(0,nrow = p,ncol = N)
  alphahat.MKS=matrix(0,nrow = p,ncol = N)
  alphahat.PMAM1=matrix(0,nrow = p,ncol = N)
  alphahat.PMAM2=matrix(0,nrow = p,ncol = N)
  alphahat.PMAM3=matrix(0,nrow = p,ncol = N)
  alphahat.ML1=matrix(0,nrow = p,ncol = N)
  alphahat.ML2=matrix(0,nrow = p,ncol = N)
  alphahat.ML3=matrix(0,nrow = p,ncol = N)
  

  
  #Simulation loop starts here
  
  for (i in 1:N) {
    e1=rnorm(ceiling(0.90*n),0,sigma)
    e2=rnorm(floor(0.10*n),0,sigma+20)
    e=c(e1,e2)
    y=Z%*%alpha+e

    y=Z%*%alpha+e
    betahat=solve(t(x)%*%x)%*%t(x)%*%y
    yhat=x%*%betahat
    sigmahat=sum((y-yhat)^2)/(n-p)
    alphahat=solve(lam)%*%t(Z)%*%y
    
    #OLS estimator
    
    alphahat.ols[,i]=alphahat
    
    #Ridge Regression estimator of HKB method (1975)
    
    HKB=(p*sigmahat)/(sum(alphahat^2))
    K1[i]=HKB
    alphahatk=solve(t(Z)%*%(Z)+I*K1[i])%*%t(Z)%*%y
    alphahatk=c(alphahatk)
    alphahatk.RR[,i] = alphahatk
    
    
    # M-estimator denoted by alphahat.m of Huber 1981
    
    r.fit=rlm(y~x-1,psi=psi.huber,k=1.345,maxit = 2000)
    alphahat.m[,i]=as.vector(r.fit$coefficients)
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
    
    MHKB=(p*A2)/(sum(alphahat.m[,i]^2))
    K2[i]=MHKB
    alphahat.MHKB[,i]=solve(lam+I*K2[i])%*%lam%*%alphahat.m[,i]
    
    MLW=(p*A2)/(sum(ev*(alphahat.m[,i]^2)))
    K3[i]=MLW
    alphahat.MLW[,i]=solve(lam+I*K3[i])%*%lam%*%alphahat.m[,i]      
    
    #  # Abdul Majid (2021)
    
    MKAM=sum(A2/(alphahat.m[,i]^2))/p
    K4[i]=MKAM
    alphahat.MKAM[,i]=solve(lam+I*K4[i])%*%lam%*%alphahat.m[,i]
    
    MKGM=A2/(prod(alphahat.m[,i]^2))^(1/p)
    K5[i]=MKGM
    alphahat.MKGM[,i]=solve(lam+I*K5[i])%*%lam%*%alphahat.m[,i]
    
    MHK=A2/(alphahat.m[,i]^2)
    MAM1=max(MHK)
    K6[i]=MAM1
    alphahat.MAM1[,i]=solve(lam+I*K6[i])%*%lam%*%alphahat.m[,i]
    
    MAM2=p*sum(MHK)
    K7[i]=MAM2
    alphahat.MAM2[,i]=solve(lam+I*K7[i])%*%lam%*%alphahat.m[,i]
    
    MAM3=diag(MHK)
    #K8[i]=MAM3
    alphahat.MAM3[,i]=solve(lam+I*MAM3)%*%lam%*%alphahat.m[,i]
    
    
    
   #Qasim 2021 
    QM=max(ev*A2/alphahat.m[,i]^2)
    MTH=QM
    K9[i]=MTH
    alphahat.MTH[,i]=solve(lam+I*K9[i])%*%lam%*%alphahat.m[,i]      
    

    #Naz et al., 2025
    KB23.1=(A2/alphahat.m[,i]^2)+(1/ev)
    NM=(prod(KB23.1))^(1/p)
    
    MHSL=NM
    K10[i]=MHSL
    alphahat.MHSL[,i]=solve(lam+I*K10[i])%*%lam%*%alphahat.m[,i]      
    
    # Schaeffer (1984)
    
    #MSC=1/max(alphahat.m[,i])
    #K11[i]=MSC
    #alphahat.MSC[,i]=solve(lam+I*K11[i])%*%lam%*%alphahat.m[,i]      
    
    # Nomura (1988)
    
    # Zubair adenomon 2021 
    
    ZAM=min(A2/((2*alphahat.m[,i]^2)+(A2/ev)))

    MHMO=ZAM
    K12[i]=MHMO
    alphahat.MHMO[,i]=solve(lam+I*K12[i])%*%lam%*%alphahat.m[,i]            
    
    #(Dar et al., 2023
    DM=(p^0.5)*A2*sqrt(max(ev)/min(ev))   
    MVB=DM
    K13[i]=MVB
    alphahat.MVB[,i]=solve(lam+I*K13[i])%*%lam%*%alphahat.m[,i]
    
   
    #Suhail Quantile  2020
    #quantile high 175(4)
    SCAM=quantile((A2/(alphahat.m[,i]^2)),probs = 0.95)
    K14[i]=SCAM
    alphahat.MKS[,i]=solve(lam+I*K14[i])%*%lam%*%alphahat.m[,i]
    
    #.................PROPOSED ESTIMATOR BY Muhammad Khan.............
    # In this paper the proposed estimator PMAM1, PMAM2 and PMAM3 are not included
    
    W=sd(ev)/sum(abs(alphahat.m[,i]))      #Khalaf mansson and shukur 2013
    PMHK1=A2/(alphahat.m[,i]^2)
    PMHK=PMHK1*W
    PMAM1=median(PMHK)#sd instead of max
    K15[i]=PMAM1
    alphahat.PMAM1[,i]=solve(lam+I*K15[i])%*%lam%*%alphahat.m[,i]
    
    PMAM2=sum(PMHK)  #mean
    K16[i]=PMAM2
    alphahat.PMAM2[,i]=solve(lam+I*K16[i])%*%lam%*%alphahat.m[,i]
    
    PMAM3=min(PMHK)
    #K17[i]=PMAM3
    alphahat.PMAM3[,i]=solve(lam+I*PMAM3)%*%lam%*%alphahat.m[,i]
    
    ################ the included proposed estimator by Muhammad Khan   
    DSM1=(p^0.7)*A2*(max(ev)-min(ev)) 
    KKS1=(DSM1)*p
    KKS2=(DSM1)*p^2
    KKS3=(DSM1)*p^3
    
    K18[i]=KKS1
    alphahat.ML1[,i]=solve(lam+I*K18[i])%*%lam%*%alphahat.m[,i]
    
    K19[i]=KKS2
    alphahat.ML2[,i]=solve(lam+I*K19[i])%*%lam%*%alphahat.m[,i]
    
    K20[i]=KKS3
    alphahat.ML3[,i]=solve(lam+I*K20[i])%*%lam%*%alphahat.m[,i]
    
    
  } #End of simulation loop for N=5000 runs.
  
  MSE.ols=sum((alphahat.ols-c(alpha))^2)/N
  MSE.RR=sum((alphahatk.RR-c(alpha))^2)/N
  MSE.m=sum((alphahat.m-c(alpha))^2)/N
  MSE.MHKB=sum((alphahat.MHKB-c(alpha))^2)/N
  MSE.MLW=sum((alphahat.MLW-c(alpha))^2)/N
  MSE.MKAM=sum((alphahat.MKAM-c(alpha))^2)/N
  MSE.MKGM=sum((alphahat.MKGM-c(alpha))^2)/N
  MSE.MAM1=sum((alphahat.MAM1-c(alpha))^2)/N
  MSE.MAM2=sum((alphahat.MAM2-c(alpha))^2)/N
  MSE.MAM3=sum((alphahat.MAM3-c(alpha))^2)/N
  MSE.MTH=sum((alphahat.MTH-c(alpha))^2)/N
  MSE.MHSL=sum((alphahat.MHSL-c(alpha))^2)/N
  #MSE.MSC=sum((alphahat.MSC-c(alpha))^2)/N
  MSE.MHMO=sum((alphahat.MHMO-c(alpha))^2)/N
  MSE.MVB=sum((alphahat.MVB-c(alpha))^2)/N
  MSE.MKS=sum((alphahat.MKS-c(alpha))^2)/N
  MSE.PMAM1=sum((alphahat.PMAM1-c(alpha))^2)/N
  MSE.PMAM2=sum((alphahat.PMAM2-c(alpha))^2)/N
  MSE.PMAM3=sum((alphahat.PMAM3-c(alpha))^2)/N
  MSE.ML1=sum((alphahat.ML1-c(alpha))^2)/N
  MSE.ML2=sum((alphahat.ML2-c(alpha))^2)/N
  MSE.ML3=sum((alphahat.ML3-c(alpha))^2)/N
  
  MSE=c(MSE.ols,MSE.RR,MSE.m,MSE.MHKB,MSE.MLW,MSE.MKAM,MSE.MKGM,MSE.MAM1,MSE.MAM2,MSE.MAM3,MSE.MTH,
        MSE.MHSL,MSE.MHMO,MSE.MVB,MSE.MKS,MSE.PMAM1,MSE.PMAM2,MSE.PMAM3,MSE.ML1,MSE.ML2,MSE.ML3)
  MSE=round(MSE,7)
  as.matrix(MSE)
  MSE.r[,j]=MSE
  
} #End of correlation loop
  MSE.s[,,S]=MSE.r
} #End of error variance loop
MSE.n[,,,a]=MSE.s
  }  #End of sample size loop
  MSE.p[,,,,b]=MSE.n
}   #End of predictors loop


col.names=c("0.85","0.95","0.99","0.999")
row.names=c("OLS","RR","HUB.M","MHKB","MLW","MAJI","MAJ2","MAJ3","MAJ4","MAJ5","QM","NM","ZAM","DM",
            "SCAM","PMAM1","PMAM2","PMAM3","KKS1","KKS2","KKS3")
matrix.names=c(".1","1","2","5")
matrix.names2=c("25","50","100")
matrix.names3=c("4","10")
dimnames(MSE.p)=list(row.names,col.names,matrix.names,matrix.names2,matrix.names3)
write.csv(MSE.p,file = "E:/MSE.paper 3 10%..csv")

