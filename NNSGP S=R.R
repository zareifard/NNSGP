# Call required packages

library(MASS)
library(tmvtnorm)
library(truncnorm)
library(LearnBayes)
library(Matrix)
library(SparseM)
library(parallel)
library(boa)
library(FNN)

#**************************************************************************
# Sample from a truncated inverse-gamma distribution for 
# variance parameters
#**************************************************************************

rtigamma<-function(s,r,L,U){
  g<-0
  while(g<L | g>U)   g<-rigamma(1,s,r)
  return(g)
}

#**************************************************************************
# Compute local conditional parameters br and dr for 
# constructing sparse precision matrix
#**************************************************************************

br.dr.i<-function(ii,phi,kappa,Neighbor.i,Dist){
     nu<-exp(-phi)
     Rsr.i<-nu^Dist[ii,Neighbor.i]
     Rrr.i<-nu^Dist[Neighbor.i,Neighbor.i]
     br<-solve(Rrr.i,Rsr.i)
     dr<-(1-sum(br*Rsr.i))
     return(list(br=br,dr=dr))
}

#**************************************************************************
# coord.y is expected to contain coordinates, response variable, 
# and covariates
#**************************************************************************

coord.y<-?

Sam<-coord.y[,1:2]   # spatial coordinates
Y<-coord.y[,3]       # response variable
X<-coord.y[,-(1:3)]  # covariates (design matrix)
n<-length(Y)

#*************************************************************
#  Define nearest neighbors for each spatial location
#*************************************************************

n.n<-               # the number of neighbors 
Dist<-as.matrix(dist(Sam,method="euclidean"))
Neighbor<-list(); 
for(i in 2:n){
  Neighbor.dis<-get.knnx(data=Sam[1:(i-1),,drop=FALSE],query=Sam[i,,drop=FALSE],k=min(n.n,i-1))
  Neighbor[[i]]<-as.vector(Neighbor.dis$nn.index)
}

#**************************************************************************
#                            *       *
#                            *       *
#                            * start *
#                            * main  *
#                            * code  *
#                          * *       * *
#                            *       *
#                              *   *
#                                *

#==========================================================================
#              *******************************************            
#=======                       NNSGP(S=R)                   ============= 
#              *******************************************            
#==========================================================================

NNSGP<-function(simulate,burnin,Break,Fix.kappa,tuning,plot,pred,BF){

#==========================================================================
#arguments:	        Description:

#simulate	        Number of MCMC iterations to run
#burnin	        Number of initial iterations to discard as burn-in
#Break	        Interval for saving samples
#Fix.kappa	        "Yes" to fix kappa, "No" to update it during MCMC
#tuning	        Vector of tuning parameters for Metropolis proposals (e.g., phi, kappa)
#plot	              "Yes" to visualize convergence plots during MCMC
#pred	              "Yes" to enable predictive inference using test data
#BF	              "Yes" to compute LPML and DIC metrics
#==========================================================================

X<-Matrix(cbind(rep(1,n),X))

if(pred=="Yes"){
  test<-?                      # indices of test/prediction data
  Y.p<-Y[test];   Y<-Y[-test];
  X.p<-X[test,];  X<-X[-test,]
  n.p<-length(Y.p); 
}
m<-nrow(Sam); n<-length(Y)
XtX<-as.matrix(crossprod(X))

#**************************************************************************
#            Initialize prior parameters and latent variables
#**************************************************************************

sig2<-
Ls<-
Us<-

tau2<-
Lt<-
Ut<-

beta<-
m.b<-beta;            # mean of prior of beta
c.b<-                 # variance of prior of beta
XB<-as.vector(X%*%beta)

alpha<-
m.a<-alpha;                  
c.a<-; 
aa1<-; aa2<-

phi<-
m.p<-phi; v.p<-
Lp<-; Up<-

if(Fix.kappa=="No"){
  kappa<-1
  m.k<-kappa; v.k<-
  Lka<-max(0,kappa-0.2)
  Uka<-min(2,kappa+0.2)
}

mu.u<-sqrt(2/pi)
Ur<-rep(mu.u,m)
Ur.c<-rep(0,m)

#**************************************************************************
#     Build sparse matrices and indices for neighborhood structure
#**************************************************************************

i.idx<-rep(2:m, times=sapply(Neighbor[-1],length))
j.idx<-unlist(Neighbor[-1])

br=c.br<-list()
br[[1]]=c.br[[1]]<-1; dr=c.dr<-1;   
for(i in 2:m){
  br.dr<-br.dr.i(i,phi,kappa,Neighbor[[i]],Dist)
  br[[i]]<-br.dr$br;    dr[i]<-br.dr$dr
}
L<-sparseMatrix(i=i.idx,j=j.idx,x=-unlist(br[-1]),dims=c(m,m))
diag(L)<-1
Q<-t(L)%*%(Diagonal(x=1/dr)%*%L)
s.dr<-sqrt(dr) 

B01=BB<-Diagonal(x=rep(1,m))
if(pred=="Yes"){
  B01<-B01[-test,]
  BB[test,test]<-0
} 

#===========================================================================================
#==============    Simulation of latent variables and parameters    ========================
#===========================================================================================

D.tau<-c(); D.sig<-c(); D.tau2<-c(); D.beta<-c(); D.alpha<-c(); D.phi<-c(); D.kappa<-c();
S.tau<-c(); S.sig2<-c(); S.tau2<-c(); S.beta0<-c(); S.beta1<-c(); S.alpha<-c(); S.phi<-c(); 
M.tau<-0; M.sig2<-0; M.tau2<-0; M.beta0<-0; M.beta1<-0; M.alpha<-0; M.phi<-0; 
S.H=S.Y=S.Y2<-0;   E.Yp=Yp1=Yp2<-c();  L.LIK<-c(); CPO<-c() 

R1<-0; sim<-0; ac1=ac2<-0; accept.rate1=accept.rate2<-c()
start_time <- Sys.time() 

for(R in 1:simulate){

#**************************************************************************
#       Conditional sampling of latent spatial effects H
#**************************************************************************

L.h<-Cholesky(Q/sig2+BB/tau2,perm=FALSE,LDL=FALSE) 
M.h0<-t(B01)%*%(Y-XB)/tau2+(alpha/sig2)*t(L)%*%(Ur.c/s.dr)
M.h<-solve(L.h, M.h0 ,system="L")
Hr<-solve(L.h,M.h+rnorm(m),system="Lt")
LH<-L%*%Hr;  
if(pred=="Yes"){BH<-Hr[-test]}else{BH<-Hr} 

#**************************************************************************
#                  Update the latent variable U 
#**************************************************************************

a2s2<-(alpha^2+sig2)
S.u<-sqrt(sig2/a2s2)

M.ur<-alpha/a2s2*(LH/s.dr+alpha*mu.u)
Ur<-rtruncnorm(m,rep(0,m),rep(Inf,m),M.ur,rep(S.u,m))
Ur.c<-Ur-mu.u

#**************************************************************************
#                       Update the regression coefficients
#**************************************************************************

if(ncol(X)>1){   
   v.b<-as.matrix(solve(XtX/tau2+diag(1/c.b)))
   mc.b<-t(X)%*%((Y-BH)/tau2)+m.b/c.b
   beta<-as.vector(rmvnorm(1,as.vector(v.b%*%mc.b),v.b))
   XB<-as.vector(X%*%beta)
}else{
   v.b<-(n/tau2+1/c.b)^(-1)
   mc.b<-sum((Y-BH)/tau2)+m.b/c.b
   beta<-rnorm(1,v.b*mc.b,sqrt(v.b))
   XB<-as.vector(X*beta)
}

#**************************************************************************
#                     Update the nugget effect parameter
#**************************************************************************

yy<-.5*sum((Y-XB-BH)^2)
tau2<-rtigamma((n-1)/2,yy,Lt,Ut); 

#**************************************************************************
#                       Update the skewness parameter
#**************************************************************************

uu<-sum(Ur.c^2); 
uh<-sum(Ur.c*LH/s.dr)
v.a<-(uu/sig2+1/c.a)^(-1)
alpha<-rtruncnorm(1,aa1,aa2,v.a*(uh/sig2+m.a/c.a),sqrt(v.a))

#**************************************************************************
#                  Update sigma2: sample latent process variance
#**************************************************************************

vv<-.5*(alpha^2*uu-2*alpha*uh+sum(LH^2/dr))
sig2<-rtigamma((m-1)/2,vv,Ls,Us); 

#**************************************************************************
#         Metropolis-Hastings step for spatial decay parameter phi
#**************************************************************************

c.phi<-rnorm(1,phi,tuning[1])
if(c.phi>Lp & c.phi<Up){

    for(i in 2:m){
      c.br.dr<-br.dr.i(i,c.phi,kappa,Neighbor[[i]],Dist)
      c.br[[i]]<-c.br.dr$br;    c.dr[i]<-c.br.dr$dr
    }
    c.s.dr<-sqrt(c.dr)
    c.L<-sparseMatrix(i=i.idx,j=j.idx,x=-unlist(c.br[-1]),dims=c(m,m))
    diag(c.L)<-1

    c.LH<-c.L%*%Hr
    c.uh<-sum(Ur.c*c.LH/c.s.dr)

    loglik<--.5*sum(log(dr))-.5/sig2*(-2*alpha*uh+sum(LH^2/dr))
    can.loglik<--.5*sum(log(c.dr))-.5/sig2*(-2*alpha*c.uh+sum(c.LH^2/c.dr))
    r.prior<-dtruncnorm(c.phi,a=Lp,b=Up,m.p,v.p)/dtruncnorm(phi,a=Lp,b=Up,m.p,v.p)

    r<-exp(can.loglik-loglik)*r.prior

     if(runif(1,0,1)<r){
       phi<-c.phi; 
       dr<-c.dr; s.dr<-c.s.dr; 
       L<-c.L;    Q<-t(L)%*%(Diagonal(x=1/dr)%*%L)
       ac1<-ac1+1 
     }
}
accept.rate1[R]<-ac1/R

#**************************************************************************
#      Metropolis-Hastings update for spatial smoothness parameter 
#                    kappa (only if not fixed)
#**************************************************************************
if(Fix.kappa=="No"){
  c.kappa<-rnorm(1,kappa,tuning[2])
  if(c.kappa>Lka & c.kappa<Uka){

    for(i in 2:m){
      c.br.dr<-br.dr.i(i,c.phi,kappa,Neighbor[[i]],Dist)
      c.br[[i]]<-c.br.dr$br;    c.dr[i]<-c.br.dr$dr
    }
    c.s.dr<-sqrt(c.dr)
    c.L<-sparseMatrix(i=i.idx,j=j.idx,x=-unlist(c.br[-1]),dims=c(m,m))
    diag(c.L)<-1

    c.LH<-c.L%*%Hr
    c.uh<-sum(Ur.c*c.LH/c.s.dr)

    loglik<--.5*sum(log(dr))-.5/sig2*(-2*alpha*uh+sum(LH^2/dr))
    can.loglik<--.5*sum(log(c.dr))-.5/sig2*(-2*alpha*c.uh+sum(c.LH^2/c.dr))
    r.prior<-dtruncnorm(c.kappa,a=Lka,b=Uka,m.k,v.k)/dtruncnorm(kappa,a=Lka,b=Uka,m.k,v.k)
    
    r<-exp(can.loglik-loglik)*r.prior

    if(runif(1,0,1)<r){
       kappa<-c.kappa; 
       dr<-c.dr; s.dr<-c.s.dr; 
       L<-c.L;    Q<-t(L)%*%(Diagonal(x=1/dr)%*%L)
       ac2<-ac2+1
     }
  }  
  accept.rate2[R]<-ac2/R
}
#**************************************************************************
#     Optional plotting of parameter traces to assess MCMC convergence
#**************************************************************************

if(plot=="Yes"){
  S.beta0<-c(S.beta0,beta[1])
  S.beta1<-c(S.beta1,beta[2])
  S.sig2<-c(S.sig2,sig2)
  S.tau2<-c(S.tau2,tau2)
  S.phi<-c(S.phi,phi)
  S.alpha<-c(S.alpha,alpha)

  M.sig2[R] <-mean(S.sig2)
  M.tau2[R] <-mean(S.tau2)
  M.beta0[R] <-mean(S.beta0)	
  M.beta1[R] <-mean(S.beta1)	
  M.phi[R]   <-mean(S.phi)	
  M.alpha[R]<-mean(S.alpha)	

  par(mfrow=c(2,3))

  plot(seq(1,R,1),M.beta0, type="l",lwd=1,xlab="Iteration",ylab=expression(beta_0),cex.axis=.8)
  plot(seq(1,R,1),M.beta1, type="l",lwd=1,xlab="Iteration",ylab=expression(beta_1),cex.axis=.8)
  plot(seq(1,R,1),M.sig2, type="l",lwd=1,xlab="Iteration",ylab=expression(sigma^2),cex.axis=.8)
  plot(seq(1,R,1),M.tau2, type="l",lwd=1,xlab="Iteration",ylab=expression(tau^2),cex.axis=.8)
  plot(seq(1,R,1),M.phi,  type="l",lwd=1,xlab="Iteration",ylab=expression(phi),cex.axis=.8)
  plot(seq(1,R,1),M.alpha,type="l",lwd=1,xlab="Iteration",ylab=expression(alpha),cex.axis=.8)
}

#**************************************************************************
#           Save sampled parameters after burn-in and thinning
#**************************************************************************

if(R>burnin){
  R1<-R1+1
  if(R1==Break){
    sim<-sim+1	

#**************************************************************************
    
    D.beta<-rbind(D.beta,beta)
    D.sig<-c(D.sig,sig2)
    D.tau2<-c(D.tau2,tau2)
    D.phi<-c(D.phi,phi)
    D.kappa<-c(D.kappa,kappa)
    D.alpha<-c(D.alpha,alpha)
    S.H<-S.H+as.vector(BH)
    S.Y<-S.Y+as.vector(XB+BH)
    S.Y2<-S.Y2+(as.vector(XB+BH))^2

    if(BF=="Yes"){
      L.LIK[sim]<-n*log(2*pi*tau2)+sum((Y-XB-BH)^2)/tau2
      CPO<-rbind(CPO,dnorm(Y,as.vector(XB+BH),sqrt(tau2)))
    }

    if(pred=="Yes"){
      Hr.p<-Hr[test]
      XB.p<-as.vector(X.p%*%beta)
      Yp1<-rbind(Yp1,XB.p+Hr.p+rnorm(n.p,0,sqrt(tau2))); 
      Yp2<-rbind(Yp2,XB.p+Hr.p); 
    }
    R1<-0
  }  
}

}  # End for R.simulate

#****************************************************************************
#                         **************************
#                         *     R E S U L T S      *
#                         **************************
#****************************************************************************

#    Posterior summaries: Mean and SD of model parameters

print("E.beta")                                    
E.beta<-apply(D.beta,2,summary); print(E.beta);    
V.beta<-apply(D.beta,2,sd); print(V.beta);    

print("E.sig2")                                    
E.sig2<-summary(D.sig);  print(E.sig2);    
V.sig2<-sd(D.sig);       print(V.sig2);

print("E.tau2")                                    
E.tau2<-summary(D.tau2);  print(E.tau2);    
V.tau2<-sd(D.tau2);       print(V.tau2);

print("E.phi")                                    
E.phi<-summary(D.phi);     print(E.phi);    
V.phi<-sd(D.phi);          print(V.phi); 

print("E.kappa")                                    
E.kappa<-summary(D.kappa);     print(E.kappa);    
V.kappa<-sd(D.kappa);   

print("E.alpha")                                    
E.alpha<-summary(D.alpha);     print(E.alpha);    
V.alpha<-sd(D.alpha);          print(V.alpha);

n.s<-length(D.sig)
E.Y<-S.Y/n.s
V.Y<-(S.Y2-n.s*E.Y^2)/(n.s-1)                                   

print("Acceptance rates for phi and kappa updates");
print(c(accept.rate1[simulate],accept.rate2[simulate]))                                    

end_time <- Sys.time()
time<-end_time - start_time
cat("time====>",time,"\n")

#**************************************************************************
print("**************  Bayesian model comparison metrics  ***************")

if(BF=="Yes"){
  Beta<-as.vector(apply(D.beta,2,mean))
  E.H<-S.H/n.s
  XEB<-as.vector(X%*%Beta)
  D.bar<-mean(L.LIK) 
  D.theta.bar<-n*log(2*pi*E.tau2[4])+sum((Y-XEB-E.H)^2)/E.tau2[4]
  pD<-D.bar-D.theta.bar
  DIC<-D.theta.bar+2*pD
  ICPO<-apply(1/CPO,2,sum)/n.s
  LPML<-sum(log(1/ICPO))
  print(list("LPML"=LPML, "DIC"=DIC, "pD"=pD, "D.bar"=D.bar, "D.theta.bar"=D.theta.bar))
}

#**************************************************************************
#                         *  P R E D I C T I O N   *
#**************************************************************************
#  MSE1, MSE2	                         Prediction mean squared errors for two predictive methods
#  width1, width2	                         Average width of HPD credible intervals
#  cover.rate1, cover.rate2	             Coverage rates of 95% HPD intervals


if(pred=="Yes"){
     rownames(Yp1)=rownames(Yp2) <- NULL
     E.Y1<-apply(Yp1,2,mean)  
     E.Y2<-apply(Yp2,2,mean)     

     print("real  pred  diff")
     print(cbind(Y.p,E.Y1,E.Y2),2)
     print("MSE")
     MSE1<-sqrt(mean((Y.p-E.Y1)^2)); MSE2<-sqrt(mean((Y.p-E.Y2)^2));
     hpd1=hpd2<-c()
     for(i in 1:ncol(Yp1)){
        hpd1<-rbind(hpd1,boa.hpd(Yp1[,i],.05))
        hpd2<-rbind(hpd2,boa.hpd(Yp2[,i],.05))
     }
     width1<-mean(abs(hpd1[,2]-hpd1[,1]))
     width2<-mean(abs(hpd2[,2]-hpd2[,1]))

     cover1=cover2<-0
     for(i in 1:nrow(hpd1)){
        if(hpd1[i,1]<Y.p[i] & Y.p[i]<hpd1[i,2]) cover1<-cover1+1
        if(hpd2[i,1]<Y.p[i] & Y.p[i]<hpd2[i,2]) cover2<-cover2+1
     }
     cover.rate1<-cover1/nrow(hpd1)
     cover.rate2<-cover2/nrow(hpd2)

     print("************* MSE ********************")
     print(c(MSE1,MSE2))
     print(summary(abs(Y.p-E.Y1)))

     print("************* Width ******************")
     print(c(width1,width2))

     print("************* Cover ******************")
     print(c(cover.rate1,cover.rate2))
  }  #end if(pred=="Yes")

}     # END FUNCTION

