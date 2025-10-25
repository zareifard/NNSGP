#------------------------------------------------------------
# Load required libraries for Bayesian spatial modeling
#------------------------------------------------------------
library(MASS)          # multivariate normal functions
library(tmvtnorm)      # truncated multivariate normal
library(truncnorm)     # truncated normal sampling
library(LearnBayes)    # Bayesian tools
library(Matrix)        # sparse matrices
library(SparseM)       # sparse matrix operations
library(parallel)      # parallel computing
library(boa)           # Bayesian output analysis
library(FNN)           # nearest neighbors

#------------------------------------------------------------
# Flag for using Gibbs sampling with Rcpp
#------------------------------------------------------------

gibbs<-"No"
if(gibbs=="Yes"){
 library(Rcpp)
 library(RcppArmadillo)

#------------------------------------------------------------
# C++ function: finds for each reference location which
# sampling locations include it in their neighborhood
#------------------------------------------------------------

cppFunction('
List Nei_r_s(int m, int n, List Neighbor) {
  List which_ns_r(m);
  for (int j = 0; j < m; ++j) {
    std::vector< std::vector<int> > rs;
    for (int i = 0; i < n; ++i) {
      IntegerVector neigh = Neighbor[i];
      int len = neigh.size();
      for (int l = 0; l < len; ++l) {
        if (neigh[l] == (j + 1)) {
          std::vector<int> pair = {i + 1, l + 1};
          rs.push_back(pair);
        }
      }
    }
    if (rs.empty()) {
      which_ns_r[j] = R_NilValue;  
    } else {
      int rowCount = rs.size();
      IntegerMatrix result(rowCount, 2);
      for (int r = 0; r < rowCount; ++r) {
        result(r, 0) = rs[r][0];
        result(r, 1) = rs[r][1];
      }
      which_ns_r[j] = result;
    }
  }
  return which_ns_r;
}
')
}

#------------------------------------------------------------
# R version of Nei_r_s
#------------------------------------------------------------

Nei.r.s<-function(m,n,Neighbor){
  which.ns.r<-list()
  for(j in 1:(m+1)){
    if(j<=m){
      rs<-c()
      for(i in 1:n){
        for(l in 1:length(Neighbor[[i]])){
          if(Neighbor[[i]][l]==j) rs<-rbind(rs,c(i,l))
        }
      }
      which.ns.r[[j]]<-rs
    }
    if(j==m+1) which.ns.r[[j]]<-"NULL"
  }
  return(which.ns.r)
}

#------------------------------------------------------------
# Function to find neighborhood structure for reference grid
#------------------------------------------------------------

Nei.r<-function(mx,my){
  m<-mx*my; 
  ij<-matrix(0,m,2)
  ij[,1]<-rep(1:my,rep(mx,my))
  ij[,2]<-rep(1:mx,my)
  Neighbor.r<-vector("list", m);
  for(i in 2:m){
   if(ij[i,][1]==1)  Neighbor.r[[i]]<-ij[i,][2]-1
   if(ij[i,][2]==1)  Neighbor.r[[i]]<-i-mx
   if(all(ij[i,]>1)) Neighbor.r[[i]]<-c(i-mx-1,i-mx,i-1)
  }
  return(Neighbor.r)
}

#------------------------------------------------------------
# Finds nonzero elements of Q matrix (neighbors)
#------------------------------------------------------------

Q.nonzero<-function(m,Q){
  neigh<-list()
  diag(Q)<-0
  for(j in 1:m) neigh[[j]]<-which(Q[j,]!=0)
  return(neigh)
}

#------------------------------------------------------------
# Draw from truncated inverse-Gamma
#------------------------------------------------------------

rtigamma<-function(s,r,L,U){
  g<-0
  while(g<L | g>U) g<-rigamma(1,s,r)
  return(g)
}

#------------------------------------------------------------
# Compute ba and da coefficients for spatial structure
#------------------------------------------------------------

ba.da.j<-function(phi1,phi2,pp,dis.j,Neighbor.j,difr1,difr2){
     Rsr.j<-phi2^dis.j[,1] * phi1^dis.j[,2]
     Rrr.j<-phi1^difr1[Neighbor.j,Neighbor.j] * phi2^difr2[Neighbor.j,Neighbor.j]
     ba<-as.vector(solve(Rrr.j,Rsr.j))
     da<-pp*(1-sum(ba*Rsr.j))
     return(list(ba=ba,da=da))
}

#------------------------------------------------------------
# Function to compute distance matrices along x and y axes
#------------------------------------------------------------

Dist.R<-function(mx,my){
  grid<-expand.grid(x=1:mx, y=1:my)
  dx<-abs(outer(grid$x,grid$x,"-"))
  dy<-abs(outer(grid$y,grid$y,"-"))
  return(list(dy,dx))
}

#------------------------------------------------------------
# Structure of D matrix (precision scaling)
#------------------------------------------------------------

d.struc<-function(mx,my){
  m<-mx*my;  
  ij<-matrix(0,m,2)
  ij[,1]<-rep(1:my,rep(mx,my))
  ij[,2]<-rep(1:mx,my)
  d22<-rep(1,m)
  for(i in 2:m){
    dif<-ij[i,]-c(1,1)
    if(dif[1]>0 & dif[2]==0) d22[i]<-22
    if(dif[1]==0 & dif[2]>0) d22[i]<-11
  }
  return(d22)
}

#------------------------------------------------------------
# Reading data (coordinates + response + covariates)
#------------------------------------------------------------

coord.y<-            # user-defined data input here
Sam<-coord.y[,1:2]   # spatial coordinates
Y<-coord.y[,3]       # response variable
X<-coord.y[,-(1:3)]  # covariates
n<-length(Y)

#------------------------------------------------------------
# Create reference grid from spatial domain
#------------------------------------------------------------

xlim<-c(min(Sam[,1]),max(Sam[,1])) 
ylim<-c(min(Sam[,2]),max(Sam[,2])) 

# 
#   r21---------r22
#     |         |
#     |         |p1^d1    d1=distance along the y-axis
#     |         |         d2=distance along the x-axis
#   r11---------r12
#         p2^d2

d1<-
d2<-

y.r<-seq(ylim[1],ylim[2],d1); my<-length(y.r)
x.r<-seq(xlim[1],xlim[2],d2); mx<-length(x.r) 
Ref<-c()
for(j in 1:my){
 for(i in 1:mx){
     Ref<-rbind(Ref,c(x.r[i],y.r[j]))
   }
 }
m<-nrow(Ref)

#------------------------------------------------------------
# Compute distances and reference neighborhoods
#------------------------------------------------------------

disrr<-Dist.R(mx,my)
difr1<-disrr[[1]]   # distance along y-axis
difr2<-disrr[[2]]   # distance along x-axis
Neighbor.r<-Nei.r(mx,my)

#------------------------------------------------------------
# Find neighbors for sampling points using nearest refs
#------------------------------------------------------------

n.n<-                     # number of nearest reference points
Neighbor0<-get.knnx(data = Ref, query = Sam, k = n.n)$nn.index
dis.s.r0<-vector("list",n)
dis<-matrix(0,n.n,2)
for(i in 1:n){
  r.ni<-Ref[Neighbor0[i,], ]
  for(j in 1:n.n) dis[j,]<-abs(Sam[i,]-r.ni[j,])/c(d2,d1)
  dis.s.r0[[i]]<-dis   
}                               

#------------------------------------------------------------
# Select significant neighbors based on ba coefficients
#------------------------------------------------------------

Neighbor<-list()
phi1<-                     # initial value for autoregressive parameter phi1
phi2<-                     # initial value for autoregressive parameter phi2
for(j in 1:n){
  ba<-ba.da.j(phi1,phi2,pp=1,dis.s.r0[[j]],Neighbor0[j,],difr1,difr2)$ba
  Neighbor[[j]]<-Neighbor0[j,][which(abs(ba)>.0001)]
}

#------------------------------------------------------------
# Compute distance matrices for reduced neighbor sets
#------------------------------------------------------------

dis.s.r<-vector("list",n)
for(i in 1:n){
  n.ni<-length(Neighbor[[i]])
  dis<-matrix(0,n.ni,2)
  r.ni<-Ref[Neighbor[[i]], ,drop=FALSE]
  for(j in 1:n.ni) dis[j,]<-abs(Sam[i,]-r.ni[j,])/c(d2,d1)
  dis.s.r[[i]]<-dis   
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
#=======                       NNSGP(S!=R)               =============
#              *******************************************            

#==========================================================================

NNSGP<-function(simulate,burnin,Break,gibbs,tuning,plot,pred,BF){


#arguments:	        Description:

#simulate	        Number of MCMC iterations to run
#burnin	        Number of initial iterations to discard as burn-in
#Break	        Interval for saving samples
#gibbs              "Yes"/"No" whether to use Gibbs updates (Rcpp path available)
#tuning	        Vector of tuning parameters for Metropolis proposals (e.g., phi, kappa)
#plot	              "Yes" to visualize convergence plots during MCMC
#pred	              "Yes" to enable predictive inference using test data
#BF	              "Yes" to compute LPML and DIC metrics

#-------------------------------------------------------------------

X<-Matrix(cbind(rep(1,n),X))

if(pred=="Yes"){
  test<-                 # indices of test/prediction data
  Y.p<-Y[test]; 
  Sam.p<-Sam[test,]; 
  X.p<-X[test,]
  Y<-Y[-test]; 
  Sam<-Sam[-test,]; 
  X<-X[-test,]
  n.p<-nrow(Sam.p); 
  Neighbor.p<-Neighbor[test];  
  Neighbor<-Neighbor[-test]
  dis.s.r.p<-dis.s.r[test];  
  dis.s.r<-dis.s.r[-test]
}
#-------------------------------------------------------------------
# After optional splitting into training/test sets:
#  - Y.p, Sam.p, X.p are held-out test observations
#  - Y, Sam, X are the training data used for MCMC
#  - Neighbor and dis.s.r lists are updated accordingly
#-------------------------------------------------------------------

n<-nrow(Sam); m<-nrow(Ref)
XtX<-as.matrix(crossprod(X))

#**************************************************************************
#         Initialize prior parameters and latent variables
#**************************************************************************

sig2<-
Ls<-
Us<-

tau2<-
Lt<-
Ut<-

beta<-
m.b<-beta;               # mean of prior of beta
c.b<-                    # variance of prior of beta
XB<-as.vector(X%*%beta)

alpha<-
m.a<-alpha;                  
c.a<-; 
aa1<-; aa2<-

p1<-
p2<-
pp<-1/((1-p1^2)*(1-p2^2))

lp1<-log(p1/(1-p1))
lp2<-log(p2/(1-p2))

m.lp<-c(lp1,lp2)
v.lp<-
rho12<- ;  sig12<-rho12*sqrt(prod(v.lp))
V.lp<-rbind(c(v.lp[1],sig12),c(sig12,v.lp[2]))

mu.u<-sqrt(2/pi)
Ua<-rep(mu.u,n)
Ua.c<-rep(0,n)
Ur<-rep(mu.u,m)
Ur.c<-rep(0,m)
Ha<-Y-XB
by<-as.vector(lm(Y~Sam[,1]+Sam[,2])$coefficients)
Yr<-by[1]+by[2]*Ref[,1]+by[3]*Ref[,2]
Hr<-Yr-mean(Yr)

#*******************************************************************

  if(gibbs=="Yes")  which.ns.r<-Nei_r_s(m,n,Neighbor)

  i.idx<-rep(1:n, times=sapply(Neighbor,length)) 
  j.idx<-unlist(Neighbor)
  i.idx.r<-rep(2:m, times=sapply(Neighbor.r[-1],length))
  j.idx.r<-unlist(Neighbor.r[-1])
  br<-c(rep(p2,mx-1),rep(c(p1,rep(c(-p1*p2,p1,p2),mx-1)),my-1))
  L<-sparseMatrix(i=i.idx.r,j=j.idx.r,x=-br,dims=c(m,m))
  diag(L)<-1

  dr.s<-d.struc(mx,my); dr=c.dr<-dr.s  
  dr[1]<-pp; dr[dr.s==22]<-1/(1-p2^2); dr[dr.s==11]<-1/(1-p1^2)

  Q<-t(L)%*%(Diagonal(x=1/dr)%*%L)

  if(gibbs=="Yes")  nonzero.Q<-Q.nonzero(m,Q)

  ba=c.ba=ba.p<-list(); ba.h=c.ba.h=ba.h.p<-c(); da=c.da=da.p<-c();    br.h=c.br.h<-c()
  ba.h<-c()
  for(j in 1:n){
    ba.da<-ba.da.j(p1,p2,pp,dis.s.r[[j]],Neighbor[[j]],difr1,difr2)
    ba[[j]]<-ba.da$ba;    da[j]<-ba.da$da
  }
  Ba<-sparseMatrix(i=i.idx,j=j.idx,x=unlist(ba),dims=c(n,m))

s.da<-sqrt(da)
s.dr<-sqrt(dr) 

if(gibbs=="No") L.h<-Cholesky(Q+t(Ba)%*%(Diagonal(x=1/da)%*%Ba),perm=FALSE,LDL=FALSE) 

#===========================================================================================

#==============    Simulation of latent variables and parameters    ========================

#===========================================================================================

  D.tau<-c(); D.sig<-c(); D.tau2<-c(); D.beta<-c(); D.alpha<-c(); D.p1<-c(); D.p2<-c()
  S.tau<-c(); S.sig2<-c(); S.tau2<-c(); S.beta<-c(); S.alpha<-c(); S.p1<-c(); S.p2<-c()
  M.tau<-0; M.sig2<-0; M.tau2<-0; M.beta<-0; M.alpha<-0; M.p1<-0; M.p2<-0
  S.H=S.Y=S.Y2<-0;   E.Yp=Yp1=Yp2<-c(); L.LIK<-c(); CPO<-c() 

  R1<-0; sim<-0; ac<-0; accept.rate<-c()
  start_time <- Sys.time() 

  for(R in 1:simulate){

#**************************************************************************
#           Conditional sampling of latent spatial effects Hr
#**************************************************************************

if(gibbs=="Yes"){
  Mu.r<-alpha*solve(L,(Ur.c*s.dr))
  a.sda.u<-alpha*s.da*Ua.c
  for(j in 1:m){
    wsr.j<-which.ns.r[[j]]
          # first column: index of the sampling location for which the j'th reference point is a neighbor
          # second column: index of the neighbor position of the j'th reference within that sampling location's neighborhood
    jl<-0; vv<-0; mm<-0
    for(LL in wsr.j[,1]){
           #Ha[LL]-alpha*sqrt(da[LL])*Ua.c[LL]-t(ba[[LL]])%*%Hr[Neighbor[[LL]]]
      jl<-jl+1
      ok<-wsr.j[,2][jl]
      ba.l<-ba[[LL]]; da.l<-da[LL]
      bah<-sum(ba.l[-ok]*Hr[Neighbor[[LL]]][-ok])
      ep.ar<-Ha[LL]-a.sda.u[LL]-bah
      vv<-vv+ba.l[ok]^2/da.l
      mm<-mm+ep.ar*ba.l[ok]/da.l
   }
#***************************************************
   
   vv.r<-Q[j,j]
   mm.r<-vv.r*Mu.r[j]-sum(Q[j,nonzero.Q[[j]]]*(Hr[nonzero.Q[[j]]]-Mu.r[nonzero.Q[[j]]]))

#****************************************************
   vvj<-(vv+vv.r)^(-1)
   Hr[j]<-rnorm(1,vvj*(mm+mm.r),sqrt(sig2*vvj)) 
  }
#****************************************************
   LH<-L%*%Hr;  
   for(j in 1:n) ba.h[j]<-t(ba[[j]])%*%Hr[Neighbor[[j]]]
}

#****************************************************

if(gibbs=="No"){
   M.h0<-(alpha*t(L)%*%(Ur.c/s.dr)+t(Ba)%*%((Ha-alpha*Ua.c*s.da)/da))/sqrt(sig2)
   M.h<-solve(L.h, M.h0 ,system="L")
   Hr<-sqrt(sig2)*solve(L.h,M.h+rnorm(m),system="Lt")
   LH<-L%*%Hr;   ba.h<-Ba%*%Hr
}

#**************************************************************************
#                  Update the latent variable Ur
#**************************************************************************

   a2s2<-(alpha^2+sig2)
   S.u<-sqrt(sig2/a2s2)

   M.ur<-alpha/a2s2*(LH/s.dr+alpha*mu.u)
   Ur<-rtruncnorm(m,rep(0,m),rep(Inf,m),M.ur,rep(S.u,m))
   Ur.c<-Ur-mu.u

#**************************************************************************
#              Update the latent variable Ha 
#**************************************************************************

   S.h<-(1/(sig2*da)+1/tau2)^(-1)
   M.h<-as.vector(S.h*((Y-XB)/tau2+(ba.h+alpha*s.da*Ua.c)/(sig2*da)))
   Ha<-rnorm(n,M.h,sqrt(S.h))

#**************************************************************************
#              Update the latent variable Ua
#**************************************************************************

   ep.h<-(Ha-ba.h)/s.da
   M.ua<-alpha/a2s2*(ep.h+alpha*mu.u)
   Ua<-rtruncnorm(n,0,Inf,M.ua,rep(S.u,n))

   Ua.c<-Ua-mu.u

#**************************************************************************
#             Update the regression coefficients
#**************************************************************************

if(ncol(X)>1){   
   v.b<-as.matrix(solve(XtX/tau2+diag(1/c.b)))
   mc.b<-t(X)%*%((Y-Ha)/tau2)+m.b/c.b
   beta<-as.vector(rmvnorm(1,as.vector(v.b%*%mc.b),v.b))
   XB<-as.vector(X%*%beta)
}else{
   v.b<-(n/tau2+1/c.b)^(-1)
   mc.b<-sum((Y-Ha)/tau2)+m.b/c.b
   beta<-rnorm(1,v.b*mc.b,sqrt(v.b))
   XB<-as.vector(X*beta)
}

#**************************************************************************
#                     Update the nugget effect parameter
#**************************************************************************

   yy<-.5*sum((Y-XB-Ha)^2)
   tau2<-rtigamma((n-1)/2,yy,Lt,Ut); 

#**************************************************************************
#                       Update the skewness parameter
#**************************************************************************

   uu<-sum(Ua.c^2)+sum(Ur.c^2); 
   uh<-sum(Ur.c*LH/s.dr)+sum(Ua.c*ep.h)
   v.a<-(uu/sig2+1/c.a)^(-1)

   alpha<-rtruncnorm(1,aa1,aa2,v.a*(uh/sig2+m.a/c.a),sqrt(v.a))

#**************************************************************************
#                  Update sigma2: sample latent process variance
#**************************************************************************

    vv<-.5*(alpha^2*uu-2*alpha*uh+sum(LH^2/dr)+sum(ep.h^2))
    sig2<-rtigamma((n+m-1)/2,vv,Ls,Us); 

#**************************************************************************
#   Metropolis-Hastings step for spatialautoregressive parameter phi
#**************************************************************************

   tuning1<-tuning*cbind(c(1,rho12),c(rho12,1))
   can.lph<-mvrnorm(1,c(lp1,lp2),tuning1)
    c.lp1<-can.lph[1];                   c.lp2<-can.lph[2]
    c.p1<-exp(c.lp1)/(1+exp(c.lp1));     c.p2<-exp(c.lp2)/(1+exp(c.lp2))
    c.pp<-1/((1-c.p1^2)*(1-c.p2^2))

    c.dr[1]<-c.pp; c.dr[dr.s==22]<-1/(1-c.p2^2); c.dr[dr.s==11]<-1/(1-c.p1^2)
    c.s.dr<-sqrt(c.dr)

    c.br<-c(rep(c.p2,mx-1),rep(c(c.p1,rep(c(-c.p1*c.p2,c.p1,c.p2),mx-1)),my-1))
    c.L<-sparseMatrix(i=i.idx.r,j=j.idx.r,x=-c.br,dims=c(m,m))
    diag(c.L)<-1

    for(j in 1:n){
     c.ba.da<-ba.da.j(c.p1,c.p2,c.pp,dis.s.r[[j]],Neighbor[[j]],difr1,difr2)
     c.ba[[j]]<-c.ba.da$ba;    c.da[j]<-c.ba.da$da
    }
    c.s.da<-sqrt(c.da)
    c.Ba<-sparseMatrix(i=i.idx,j=j.idx,x=unlist(c.ba),dims=c(n,m))
    c.ba.h<-c.Ba%*%Hr

    c.LH<-c.L%*%Hr
    c.ep.h<-(Ha-c.ba.h)/c.s.da
    c.uh<-sum(Ur.c*c.LH/c.s.dr)+sum(Ua.c*c.ep.h)

    loglik<--.5*sum(log(dr))-.5*sum(log(da))-.5/sig2*(-2*alpha*uh+sum(LH^2/dr)+sum(ep.h^2))
    can.loglik<--.5*sum(log(c.dr))-.5*sum(log(c.da))-.5/sig2*(-2*alpha*c.uh+sum(c.LH^2/c.dr)+sum(c.ep.h^2))
    r.prior<-dmvnorm(c(c.lp1,c.lp2),m.lp,V.lp)/dmvnorm(c(lp1,lp2),m.lp,V.lp)

    r<-exp(can.loglik-loglik)*r.prior

     if(runif(1,0,1)<r){
       p1<-c.p1;              p2<-c.p2
       lp1<-c.lp1;            lp2<-c.lp2
       pp<-c.pp
       dr<-c.dr; da<-c.da
       s.dr<-c.s.dr; s.da<-c.s.da
       ba<-c.ba; Ba<-c.Ba
       ba.h<-c.ba.h
       L<-c.L;    Q<-t(L)%*%(Diagonal(x=1/dr)%*%L)
       if(gibbs=="No") L.h<-Cholesky(Q+t(Ba)%*%(Diagonal(x=1/da)%*%Ba),perm=FALSE,LDL=FALSE)
       ac<-ac+1 
     }
   accept.rate[R]<-ac/R

#**************************************************************************
#     Optional plotting of parameter traces to assess MCMC convergence
#**************************************************************************

if(plot=="Yes"){
  S.beta<-c(S.beta,beta)
  S.sig2<-c(S.sig2,sig2)
  S.tau2<-c(S.tau2,tau2)
  S.p1<-c(S.p1,p1)
  S.p2<-c(S.p2,p2)
  S.alpha<-c(S.alpha,alpha)

  M.sig2[R] <-mean(S.sig2)
  M.tau2[R] <-mean(S.tau2)
  M.beta[R] <-mean(S.beta)	
  M.p1[R]   <-mean(S.p1)	
  M.p2[R]   <-mean(S.p2)	
  M.alpha[R]<-mean(S.alpha)	

  par(mfrow=c(2,3))

   plot(seq(1,R,1),M.beta, type="l",lwd=1,xlab="Iteration",ylab=expression(beta),cex.axis=.8)
   plot(seq(1,R,1),M.sig2, type="l",lwd=1,xlab="Iteration",ylab=expression(sigma^2),cex.axis=.8)
   plot(seq(1,R,1),M.tau2, type="l",lwd=1,xlab="Iteration",ylab=expression(tau^2),cex.axis=.8)
   plot(seq(1,R,1),M.p1,   type="l",lwd=1,xlab="Iteration",ylab=expression(phi[1]),cex.axis=.8)
   plot(seq(1,R,1),M.p2,   type="l",lwd=1,xlab="Iteration",ylab=expression(phi[2]),cex.axis=.8)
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
  D.p1<-c(D.p1,p1)
  D.p2<-c(D.p2,p2)
  D.alpha<-c(D.alpha,alpha)
  S.H<-S.H+as.vector(Ha)
  S.Y<-S.Y+as.vector(XB+Ha)
  S.Y2<-S.Y2+(as.vector(XB+Ha))^2

   if(BF=="Yes"){
     L.LIK[sim]<-n*log(2*pi*tau2)+sum((Y-XB-Ha)^2)/tau2
     CPO<-rbind(CPO,dnorm(Y,XB+Ha,sqrt(tau2)))
   }

  if(pred=="Yes"){
    for(j in 1:n.p){
      ba.da.p<-ba.da.j(p1,p2,pp,dis.s.r.p[[j]],Neighbor.p[[j]],difr1,difr2)

      ba.p[[j]]<-ba.da.p$ba;    da.p[j]<-ba.da.p$da
      ba.h.p[j]<-sum(ba.p[[j]]*Hr[Neighbor.p[[j]]])
    }
    XB.p<-as.vector(X.p%*%beta)
    Ha.p<-ba.h.p+alpha*sqrt(da.p)*(abs(rnorm(n.p))-mu.u)+sqrt(da.p*sig2)*rnorm(n.p)
    E.Yp<-rbind(E.Yp,XB.p+ba.h.p); 
    Yp1<-rbind(Yp1,XB.p+Ha.p+rnorm(n.p,0,sqrt(tau2))); 
    Yp2<-rbind(Yp2,XB.p+Ha.p); 
  }
#****************************************************************************
  R1<-0
            }  #End if R1==break  
        }      #End if R>burnin

  }            #End for R.simulate

#****************************************************************************
#                         **************************
#                         *     R E S U L T        *
#                         **************************
#****************************************************************************

print("E.beta")                                 
E.beta<-apply(D.beta,2,summary); print(E.beta);    
V.beta<-apply(D.beta,2,sd); print(V.beta);    

print("E.sig2")                                    
E.sig2<-summary(D.sig);  print(E.sig2);    
V.sig2<-sd(D.sig);       print(V.sig2);

print("E.tau2")                                    
E.tau2<-summary(D.tau2);  print(E.tau2);    
V.tau2<-sd(D.tau2);       print(V.tau2);

print("E.p1")                                    
E.p1<-summary(D.p1);     print(E.p1);    
V.p1<-sd(D.p1);          print(V.p1); 

print("E.p2")                                    
E.p2<-summary(D.p2);     print(E.p2);    
V.p2<-sd(D.p2);          print(V.p2);  
 
print("E.alpha")                                    
E.alpha<-summary(D.alpha);     print(E.alpha);    
V.alpha<-sd(D.alpha);          print(V.alpha);

n.s<-length(D.sig)
E.Y<-S.Y/n.s
V.Y<-(S.Y2-n.s*E.Y^2)/(n.s-1)                                   

print("Acceptance rate"); 
print(accept.rate[simulate])                                    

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
       E.Y1<-apply(E.Yp,2,mean)    
       E.Y2<-apply(Yp1,2,mean)    
       E.Y3<-apply(Yp2,2,mean)    

       print("real  pred  diff")
       print(cbind(Y.p,E.Y1,E.Y2,Y.p-E.Y1,Y.p-E.Y2,Y.p-E.Y3),2)
       print("MSE")
       MSE1<-sqrt(mean((Y.p-E.Y1)^2)); MSE2<-sqrt(mean((Y.p-E.Y2)^2)); MSE3<-sqrt(mean((Y.p-E.Y3)^2))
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
       print(c(MSE1,MSE2,MSE3))
       print(summary(abs(Y.p-E.Y2)))

       print("************* Width ******************")
       print(c(width1,width2))

       print("************* Cover ******************")
       print(c(cover.rate1,cover.rate2))

   }  #end if(pred=="T")

}     # END FUNCTION



