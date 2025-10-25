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

ba.da.j<-function(phi,kappa,dis.j,Neighbor.j,Dist.R){
     nu<-exp(-phi)
     Rsr.j<-nu^(dis.j^kappa)
     Rrr.j<-nu^(Dist.R[ Neighbor.j,Neighbor.j ]^kappa)
     ba<-solve(Rrr.j,Rsr.j)
     da<-(1-sum(ba*Rsr.j))
     return(list(ba=ba,da=da))
}

#------------------------------------------------------------
# Compute br and dr coefficients for spatial structure
#------------------------------------------------------------

br.dr.i<-function(ii,phi,kappa,Neighbor.r.i,Dist.R){
     nu<-exp(-phi)
     Rsr.i<-nu^(Dist.R[ii,Neighbor.r.i]^kappa)
     Rrr.i<-nu^(Dist.R[Neighbor.r.i,Neighbor.r.i]^kappa)
     br<-solve(Rrr.i,Rsr.i)
     dr<-(1-sum(br*Rsr.i))
     return(list(br=br,dr=dr))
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
#                  Compute distances 
#------------------------------------------------------------

  if(gibbs=="Yes") Dist.R<-DISTANCE_rcpp(Ref,m)
  if(gibbs=="No")  Dist.R<-as.matrix(dist(Ref,method="euclidean"))

#------------------------------------------------------------
# Find neighbors for sampling points using nearest refs
#------------------------------------------------------------

 n.n<-                     # number of nearest reference points
 Neighbor.dis<-get.knnx(data = Ref, query = Sam, k = n.n)
 Neighbor0<-Neighbor.dis$nn.index
 dis.s.r0<-Neighbor.dis$nn.dist

#------------------------------------------------------------
# Select significant neighbors based on ba coefficients
#------------------------------------------------------------

  Neighbor<-list()
  phi<-                     # initial value for  range parameter
  for(j in 1:n){
    ba<-ba.da.j(phi,kappa=1,dis.s.r0[j,],Neighbor0[j,],Dist.R)$ba
    Neighbor[[j]]<-Neighbor0[j,][which(abs(ba)>.0001)]
  }

#------------------------------------------------------------
# Compute distance matrices for reduced neighbor sets
#------------------------------------------------------------

 "%d%"<-function(x,y)  sqrt((x[1]-y[1])^2+(x[2]-y[2])^2)
 dis.s.r<-list()
 for(i in 1:n){
   dis1<-c()
   for(j in 1:length(Neighbor[[i]]))  dis1[j]<-Sam[i,]%d%Ref[Neighbor[[i]][j],]
   dis.s.r[[i]]<-dis1
 }

#------------------------------------------------------------
#          Find neighbors for ref points 
#------------------------------------------------------------

# Method 1: more neighbor for Ref      
                 
#Neighbor.r0<-get.knnx(data = Ref, query = Ref, k = n.n)$nn.index  
#Neighbor.r<-list()                                          

#for(i in 2:m){                                          
#    Neighbor.r[[i]]<-Neighbor.r0[i,which(Neighbor.r0[i,]<i)] 
#    br<-br.dr.i(i,phi,kappa=1,Neighbor.r[[i]],Dist.R)$br   
#    Neighbor.r[[i]]<-Neighbor.r[[i]][which(abs(br)>.0001)]    
#}

 Method 2: only three neighbors for Ref    
Neighbor.r<-Nei.r(mx,my)                 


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
#=======                    NNSGP.iso(S!=R)               =============
#              *******************************************            

#==========================================================================

NNSGP.iso<-function(simulate,burnin,Break,gibbs,Fix.kappa,tuning,plot,pred,BF){


#arguments:	        Description:

#simulate	        Number of MCMC iterations to run
#burnin	        Number of initial iterations to discard as burn-in
#Break	        Interval for saving samples
#gibbs              "Yes"/"No" whether to use Gibbs updates (Rcpp path available)
#Fix.kappa	        "Yes" to fix kappa, "No" to update it during MCMC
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

phi<-
m.p<-phi
v.p<-
Lp<-;  Up<-

kappa<-1
m.k<-kappa; v.k<-
Lka<-max(0,kappa-0.2)
Uka<-min(2,kappa+0.2)

mu.u<-sqrt(2/pi)
Ua<-rep(mu.u,n)
Ua.c<-rep(0,n)
Ur<-rep(mu.u,m)
Ur.c<-rep(0,m)
Ha<-Y-XB
by<-as.vector(lm(Y~Sam[,1]+Sam[,2])$coefficients)
Yr<-by[1]+by[2]*Ref[,1]+by[3]*Ref[,2]
Hr<-Yr-mean(Yr)

#**************************************************************************

  if(gibbs=="Yes")  which.ns.r<-Nei_r_s(m,n,Neighbor)
  i.idx<-rep(1:n, times=sapply(Neighbor,length))
  j.idx<-unlist(Neighbor)
  i.idx.r<-rep(2:m, times=sapply(Neighbor.r[-1],length))
  j.idx.r<-unlist(Neighbor.r[-1])

  br=c.br<-list()
  br[[1]]=c.br[[1]]<-1; dr=c.dr<-1;   
  for(i in 2:m){
    br.dr<-br.dr.i(i,phi,kappa,Neighbor.r[[i]],Dist.R)
    br[[i]]<-br.dr$br;    dr[i]<-br.dr$dr
  }
  L<-sparseMatrix(i=i.idx.r,j=j.idx.r,x=-unlist(br[-1]),dims=c(m,m))
  diag(L)<-1
  Q<-t(L)%*%(Diagonal(x=1/dr)%*%L)
  if(gibbs=="Yes")  nonzero.Q<-Q.nonzero(m,Q)

  ba=c.ba=ba.p<-list(); ba.h=c.ba.h=ba.h.p<-c(); da=c.da=da.p<-c();    br.h=c.br.h<-c()
  ba.h<-c()
  for(j in 1:n){
    ba.da<-ba.da.j(phi,kappa,dis.s.r[[j]],Neighbor[[j]],Dist.R)
    ba[[j]]<-ba.da$ba;    da[j]<-ba.da$da
  }
  Ba<-sparseMatrix(i=i.idx,j=j.idx,x=unlist(ba),dims=c(n,m))

s.da<-sqrt(da)
s.dr<-sqrt(dr) 

if(gibbs=="No") L.h<-Cholesky(Q+t(Ba)%*%(Diagonal(x=1/da)%*%Ba),perm=FALSE,LDL=FALSE) 

#===========================================================================================

#==============    Simulation of latent variables and parameters    ========================

#===========================================================================================

  D.tau<-c(); D.sig<-c(); D.tau2<-c(); D.beta<-c(); D.alpha<-c(); D.phi<-c(); D.kappa<-c();
  S.tau<-c(); S.sig2<-c(); S.tau2<-c(); S.beta0<-c(); S.beta1<-c(); S.alpha<-c(); S.phi<-c(); 
  M.tau<-0; M.sig2<-0; M.tau2<-0; M.beta0<-0; M.beta1<-0; M.alpha<-0; M.phi<-0; 
  S.H=S.Y=S.Y2<-0;   E.Yp=Yp1=Yp2<-c(); L.LIK<-c(); CPO<-c() 

  R1<-0; sim<-0; ac1=ac2<-0; accept.rate1=accept.rate2<-c()
  start_time <- Sys.time() 

  for(R in 1:simulate){

    print(c(R,beta,sig2,tau2,phi,alpha),digits=2)

#**************************************************************************
#           Conditional sampling of latent spatial effects Hr
#**************************************************************************

if(gibbs=="Yes"){
  Mu.r<-alpha*solve(L,(Ur.c*s.dr))
  a.sda.u<-alpha*s.da*Ua.c
  for(j in 1:m){
    wsr.j<-which.ns.r[[j]]
          #fist column: j'th reference is in the neighborhood of which sampling locations
          #second column: j'th reference is which neighborhood from that sampling location?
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
    
   #dd<-n.L.Ta2+yy/Ta2
   #tau2<-sample(Ta2,1,prob=exp(-dd+mean(dd)))

#**************************************************************************
#                       Update the skewness parameter
#**************************************************************************

   uu<-sum(Ua.c^2)+sum(Ur.c^2); 
   uh<-sum(Ur.c*LH/s.dr)+sum(Ua.c*ep.h)
   v.a<-(uu/sig2+1/c.a)^(-1)

   alpha<-rtruncnorm(1,aa1,aa2,v.a*(uh/sig2+m.a/c.a),sqrt(v.a))
   #alpha<-rnorm(1,v.a*(uh/sig2+m.a/c.a),sqrt(v.a))

#**************************************************************************
#                  Update sigma2: sample latent process variance
#**************************************************************************

    vv<-.5*(alpha^2*uu-2*alpha*uh+sum(LH^2/dr)+sum(ep.h^2))
    sig2<-rtigamma((n+m-1)/2,vv,Ls,Us); 
#    sig2<-sample(Si2,1,prob=dinvgamma(Si2,(n+m)/2-1,vv))

#**************************************************************************
#   Metropolis-Hastings step for  the range parameter
#**************************************************************************

   c.phi<-rnorm(1,phi,tuning[1])
 if(c.phi>Lp & c.phi<Up){

    for(i in 2:m){
      c.br.dr<-br.dr.i(i,c.phi,kappa,Neighbor.r[[i]],Dist.R)
      c.br[[i]]<-c.br.dr$br;    c.dr[i]<-c.br.dr$dr
    }
    c.s.dr<-sqrt(c.dr)
    c.L<-sparseMatrix(i=i.idx.r,j=j.idx.r,x=-unlist(c.br[-1]),dims=c(m,m))
    diag(c.L)<-1

    for(j in 1:n){
     c.ba.da<-ba.da.j(c.phi,kappa,dis.s.r[[j]],Neighbor[[j]],Dist.R)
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
    r.prior<-dtruncnorm(c.phi,a=Lp,b=Up,m.p,v.p)/dtruncnorm(phi,a=Lp,b=Up,m.p,v.p)

    r<-exp(can.loglik-loglik)*r.prior

     if(runif(1,0,1)<r){
       phi<-c.phi; 
       dr<-c.dr; da<-c.da
       s.dr<-c.s.dr; s.da<-c.s.da
       ba<-c.ba; Ba<-c.Ba
       ba.h<-c.ba.h
       L<-c.L;    Q<-t(L)%*%(Diagonal(x=1/dr)%*%L)
       if(gibbs=="No") L.h<-Cholesky(Q+t(Ba)%*%(Diagonal(x=1/da)%*%Ba),perm=FALSE,LDL=FALSE)
       ac1<-ac1+1 
     }
   }
   accept.rate1[R]<-ac1/R

#**************************************************************************
#   Metropolis-Hastings step for  the smoothness parameter
#**************************************************************************

if(Fix.kappa=="No"){
  c.kappa<-rnorm(1,kappa,tuning[2])
  if(c.kappa>Lka & c.kappa<Uka){

    for(i in 2:m){
      c.br.dr<-br.dr.i(i,phi,c.kappa,Neighbor.r[[i]],Dist.R)
      c.br[[i]]<-c.br.dr$br;    c.dr[i]<-c.br.dr$dr
    }
    c.s.dr<-sqrt(c.dr)
    c.L<-sparseMatrix(i=i.idx.r,j=j.idx.r,x=-unlist(c.br[-1]),dims=c(m,m))
    diag(c.L)<-1

    for(j in 1:n){
     c.ba.da<-ba.da.j(phi,c.kappa,dis.s.r[[j]],Neighbor[[j]],Dist.R)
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
    r.prior<-dtruncnorm(c.kappa,a=Lka,b=Uka,m.k,v.k)/dtruncnorm(kappa,a=Lka,b=Uka,m.k,v.k)
    
    r<-exp(can.loglik-loglik)*r.prior

    if(runif(1,0,1)<r){
       kappa<-c.kappa; 
       dr<-c.dr; da<-c.da
       s.dr<-c.s.dr; s.da<-c.s.da
       ba<-c.ba; Ba<-c.Ba
       ba.h<-c.ba.h
       L<-c.L;    Q<-t(L)%*%(Diagonal(x=1/dr)%*%L)
       if(gibbs=="No") L.h<-Cholesky(Q+t(Ba)%*%(Diagonal(x=1/da)%*%Ba),perm=FALSE,LDL=FALSE)
       ac2<-ac2+1
     }
   }  #all
   accept.rate2[R]<-ac2/R
 }

#**************************************************************************
#                       Plot of convergence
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
#                             Save
#**************************************************************************

   if(R>burnin){
	  R1<-R1+1
      if(R1==Break){
	  sim<-sim+1	
	
#**************************************************************************
#                       Save of simulated values of parameters
#**************************************************************************

  D.beta<-rbind(D.beta,beta)
  D.sig<-c(D.sig,sig2)
  D.tau2<-c(D.tau2,tau2)
  D.phi<-c(D.phi,phi)
  D.kappa<-c(D.kappa,kappa)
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
      ba.da.p<-ba.da.j(phi,kappa,dis.s.r.p[[j]],Neighbor.p[[j]],Dist.R)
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


