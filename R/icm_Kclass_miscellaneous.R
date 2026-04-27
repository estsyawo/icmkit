#==========================================================================================>
#' Martingale Difference Divergence
#'
#' \code{MDD} computes the Martingale Difference Divergence between univariate U and
#' possibly multivariate Z. The MDD measures the mean dependence of U on Z.
#'
#' @param U the univariate variable
#' @param Z the possibly multivariate conditioning variable
#' @return the MDD coefficient
#'
#' @importFrom stats dist
#'
#' @examples
#' set.seed(12); X = rnorm(200); MDD(X,abs(X)); MDD(abs(X),X)
#' @export
MDD<- function(U,Z){
  n = length(U)
  U = U - mean(U); Z=as.matrix(Z)
  if(nrow(Z)!=n){Z=t(Z)}
  A = tcrossprod(U)
  if (!(is.matrix(Z) && isSymmetric(Z) && all(c(n, n) == dim(Z)))) {
    Z = as.matrix(dist(Z))
  }
  if(!all(n==c(dim(A),dim(Z)))){stop("mismatch in dimensions")}
  -sum(A*Z)/n^2
}
#==========================================================================================>


#==========================================================================================>
#' Martingale Difference Divergence Matrix
#'
#' \code{MDDM} computes the Martingale Difference Divergence Matrix between multivariate U and
#' possibly multivariate Z of Lee & Shao 2018.
#'
#' @param U the multivariate variable
#' @param Z the possibly multivariate conditioning variable. One can also directly supply
#' an n x n distance matrix
#' @return the MDDM matrix
#'
#' @importFrom stats dist
#'
#' @examples
#' set.seed(12); U = rnorm(50); U=cbind(U,abs(U)); MDDM(U,2*pnorm(U[,1]))
#' MDDM(U,as.matrix(dist(2*pnorm(U[,1]))))
#' @export
MDDM<- function(U,Z){
  U = as.matrix(U); ncU=ncol(U); Z = as.matrix(Z)
  if(ncU<=1){stop("U must be multivariate.")}
  U = center_columns(U)
  if(ncol(Z)!=nrow(Z)){Z=as.matrix(dist(Z))}
  -crossprod(U,Z)%*%U/(nrow(U)^2)
}
#==========================================================================================>


#==========================================================================================>
#' Mammen's Wild Bootstrap Weights
#'
#' \code{wmat.mammen} generates Mammen's two-point weight for the wild bootstrap.
#'
#' @param n sample size
#' @param B number of wild bootstrap samples.
#' @param seed seed for reproducibility.
#' @param cluster vector of length n with cluster ids if cluster-robust wild-bootstrap is
#'  used
#' @return an n by B matrix of two-point weights
#'
#' @export

wmat.mammen<- function(n,B=200,seed=NULL,cluster=NULL){
  if(!is.null(seed)) {set.seed(seed = seed)}
  p = (sqrt(5)+1)/(2*sqrt(5))
  a = -(sqrt(5)-1)/2; b = (sqrt(5)+1)/2
  if(!is.null(cluster)){uclus=unique(cluster);nC=length(uclus)
  wmat = matrix(NA,n,B)
  m=matrix(sample(c(a,b),nC*B,replace = TRUE,prob = c(p,1-p)),nrow = nC,ncol = B)
  for(j in 1:nC){idj = which(cluster==uclus[j])
  wmat[idj,]=m[rep(j,length(idj)),]
  }
  }else{
    wmat=matrix(sample(c(a,b),n*B,replace = TRUE,prob = c(p,1-p)),nrow = n,ncol = B)}
  wmat
}
#==========================================================================================>


#==========================================================================================>
#' Generic k-class estimator
#'
#' \code{kClassIVreg.fit} runs a generic linear IV model of the k-Class
#'
#' @param Y outcome variable
#' @param X matrix of covariates.
#' @param Z matrix of instruments. Defaults to \code{X}.
#' @param method method of the k-class to implement. Defaults to "JIVE".
#' @param vctype type of sandwich covariance matrix (see \link[sandwich]{vcovHC})
#' @param cluster vector of length \eqn{n} with cluster assignments of observations.
#' @param weights a vector of length \eqn{n} of weights for observations
#'
#' @return an IV regression object which also contains coefficients, standard errors, etc.
#' @details Available methods in the k-Class include
#' \describe{
#' \item{"JIVE"}{The Jackknife IV of Angrist et al. 1999}
#' \item{"LIML"}{Limited Maximum Likelihood}
#' \item{"HLIM"}{The Jackknife Limited Maximum Likelihood of Hausman et al. 2012}
#' \item{"HFUL"}{The heteroskedasticity robust version of the Fuller (1977) estimator}
#' }

#' @importFrom sandwich vcovHC
#' @importFrom ivreg ivreg
#'
#' @examples
#' ## Generate data and run MMD regression
#' n=200; set.seed(12); X = rnorm(n); er = rchisq(n,df=1)-1; Z=X
#' Z=cbind(Z,Z^2,Z^3,Z^4);X=scale(abs(X))+er/sqrt(2); Y=X+er
#' summary(kClassIVreg.fit(Y=Y,X=X,Z=Z))
#' summary(ivreg::ivreg(formula = Y ~ X | Z)) #compare to conventional IV regression
#' @export

kClassIVreg.fit = function(Y,X,Z,method="JIVE",vctype="HC3",cluster=NULL,weights=NULL){
  n=length(Y);Z = as.matrix(Z) #in case Z is already an appropriate kernel matrix
  X=as.matrix(X) #the design matrix

  if(!(ncol(Z)==nrow(Z)&isSymmetric(Z))){
    ZtZ_inv <- safe_solve(crossprod(Z), "The k-class instrument cross-product matrix")
    Mz = Z %*% ZtZ_inv %*% t(Z)
    if(method=="JIVE"){diag(Mz)=0 #Jackknife IV
    }else if(method %in% c("LIML", "HLIM", "HFUL")){#Limited Information Maximum Likelihood
      Ystar = as.matrix(cbind(Y,1,X))
      Ystar_inv <- safe_solve(crossprod(Ystar), "The k-class augmented regressor cross-product matrix")
      eig_min <- min(Re(eigen(Ystar_inv %*% (crossprod(Ystar,Mz) %*% Ystar), only.values = TRUE)$values))
      if(method=="LIML"){
        diag(Mz)=diag(Mz)-eig_min
      }else if(method=="HLIM"){
        diag(Mz)=-eig_min
      }else if(method=="HFUL"){
        lam=eig_min
        diag(Mz)=- (lam-(1-lam)/n)/(1-(1-lam)/n)
      }
    }else{stop("The method ",method," is unavailable.\n")}
  }else{Mz=Z}

  Zhat = Mz%*%X/n
  obj=ivreg::ivreg(Y~X|as.matrix(Zhat),x=TRUE,y=TRUE,weights = weights); obj$Z=Z
  obj$estimator_weights = weights
  if(is.null(cluster)){
    obj$vcovHC=sandwich::vcovHC(obj,type=vctype)
  }else{
    obj$vcovHC=sandwich::vcovCL(obj,cluster = cluster)
  }
  obj$HC_Std.Err=sqrt(diag(obj$vcovHC))
  class(obj)=c(class(obj),"KClass",method)
  obj
}
#==========================================================================================>
