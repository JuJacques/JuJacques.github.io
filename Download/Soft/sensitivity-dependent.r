## Sensitivity Analysis for Model with Correlated Input ##
#
# Author: 	Julien JACQUES
# Institute:	Laboratoire Painleve, UMR CNRS 8524 & Universite Lille 1 
# 		Modal, INRIA Lille Nord-Europe
# Date: 	March 2011
# License:	GPL v2
##########################################################
library(sensitivity)
library(lhs)

sobol_multi <- function(model,X1,X2,correl=FALSE,nboot=10,plot=TRUE){
# ------------------------------------
# model  : function Y=model(X)
# X1,X2  : 2 matrix Nxp of input variables 
# correl : vector indicating which input are dependant.
# 	   Example : correl=c(1,2,3,4,4,5) indicates that X1, X2, X3 and X5 are independent
# 		     and only X4 and X5 are dependant
#          If correl = FALSE all the inputs are independent
# nboot  : number of boostrap replications
# plot   : if TRUE boxplot represent sensivity indices results
# ------------------------------------
  if (!correl) {correl=1:ncol(X1)}
  p=length(correl)
  uni=unique(correl)
  pm=length(uni)

  index=matrix(0,pm,p)
  for (j in 1:pm){
    tmp=which(correl==uni[j])
    index[j,1:length(tmp)]=tmp
  }
  X1=as.matrix(X1) 
  X2=as.matrix(X2)
  D=array(0,c(nboot,2,pm))
  for (n in 1:nboot){
    X1b=X1;X2b=X2;
    for (j in 1:ncol(X1)){
      indice=sample(1:nrow(X1),replace=TRUE)
      X1b=X1[indice,]
      X2b=X2[indice,] 
    }
    y1b=model(X1b)
    d0=var(y1b)
    m0=mean(y1b)

    for (j in 1:pm){
      X2j=X2b
      X2jT=X1b
      for (jm in 1:(p-sum(index[pm,]==0))){
        X2j[,index[j,jm]]=X1b[,index[j,jm]]
        X2jT[,index[j,jm]]=X2b[,index[j,jm]]
      }
      D[n,1,j]=(mean(y1b * model(X2j))-m0^2) / d0
      D[n,2,j]=1-(mean(y1b * model(X2jT))-m0^2) / d0
    }
  } #nboot
  tmp=colMeans(D)
  res=list(index=tmp,index_sd=sqrt(colMeans(D^2)-tmp^2),correl=correl)
  if (plot) {
    plot(1,0.5,xlim=c(0.5,pm+0.5),ylim=c(0,1),col=0,xlab='multidimensional variables',ylab='sensitivity indices')
    points(1:pm,res$index[1,], pch = 18,col='blue')
    arrows(1:pm,res$index[1,]-res$index_sd[1,],1:pm, res$index[1,]+res$index_sd[1,],code = 3, angle = 75, length = .1,col='blue')
    points(1:pm+.05,res$index[2,], pch = 18,col='red')
    arrows(1:pm+.05,res$index[2,]-res$index_sd[2,],1:pm+.05, res$index[2,]+res$index_sd[2,],code = 3, angle = 75, length = .1,col='red')
    legend("topright",c('first order indices','total indices'),col=c('blue','red'),pch=1)
  }
  return(res)
}

mckay <- function(model,d_lhs,r=20){
# -----------------------------------------------
#  Calcul des indices de sensibilites de 1er ordre
#  via methode de McKay
#  d_lhs : LHS sample of input variables	
#  r : number of replication of  
# -----------------------------------------------
  # replications of the LHS sample
  N=nrow(d_lhs);p=ncol(d_lhs);
  X=matrix(0,r*N,p)
#   X[1:N,]=d_lhs
  for (i in 1:r){
    for (j in 1:p){
      X[(N*(i-1)+1):(N*i),j]=d_lhs[sample(N,N),j]
    }
  }
  # Output computing
  y=model(X)
  m=mean(y)
  v=sum((y-m)^2)
  # Sensitivty Indices computing
  yj=matrix(0,N,1)
  for (j in 1:N){
    yj[j]=mean(y[seq(j,r*N,N)])
  }
  s1=r*sum((yj-m)^2)
  indice=matrix(0,1,p)
  for (i in 1:p){
    Xi=X
    Xi[,i]=rep(X[1:N,i],r) #input X_i is fixed
    yi=model(Xi)
    yij=matrix(0,N,1)
    for (j in 1:N){
      yij[j]=mean(yi[seq(j,r*N,N)])
    }
    s1=r*sum((yij-m)^2)
    indice[i]=(s1-1/r*sum((yi-rep(yj,r))^2))/v
  }
  return(indice)
}

