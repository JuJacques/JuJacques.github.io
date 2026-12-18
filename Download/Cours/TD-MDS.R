# ==== MDS avec Airline data ====
library(cluster.datasets)
data(airline.distances.1966)

D=airline.distances.1966[,-1]

loc <- cmdscale(D)
par(mfrow=c(1,2))
plot(loc,type="n")
text(loc,labels=colnames(D))

library(MASS)
loc.sam=sammon(as.matrix(D),trace=F)
plot(loc.sam$points,type="n")
text(loc.sam$points,labels=colnames(D))

# ==== Kruskall MDS avec données Letter ====
# on commence par créer une matrice de dissimilarité
# en donnant la valeur 100-nombre de confusions
D=rbind(c(0,95,88,98,98,98,91,99),
        c(95,0,98,96,97,96,80,95),
        c(88,98,0,97,98,99,91,98),
        c(98,96,97,0,81,82,99,95),
        c(98,97,98,81,0,84,98,82),
        c(98,96,99,82,84,0,92,87),
        c(91,80,91,99,98,92,0,96),
        c(99,95,98,95,82,87,96,0))
letter=c("C","D","G","H","M","N","Q","W")
colnames(D)=letter
rownames(D)=letter
loc=isoMDS(D)
par(mfrow=c(1,1))
plot(loc$points,type="n")
text(loc$points,labels=letter)

# ==== Données MNIST ====
load("MNIST.Rdata")
x=train$x[1:1000,]
y=train$y[1:1000]

par(mfrow=c(2,3))

loc <- cmdscale(dist(x))
plot(loc,type="n",main="Classical MDS")
text(loc,labels=y,col=y)
 
library(MASS)
loc=sammon(dist(x),trace=F)
plot(loc$points,type="n",main="Sammon MDS")
text(loc$points,labels=y,col=y)


library(Rtsne)
loc <- Rtsne(dist(x),pca=FALSE,perplexity=10,theta=0.0)
plot(loc$Y,type="n",main="TSNE")
text(loc$Y,labels=y,col=y)

library(FactoMineR)
res.pca <- PCA(x,graph = F)
plot(res.pca$ind$coord[,1:2],type="n",main="PCA")
text(res.pca$ind$coord[,1:2],col=y,labels=y)

library(FactoMineR)
res.pca <- PCA(x,scale.unit = F, graph = F)
plot(res.pca$ind$coord[,1:2],type="n",main="non-normed PCA")
text(res.pca$ind$coord[,1:2],col=y,labels=y)

library(umap)
res.umap = umap(x)
plot(res.umap$layout,type="n",main="UMAP")
text(res.umap$layout,col=y,labels=y)

