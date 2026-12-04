# Run from the repository root. Example: Rscript --vanilla analysis/compare_optimizer.R Zhengmix
# An optional second argument supplies the cached sce_full_Zhengmix8eq RDS offline.
args <- commandArgs(trailingOnly=TRUE)
dataset <- match.arg(args[1], c("Marker", "Zhengmix"))
marker <- dataset == "Marker"
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})

if (marker) {
  set.seed(1)
  means <- matrix(1, 1000, 1000)
  means[1,] <- 100
  means[1,1:10] <- 20
  means[1,11:20] <- 10
  means[2,667:1000] <- 50
  Y <- matrix(rpois(length(means), means), 1000, 1000)
  dimnames(Y) <- list(as.character(1:1000), as.character(1:1000))
  groups <- rep(c("A","B","C","D"), c(10,10,646,334))
} else {
  suppressPackageStartupMessages({library(SingleCellExperiment); library(Seurat)})
  sce <- if (length(args) > 1L) readRDS(args[2]) else DuoClustering2018::sce_full_Zhengmix8eq()
  groups <- sce$phenoid
  Y <- assay(sce, "counts")
  Y <- Y[rowSums(Y) >= 5,]
  rm(sce)
}

fit_embedding <- function(fitter) {
  set.seed(42)
  fit <- if (marker) fitter(Y, M=20, sigma=10, infer.beta=TRUE) else
    fitter(Y, M=20, max.iter=250, tol=1e-5, sigma=10)
  scores <- fit$scores
  rm(fit)
  gc()
  if (marker) {
    set.seed(42)
    umap <- umap::umap(scores[,1:10])$layout
    clusters <- NULL
  } else {
    obj <- CreateSeuratObject(Y)
    colnames(scores) <- 1:20
    obj[["gbm"]] <- CreateDimReducObject(embeddings=scores, key="GBM_")
    obj <- FindNeighbors(obj, reduction="gbm", dims=1:10)
    obj <- FindClusters(obj)
    clusters <- obj$seurat_clusters
    obj <- RunUMAP(obj, reduction="gbm", dims=1:20, seed.use=42)
    umap <- Embeddings(obj, "umap")
  }
  list(scores=scores, umap=umap, clusters=clusters)
}

# Load both versions in separate environments to isolate their private helpers.
baseline <- new.env()
original <- system2("git", c("show", "a35e142:R/fit.R"), stdout=TRUE)
stopifnot(is.null(attr(original, "status")))
eval(parse(text=original), baseline)
current <- new.env()
sys.source("R/fit.R", current)
a <- fit_embedding(baseline$gbm.sc)
b <- fit_embedding(current$gbm.sc)
labels <- if(marker) as.character(groups) else unname(c(
 "b.cells"="B cell","cd14.monocytes"="CD14 monocyte","cd4.t.helper"="CD4 helper T",
 "cd56.nk"="CD56 NK","memory.t"="Memory T","naive.cytotoxic"="Naive cytotoxic T",
 "naive.t"="Naive T","regulatory.t"="Regulatory T")[as.character(groups)])
stopifnot(!anyNA(labels))
colors <- if(marker) c(A="#CA412F",B="#244FAA",C="#D7AA3C",D="#77878F") else
 c("B cell"="#0067A5","CD14 monocyte"="#B3446C","CD4 helper T"="#E69F00",
   "CD56 NK"="#008977","Memory T"="#783E86","Naive cytotoxic T"="#444F5A",
   "Naive T"="#58A2C9","Regulatory T"="#C65620")
# A rigid alignment makes UMAP panels easier to compare and preserves distances.
center <- function(x) scale(x,center=TRUE,scale=FALSE)
left <- center(a$umap); right <- center(b$umap)
rotation <- svd(crossprod(right,left))
right <- right %*% tcrossprod(rotation$u,rotation$v)
panel <- function(x,title,axes,xlims,ylims){
 d <- data.frame(x=x[,1],y=x[,2],group=factor(labels,levels=names(colors)))
 set.seed(1)
 d <- d[sample.int(nrow(d)),]
 if(marker) d <- d[order(d$group %in% c("A","B")),]
 ggplot(d,aes(x,y,color=group)) + geom_point(size=if(marker) 1 else .67,alpha=.78,stroke=0) +
   scale_colour_manual(values=colors,drop=FALSE) + coord_cartesian(xlim=xlims,ylim=ylims) +
   labs(title=title,x=axes[1],y=axes[2],colour=NULL) +
   theme_minimal(base_size=12) +
   theme(panel.grid.minor=element_blank(),panel.grid.major=element_line(colour="#EBEEF0"),
         plot.title=element_text(face="bold",size=13),legend.position="bottom") +
   guides(colour=guide_legend(nrow=if(marker) 1 else 2,byrow=TRUE,override.aes=list(size=3,alpha=1)))
}
pair <- function(x,y,axes,titles){
 rx <- range(x[,1],y[,1]);ry <- range(x[,2],y[,2])
 list(panel(x,titles[1],axes,rx,ry),panel(y,titles[2],axes,rx,ry))
}
panels <- c(pair(a$scores,b$scores,c("Factor 1","Factor 2"),c("Original fit","Corrected fit")),
            pair(left,right,c("UMAP 1","UMAP 2"),c("Original UMAP","Corrected UMAP")))
fig <- wrap_plots(panels,ncol=2,guides="collect") +
 plot_annotation(title=if(marker) "Single-marker simulation" else "Full Zhengmix8eq",
 subtitle=if(marker) "1,000 cells  |  4 simulated groups  |  UMAP from the first 10 factors" else
                     "3,994 cells  |  8 annotated cell types  |  UMAP from all 20 factors",
 theme=theme(plot.title=element_text(size=20,face="bold"))) & theme(legend.position="bottom")
path <- if(marker) "analysis/limitations/plots/single_marker_optimizer.png" else "analysis/cluster_accuracy/plots/zhengmix_full_optimizer.png"
ggsave(path,fig,width=10,height=8.5,dpi=160,bg="white")
if(marker){
 neighbor <- function(scores){
   d <- as.matrix(dist(scores));diag(d)<-Inf
   tapply(labels[max.col(-d,ties.method="first")]==labels,labels,mean)
 }
 print(rbind(original=neighbor(a$scores[,1:2]),corrected=neighbor(b$scores[,1:2])))
} else {
  ari <- mclust::adjustedRandIndex
  print(rbind(original=c(clusters=nlevels(a$clusters), ARI=ari(groups,a$clusters)),
              corrected=c(clusters=nlevels(b$clusters), ARI=ari(groups,b$clusters))))
  cat("ARI between partitions:", ari(a$clusters,b$clusters), "\n")
}
