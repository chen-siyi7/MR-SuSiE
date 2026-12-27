script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub("~+~", " ", script, fixed=TRUE))))
source(file.path(root,"R","analysis_helpers.R"))
opt <- mr_susie_arguments(commandArgs(TRUE))
out <- if (is.null(opt$out)) file.path(root,"results","panel_example") else opt$out
if (dir.exists(out) && length(list.files(out, all.files=TRUE,no..=TRUE)))
    stop("Choose an empty output directory.")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
set.seed(169)
m <- 26L
D <- matrix(rbinom(m*503L,2,.3),nrow=m)
colnames(D) <- paste0("dose_",seq_len(ncol(D)))
id <- paste0("v",seq_len(m))
A <- data.frame(variant=id, ref_effect="A", ref_other=c(rep("G",m-1L),"T"), chr=1L,
                pos=seq_len(m)*1e6,D)
X <- cbind(rnorm(m,.08,.025),rnorm(m,.1,.025),rnorm(m,.06,.025))
b <- cbind(X, X %*% c(.2,.1,0)+rnorm(m,0,.01))
g <- data.frame(variant=rep(id,4),trait=rep(c("x1","x2","x3","outcome"),each=m),
                effect_allele="A",other_allele=rep(A$ref_other,4),beta=as.vector(b),se=.005)
swap <- seq(2L,nrow(g),by=2L)
g$effect_allele[swap] <- g$other_allele[swap]
g$other_allele[swap] <- "A"
g$beta[swap] <- -g$beta[swap]
g$other_allele[which(g$variant==id[m-1L]&g$trait=="outcome")] <- "C"
csv <- function(d,file) write.csv(d,file.path(out,file),row.names=FALSE)
csv(A,"reference.csv")
csv(g,"summary.csv")
writeLines(id[1:20],file.path(out,"variants.txt"))
for (study in c("lipids","imaging","proteins")) {
    target <- file.path(out,paste0(study,".rds"))
    cmd <- c(file.path(root,"analysis","build_panel.R"),paste0("--study=",study),
        paste0("--reference=",file.path(out,"reference.csv")),paste0("--summary=",file.path(out,"summary.csv")),
        "--traits=x1,x2,x3",paste0("--out=",target))
    if (study=="lipids") cmd <- c(cmd,paste0("--variants=",file.path(out,"variants.txt")))
    if (study=="imaging") cmd <- c(cmd,"--r2=0.05")
    stopifnot(system2(file.path(R.home("bin"),"Rscript"),shQuote(cmd))==0L)
    d <- readRDS(target)
    ix <- match(d$rsid,id)
    scale <- apply(D[ix,,drop=FALSE],1,sd)
    stopifnot(length(ix)>=3L,all(ix<=m-2L),all(abs(diag(d$corr_ref)-1)<1e-10),
              max(abs(d$betaZX-X[ix,,drop=FALSE]*scale))<1e-12,
              max(abs(d$betaZY-b[ix,4]*scale))<1e-12)
    if (study=="lipids") stopifnot(identical(ix,1:20), max(abs(d$corr_ref-diag(20)))==0)
    if (study=="proteins") stopifnot(abs(d$ld_weight-.01/1.01)<1e-10)
}
message("Panel checks passed. Synthetic files are in ",out)
