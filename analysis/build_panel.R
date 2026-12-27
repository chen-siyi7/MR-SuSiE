script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub("~+~", " ", script, fixed=TRUE))))
source(file.path(root, "R", "analysis_helpers.R"))
opt <- mr_susie_arguments(commandArgs(TRUE))
if (!all(c("summary","reference","out","study","traits") %in% names(opt)))
    stop("Supply --summary, --reference, --out, --study and --traits. See docs/data_access.md.")
study <- match.arg(opt$study, c("lipids","imaging","proteins"))
if (file.exists(opt$out)) stop("Output already exists.")
traits <- strsplit(opt$traits,",",fixed=TRUE)[[1]]
stopifnot(length(traits)>0L, all(nzchar(traits)), !anyDuplicated(traits), !"outcome" %in% traits)
ld_method <- if (is.null(opt$ld)) switch(study, lipids="identity", imaging="raw", proteins="ridge") else opt$ld
stopifnot(ld_method %in% c("raw","identity","shrink","ridge"))
threshold <- if (is.null(opt$r2)) switch(study, imaging=.01, proteins=.05, lipids=1) else as.numeric(opt$r2)
stopifnot(is.finite(threshold), threshold>0, threshold<=1)
read_input <- function(file) read.csv(file, stringsAsFactors=FALSE, check.names=FALSE)
ref <- read_input(opt$reference)
g <- read_input(opt$summary)
stopifnot(all(c("variant","trait","effect_allele","other_allele","beta","se") %in% names(g)),
          all(c("variant","ref_effect","ref_other") %in% names(ref)),
          !anyNA(ref$variant), !anyDuplicated(ref$variant), !anyDuplicated(names(ref)))
dosages <- grep("^dose_",names(ref))
if (length(dosages)<3L) stop("Reference needs one dose_ column per individual.")
G <- as.matrix(ref[,dosages,drop=FALSE])
if (!is.numeric(G) || any(!is.finite(G)) || any(G<0|G>2)) stop("Use complete allele dosages between 0 and 2.")
sdG <- apply(G,1,sd)
a <- toupper(ref$ref_effect)
b <- toupper(ref$ref_other)
eligible <- a %in% c("A","C","G","T") & b %in% c("A","C","G","T") & a!=b &
            !paste0(a,b) %in% c("AT","TA","CG","GC") & sdG>0
g <- g[g$trait %in% c(traits,"outcome") & g$variant %in% ref$variant,,drop=FALSE]
if (anyDuplicated(g[,c("variant","trait")])) stop("Resolve duplicate variant and trait pairs first.")
i <- match(g$variant,ref$variant)
ea <- toupper(g$effect_allele)
oa <- toupper(g$other_allele)
sign <- ifelse(ea==a[i]&oa==b[i],1,ifelse(ea==b[i]&oa==a[i],-1,NA_real_))
ii <- which(eligible[i] & is.finite(sign) & is.finite(g$beta) & is.finite(g$se) & g$se>0)
ij <- cbind(i[ii], match(g$trait[ii],c(traits,"outcome")))
B <- S <- matrix(NA_real_, nrow(ref), length(traits)+1L, dimnames=list(ref$variant,c(traits,"outcome")))
B[ij] <- sign[ii]*g$beta[ii]
S[ij] <- g$se[ii]
z <- abs(B[,traits,drop=FALSE]/S[,traits,drop=FALSE])
cutoff <- if (study=="imaging") 5e-5 else 5e-8
sig <- is.finite(z) & z >= qnorm(cutoff/2, lower.tail=FALSE)
if ("p" %in% names(g)) {
    p <- matrix(NA_real_,nrow(B),ncol(B))
    p[ij] <- g$p[ii]
    p <- p[,seq_along(traits),drop=FALSE]
    if (any(p < 0 | p > 1,na.rm=TRUE)) stop("Invalid association p-value.")
    sig[is.finite(p)] <- p[is.finite(p)]<=cutoff
}
score <- apply(replace(z,!is.finite(z),-Inf),1,max)
ok <- eligible & is.finite(B[,"outcome"])
complete <- function(j,labels) j[complete.cases(B[j,labels,drop=FALSE])]
if (!is.null(opt$variants)) {
    ids <- readLines(opt$variants,warn=FALSE)
    keep <- match(ids,ref$variant)
    if (!length(ids) || anyNA(keep) || anyDuplicated(ids) || !all(ok[keep]) ||
        length(complete(keep,traits))!=length(keep)) stop("The requested panel cannot be aligned completely.")
} else {
    if (study=="lipids") stop("Specify --variants for the preselected lipid panel.")
    candidates <- which(ok & rowSums(sig)>0L)
    if (study=="imaging") candidates <- complete(candidates,traits)
    if (!length(candidates)) stop("No eligible exposure instruments.")
    local <- !is.null(opt$window_mb)
    if (local) stopifnot(all(c("chr","pos") %in% names(ref)), all(complete.cases(ref[c("chr","pos")])),
                         is.finite(as.numeric(opt$window_mb)), as.numeric(opt$window_mb)>0)
    candidates <- candidates[order(-score[candidates],candidates)]
    keep <- integer()
    while (length(candidates)) {
        j <- candidates[1L]
        keep <- c(keep,j)
        candidates <- candidates[-1L]
        if (!length(candidates)) break
        compare <- if (local) which(ref$chr[candidates]==ref$chr[j] &
            abs(ref$pos[candidates]-ref$pos[j]) <= 1e6*as.numeric(opt$window_mb)) else seq_along(candidates)
        if (length(compare)) {
            high <- as.numeric(cor(G[j,],t(G[candidates[compare],,drop=FALSE])))^2 > threshold + 1e-12
            if (any(high)) candidates <- candidates[-compare[high]]
        }
    }
    keep <- sort(keep)
    if (study=="proteins") {
        traits <- traits[colSums(sig[keep,,drop=FALSE])>=3L]
        if (!length(traits)) stop("No proteins reached three instruments.")
        keep <- complete(keep,traits)
        traits <- traits[colSums(sig[keep,traits,drop=FALSE])>=3L]
        if (!length(traits)) stop("No proteins retained three instruments in complete rows.")
        keep <- keep[rowSums(sig[keep,traits,drop=FALSE])>0L]
    }
}
if (length(keep)<2L) stop("Fewer than two aligned variants.")
R <- cor(t(G[keep,,drop=FALSE]))
lambda <- switch(ld_method,raw=0,identity=1,ridge=.01/1.01,shrink={
    n <- as.numeric(opt$n_eff)
    stopifnot(length(n)==1L,is.finite(n),n>2)
    as.numeric(susieR::estimate_s_rss(B[keep,"outcome"]/S[keep,"outcome"],R,n,method="null-mle"))
})
stopifnot(length(lambda)==1L,is.finite(lambda),lambda>=0,lambda<=1)
R <- (1-lambda)*R+lambda*diag(length(keep))
sigma <- diag(length(traits))
if (!is.null(opt$sigma)) {
    C <- as.matrix(read.csv(opt$sigma,row.names=1,check.names=FALSE))
    sigma <- C[traits,traits,drop=FALSE]
    stopifnot(all(is.finite(sigma)),isSymmetric(sigma),all(abs(diag(sigma)-1)<1e-8),
              min(eigen(sigma,symmetric=TRUE,only.values=TRUE)$values) >= -1e-8)
}
scale <- sdG[keep]
panel <- list(m=length(keep),num_exposures=length(traits),betaZX=B[keep,traits,drop=FALSE]*scale,
              seZX=S[keep,traits,drop=FALSE]*scale,betaZY=B[keep,"outcome"]*scale,
              se_betaZY=S[keep,"outcome"]*scale,corr_in=R,corr_ref=R,sigma_exp=sigma,
              overlap=0,rsid=ref$variant[keep],traits=traits,reference_dosage_sd=scale,
              reference_size=ncol(G),ld_weight=lambda)
saveRDS(panel,opt$out)
message(length(keep)," variants, ",length(traits)," exposures, LD weight ",signif(lambda,9))
