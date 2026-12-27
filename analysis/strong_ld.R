script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub("~+~", " ", script, fixed=TRUE))))
for (file in c("load", "analysis_helpers", "simulation_designs"))
    source(file.path(root, "R", paste0(file, ".R")))
opts <- mr_susie_arguments(commandArgs(TRUE))
out <- if (is.null(opts$out)) file.path(root, "results", "strong_ld") else opts$out
if (dir.exists(out) && length(list.files(out, all.files=TRUE, no..=TRUE)))
    stop("Choose an empty output directory.")
dir.create(out, showWarnings=FALSE, recursive=TRUE)
save_table <- function(x, filename) write.csv(x, file.path(out, filename), row.names=FALSE)

design <- jsonlite::read_json(file.path(root, "config", "central_design.json"), simplifyVector=TRUE)
theta <- design$theta
active <- which(theta != 0)
plan <- read.csv(file.path(root, "config", "simulation_evaluation_plan.csv"), stringsAsFactors=FALSE)
jobs <- list(earlier=which(plan$family == "fresh_central"),
             confirmation=which(plan$configuration == "central_gaussian"))
stopifnot(all(lengths(jobs) == 1000L), !anyDuplicated(plan$generation_seed[unlist(jobs)]))
n <- if (is.null(opts$limit)) 1L else if (opts$limit == "all") 1000L else as.integer(opts$limit)
stopifnot(length(n) == 1L, n >= 1L, n <= 1000L)
model <- make_mr_susie(root, file.path(tempdir(), "strong_ld"))
generate <- make_simulation_generator(root, "central")
control <- list(baseline=list(L=20, prior=.5, coverage=.95, purity=.5),
                context=list(kind="simulation", family="broader"))

inverse_check <- function(R) {
    spectrum <- svd(R, nu=0L, nv=0L)$d
    direct <- solve(R)
    c(ratio=min(spectrum)/max(spectrum),
      discarded=sum(spectrum <= sqrt(.Machine$double.eps)*max(spectrum)),
      relative_error=norm(direct - MASS::ginv(R), "F")/norm(direct, "F"))
}
set.seed(169)
U <- chol(design$ld_rho ^ abs(outer(seq_len(design$m), seq_len(design$m), "-")))
inverse <- t(replicate(n, inverse_check(cor(matrix(rnorm(design$n_ref*design$m), ncol=design$m) %*% U))))
save_table(as.data.frame(inverse), "inversion.csv")
print(c(min_ratio=min(inverse[,1]), discarded=sum(inverse[,2]), max_error=max(inverse[,3])))
print(inverse_check(rbind(c(1, 1-1e-10), c(1-1e-10, 1))))

intervals <- function(d, score, id) {
    stopifnot(score$identified, score$selector_converged, score$converged,
              all(apply(d$seZX, 2, function(s) diff(range(s)) == 0)), diff(range(d$se_betaZY)) == 0)
    B <- d$betaZX
    y <- d$betaZY
    R <- d$corr_ref
    s <- sort(unique(as.integer(score$selection$invalid)))
    m <- nrow(B)
    k <- ncol(B)
    T <- chol(R)
    basis <- diag(m)
    selected <- matrix(0, m, m)
    if (length(s)) {
        qrZ <- qr(forwardsolve(t(T), R[,s,drop=FALSE]), tol=1e-10)
        stopifnot(qrZ$rank == length(s))
        basis <- qr.Q(qrZ, complete=TRUE)[,-seq_along(s),drop=FALSE]
        selected[s,s] <- solve(R[s,s,drop=FALSE])
    }
    contrasts <- crossprod(basis, forwardsolve(t(T), cbind(B,y)))
    N <- nrow(contrasts)
    stopifnot(N > k + 1L, N-k == score$residual_df)
    V <- d$sigma_exp * tcrossprod(d$seZX[1,])
    X <- contrasts[,seq_len(k),drop=FALSE]
    Y <- contrasts[,k+1L]
    information <- crossprod(X) - N*V
    beta <- as.numeric(score$beta)
    stopifnot(max(abs(solve(information,crossprod(X,Y))-beta)) < 1e-5)
    residual <- y - as.numeric(B %*% beta)
    precision <- chol2inv(T)
    gradients <- vapply(seq_len(k), function(j) {
        G <- tcrossprod(selected %*% B[,j], selected %*% residual) -
             tcrossprod(precision %*% B[,j], precision %*% residual)
        G <- (G+t(G))/2
        diag(G) <- diag(G) - diag(R %*% G)
        as.numeric(T %*% G %*% t(T))
    }, numeric(m*m))
    influence <- gradients %*% t(solve(information))
    ref_var <- 2*colSums(influence^2)/(design$n_ref-1)
    leave_one_out <- vapply(seq_len(N), function(i) {
        W <- X[-i,,drop=FALSE]
        H <- crossprod(W) - (N-1)*V
        ev <- eigen(H, symmetric=TRUE, only.values=TRUE)$values
        if (min(ev) <= 1e-10*max(1,ev)) stop("Nonpositive information in ",id)
        as.numeric(solve(H,crossprod(W,Y[-i])))
    }, numeric(k))
    jack_var <- (N-1)/N * rowSums((leave_one_out - rowMeans(leave_one_out))^2)
    reduced <- d
    reduced$num_exposures <- length(active)
    reduced$betaZX <- B[,active,drop=FALSE]
    reduced$seZX <- d$seZX[,active,drop=FALSE]
    reduced$sigma_exp <- d$sigma_exp[active,active,drop=FALSE]
    known <- model$fixed_support_profile(reduced, score$selection)
    stopifnot(known$identified)
    radius <- score$critical_95 * cbind(analytic=score$se, reference=sqrt(score$se^2+ref_var),
                                        jackknife=sqrt(jack_var+ref_var))
    radius <- cbind(radius[active,,drop=FALSE], known=known$critical_95*known$se)
    centers <- cbind(matrix(beta[active], nrow=length(active), ncol=3L), known$beta)
    data.frame(dataset=id, exposure=rep(active,4), truth=rep(theta[active],4),
               method=rep(colnames(radius), each=length(active)), center=c(centers),
               lower=c(centers-radius), upper=c(centers+radius))
}

fit_job <- function(i, cohort) {
    job <- plan[i,]
    z <- generate(job$generation_seed)
    z$dat$n1 <- design$n_exposure
    z$dat$n2 <- design$n_estimate
    obs <- model$observed(z$dat, z$select, rep(1/sqrt(design$n_select),design$m),
                          design$n_select, "gaussian", FALSE, n_reference=design$n_ref)
    seed <- if (is.finite(job$fit_seed)) job$fit_seed else job$generation_seed
    retain <- mr_susie_clump(obs$dat)
    set.seed(seed)
    clumped <- mr_susie_capture(function() model$fit_observed(mr_susie_subset_rows(obs,retain), control))
    reason <- if (nzchar(clumped$error)) clumped$error else clumped$result$score$status
    if (startsWith(reason, "system is computationally singular")) reason <- "numerically_singular"
    ok <- isTRUE(clumped$result$point_available)
    diagnostic <- data.frame(dataset=job$job_id, cohort=cohort, retained=length(retain),
        status=reason, available=ok,
        mse=if (ok) mean((clumped$result$point[active]-theta[active])^2) else NA_real_)
    bounds <- NULL
    if (cohort == "confirmation") {
        set.seed(seed)
        full <- model$fit_observed(obs,control)
        bounds <- intervals(obs$dat,full$score,job$job_id)
    }
    list(diagnostic=diagnostic, bounds=bounds)
}
fits <- list()
for (group in names(jobs)) {
    for (j in seq_len(n)) {
        i <- jobs[[group]][j]
        fits[[length(fits)+1L]] <- fit_job(i,group)
        if (j %% 100L == 0L) message(group," ",j," / ",n)
    }
}
clumping <- do.call(rbind,lapply(fits,"[[","diagnostic"))
bounds <- do.call(rbind,lapply(fits,"[[","bounds"))
stopifnot(nrow(bounds) == 4L*n*length(active), all(is.finite(bounds$lower)), all(is.finite(bounds$upper)))
bounds$covered <- with(bounds,lower <= truth & truth <= upper)
bounds$width <- with(bounds,upper-lower)
save_table(clumping,"clumping.csv")
save_table(bounds,"intervals.csv")
print(with(clumping, table(cohort,status)))
print(aggregate(cbind(covered,width) ~ method, bounds, mean))
pairs <- reshape(bounds[,c("dataset","exposure","method","covered")],
                 idvar=c("dataset","exposure"), timevar="method",direction="wide")
print(with(pairs, table(reference=covered.reference, jackknife=covered.jackknife)))
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
