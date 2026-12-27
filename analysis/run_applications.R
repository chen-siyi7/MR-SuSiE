a <- grep('^--file=',commandArgs(),value=TRUE)
root <- normalizePath(file.path(dirname(gsub('~+~',' ',sub('^--file=','',a[1]),fixed=TRUE)),'..'))
source(file.path(root,'R/load.R'))
source(file.path(root,'R/analysis_helpers.R'))
source(file.path(root,'R/comparator_models.R'))
args <- mr_susie_arguments(commandArgs(TRUE))
if(is.null(args[["input"]])&&is.null(args$manifest)) stop('Supply --input=FILE or --manifest=FILE')
if (!is.null(args[["input"]]) && !is.null(args$manifest)) stop("Choose one of --input or --manifest.")
if (!is.null(args[["input"]])) {
  manifest <- data.frame(job_id="example", input_file=args[["input"]],
    n_eff=if (is.null(args$n_eff)) NA_real_ else as.numeric(args$n_eff), configuration="user_input")
} else manifest <- read.csv(args$manifest, stringsAsFactors=FALSE)
required <- c("job_id","input_file","n_eff","configuration")
if (!nrow(manifest) || !all(required %in% names(manifest)) || anyDuplicated(manifest$job_id) ||
    anyNA(manifest$job_id) || any(!grepl("^[[:alnum:]_-][[:alnum:]_.-]*$",manifest$job_id)))
    stop("Check manifest columns and unique job identifiers in docs/data_access.md.")
limit <- if (is.null(args$limit)) 1L else if (args$limit=="all") nrow(manifest) else as.integer(args$limit)
stopifnot(is.finite(limit),limit>=1L)
input <- as.character(manifest$input_file)
if (anyNA(input) || any(!nzchar(input))) stop("An input path is blank.")
if (!is.null(args$input_dir)) input <- file.path(args$input_dir,basename(input))
use_root <- !file.exists(input) & !startsWith(input,"/") & file.exists(file.path(root,input))
input[use_root] <- file.path(root,input[use_root])
expected <- if ("input_sha256" %in% names(manifest)) manifest$input_sha256 else rep(NA_character_,nrow(manifest))
shared <- !is.na(expected) & grepl("^[a-fA-F0-9]{64}$",expected)
for (key in unique(expected[shared])) {
    rows <- which(shared & expected==key)
    found <- rows[file.exists(input[rows])]
    if (length(found)) input[rows[!file.exists(input[rows])]] <- input[found[1L]]
}
manifest$input_file <- input
manifest <- head(manifest,limit)
inputs <- manifest$input_file
missing <- !file.exists(inputs)
if (any(missing)) {
    absent <- unique(basename(inputs[missing]))
    stop("Study inputs are prepared locally. Missing ",sum(missing)," job input(s), starting with ",
         absent[1L],". See docs/data_access.md and analysis/build_panel.R. ",
         "For a public example use --input=examples/joint_strong_0001.json --n_eff=10000 instead of --manifest.",
         call.=FALSE)
}
actual <- vapply(inputs, function(path) digest::digest(file=path,algo="sha256",serialize=FALSE),
                 character(1), USE.NAMES=FALSE)
mismatch <- which(shared[seq_len(nrow(manifest))] & actual!=head(expected,nrow(manifest)))
if (length(mismatch)) {
    msg <- paste(length(mismatch),"input(s) differ from the original file digest. Check panel alignment and ordering.")
    if (identical(args$strict,"true")) stop(msg,call.=FALSE) else warning(msg,call.=FALSE)
}
if (identical(args$check,"true")) {
    message(nrow(manifest)," job(s) ready from ",length(unique(actual))," distinct file digest(s).")
    quit(save="no",status=0L)
}
model <- make_mr_susie(root,file.path(root,"runtime/applications"))
output <- if (is.null(args$out)) file.path(root,"results/applications") else args$out
if (dir.exists(output) && length(list.files(output,all.files=TRUE,no..=TRUE))) stop("Output directory must be empty")
dir.create(output,recursive=TRUE,showWarnings=FALSE)
results <- list()
for(i in seq_len(nrow(manifest))) {
  row <- manifest[i,]
  path <- row$input_file
  index <- if ('application_index' %in% names(row)) as.integer(row$application_index) else if (grepl('^application_[0-9]+$',row$job_id)) as.integer(sub('^application_', '', row$job_id)) else i
  if (!is.null(args$index)) {
    stopifnot(nrow(manifest)==1L)
    index <- as.integer(args$index)
  }
  stopifnot(length(index)==1L,is.finite(index),index>=1L,index<=1000000L)
  draws <- if (index==4L) 50000L else 1000L
  if (!is.null(args$median_iterations)) draws <- as.integer(args$median_iterations)
  stopifnot(is.finite(draws),draws>=2L)
  n_eff <- if(is.na(row$n_eff)) NULL else row$n_eff
  observed <- mr_susie_read_input(path,model,n_eff,TRUE)
  result <- mr_susie_analyze(observed,model,context=list(kind='application',family='application'),
    cohort=row$configuration,dataset=row$job_id,mode='NOME',
    comparators=identical(args$comparators,'true'),seed=601200000L+index*1000L,median_iterations=draws,
    me_sensitivity=identical(args$me,'true'))
  result$application_seed <- 601200000L+index*1000L
  result$median_iterations <- draws
  result$input_sha256 <- actual[i]
  saveRDS(result,file.path(output,paste0(row$job_id,'.rds')))
  results[[i]] <- result$rows
}
write.csv(do.call(rbind,results),file.path(output,'coefficient_results.csv'),row.names=FALSE,na='NA')
writeLines(capture.output(sessionInfo()),file.path(output,'session_info.txt'))
