# Rscript --vanilla check.R /path/to/sleuth_paper_software
# Use the extracted supplement. Only named function definitions are evaluated.
root <- commandArgs(TRUE)[1]
stopifnot(dir.exists(root))
fun <- function(path, name) {
    e <- parse(file=file.path(root,path))
    keep <- vapply(e,function(x) is.call(x) && identical(x[[1]],as.name("<-")) &&
        identical(x[[2]],as.name(name)), logical(1))
    stopifnot(sum(keep)==1)
    eval(e[keep][[1]][[3]],envir=.GlobalEnv)
}
sim <- 'sleuth_paper_analysis/simulation_core/R/simulate_de.R'
truncated_normal <- fun(sim,'truncated_normal')
ind <- fun(sim,'simulate_counts')
corr <- fun(sim,'gfc_same_direction')
cutoff <- eval(formals(ind)$min_magnitude)
stopifnot(cutoff==log(1.5),eval(formals(corr)$min_magnitude)==cutoff)
# Verify the rejection rule by filtering the very same random stream.
set.seed(2017)
a <- truncated_normal(10000,cutoff,sd=eval(formals(ind)$log_fc_sd))
set.seed(2017)
z <- rnorm(50000)
stopifnot(identical(a,head(z[abs(z)>=cutoff],length(a))))
b <- corr(10000,direction=-1)
stopifnot(all(b<=-cutoff))
print(c(min_abs=min(abs(a)), negative=sum(a<0), positive=sum(a>0)))
basic <- fun('sleuth/R/sleuth.R','basic_filter')
edge <- fun('sleuth_paper_analysis/geuvadis/R/benchmark_methods.R','edgeR_filter')
cpm <- edgeR::cpm
out <- do.call(rbind,lapply(c(6,21,100),function(n)
    do.call(rbind,lapply(0:n,function(i) {
       v <- rep(c(5,0),c(i,n-i))
       m <- rbind(signal=v,background=1e6-v)
       data.frame(samples=n, at_threshold=i, sleuth_note_equation_keep=sum(v<5)<0.47*n,
            sleuth_code_keep=basic(v),edgeR_note_code_keep=sum(cpm(m)[1,]>1)>=2,
            edgeR_code_keep=unname(edge(m)[1]))
    }))))
stopifnot(with(out,all(sleuth_code_keep==(at_threshold/samples >= .47))),
          with(out,all(edgeR_code_keep==(at_threshold>=3))))
write.csv(out,'filters.csv',row.names=FALSE)
print(subset(out,samples==6))
