# Modern-genome regression, taxonomic blocking and dependence scenarios.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==5)
invisible(Sys.setlocale("LC_COLLATE", "C"))
d <- read.csv(args[1])
cog <- read.csv(args[2])
tax <- read.delim(args[3])
out <- args[4]
mass <- read.delim(args[5])
d$base_pairs <- d$base_pairs/1e6
cog$base_pairs <- cog$base_pairs/1e6
names(d)[names(d)=="KOs_per_genome"] <- "x"
names(cog)[names(cog)=="COGs_per_genome"] <- "x"
parts <- strsplit(tax$Taxonomy[match(d$genome_accession, tax$BinID)], "_", fixed=TRUE)
part <- function(j) vapply(parts, function(x) if(length(x)>=j) x[j] else NA_character_, "")
d$domain <- part(1)
bacteria <- d$domain=="Bacteria"
bac_parts <- strsplit(sub("^Bacteria_","",tax$Taxonomy[match(d$genome_accession,tax$BinID)][bacteria]),"-",fixed=TRUE)
bac <- function(j) vapply(bac_parts,function(x) x[j], "")
d$phylum <- part(3)
d$phylum[bacteria] <- bac(1)
d$order <- part(5)
d$order[bacteria] <- bac(3)
d$order[d$order=="none"] <- paste0("unclassified:",d$phylum[d$order=="none"])
stopifnot(nrow(d)==700, all(d$domain %in% c("Archaea","Bacteria")), !anyNA(d$phylum))
set.seed(2461)
fold <- integer(nrow(d))
ordering <- order(d$x)
for(i in seq(1,nrow(d),by=10)) {
    group <- ordering[i:min(i+9,nrow(d))]
    fold[group] <- sample(seq_along(group))
}
write_tsv <- function(rows, name) {
    write.table(do.call(rbind, rows),file.path(out,paste0(name,".tsv")),sep="\t",
                quote=FALSE,row.names=FALSE,na="")
}
focal <- 1298.25
fit <- function(data,target,model) {
    f <- reformulate("x",target)
    switch(model, loess=loess(f,data=data),
           span50=loess(f,data=data,span=.5),
           span100=loess(f,data=data,span=1),
           linear=lm(f,data=data),
           spline=lm(reformulate("splines::ns(x, df = 4)",target),data=data))
}
summary_rows <- grid_rows <- point_rows <- diagnostics <- propagation <- boot_rows <- bins <- list()
for(target in c("base_pairs","proteins")) {
    modern_lo <- if(target=="base_pairs") 2.49 else 2451
    modern_hi <- if(target=="base_pairs") 2.99 else 2855
    historic <- fit(d,target,"loess")
    cases <- list(
        published=c(1255,focal,1340), constrained_ko=sum(mass$mass[mass$method=="focal" & mass$dependence=="balanced"]*mass$count[mass$method=="focal" & mass$dependence=="balanced"]),
        ml_ko=sum(mass$mass[mass$method=="ml" & mass$dependence=="balanced"]*mass$count[mass$method=="ml" & mass$dependence=="balanced"]),
        published_cog=c(761,790.37,815))
    for(case in names(cases)) {
        mod <- if(case=="published_cog") fit(cog,target,"loess") else historic
        x <- cases[[case]]
        p <- predict(mod,newdata=data.frame(x=x),se=TRUE)
        point_rows[[length(point_rows)+1]] <- data.frame(target,case,x,fit=p$fit,
            mean_lo=p$fit-qnorm(.975)*p$se.fit,mean_hi=p$fit+qnorm(.975)*p$se.fit,residual_sd=p$residual.scale)
    }
    for(domain in c("all","Archaea","Bacteria")) {
        subset <- if(domain=="all") d else d[d$domain==domain,]
        for(model in c("loess","span50","span100","linear","spline")) {
            p <- predict(fit(subset,target,model),newdata=data.frame(x=focal))
            point_rows[[length(point_rows)+1]] <- data.frame(target,case=paste(domain,model,sep="_"),
                x=focal,fit=as.numeric(p),mean_lo=NA,mean_hi=NA,residual_sd=NA)
        }
    }
    for(block in c("stratified_random","order","phylum","domain")) {
        group <- if(block=="stratified_random") fold else paste(d$domain,d[[block]],sep=":")
        for(model in c("loess","linear","spline")) {
            yhat <- se <- rep(NA_real_,nrow(d))
            for(key in unique(group)) {
                test <- group==key
                m <- fit(d[!test,],target,model)
                p <- if(model=="loess") predict(m,newdata=d[test,],se=TRUE) else predict(m,newdata=d[test,],se.fit=TRUE)
                yhat[test] <- p$fit
                se[test] <- p$se.fit
            }
            residual <- d[[target]]-yhat
            for(half_width in c(50,100,150,250,10000)) {
                window <- abs(d$x-focal)<=half_width
                take <- window & is.finite(residual)
                y <- residual[take]
                q <- quantile(y,c(.025,.5,.975))
                p <- as.numeric(predict(fit(d,target,model),newdata=data.frame(x=focal)))
                summary_rows[[length(summary_rows)+1]] <- data.frame(target,block,model,half_width,
                    test_n=sum(window), n=sum(take),groups=length(unique(group[take])),
                    rmse=sqrt(mean(y^2)), mae=mean(abs(y)),bias=mean(y),
                    reference_lo=p+q[1],reference_mid=p+q[2],reference_hi=p+q[3],
                    observed_below=sum(d[[target]][take]<modern_lo),
                    observed_in_headline=sum(d[[target]][take]>=modern_lo & d[[target]][take]<=modern_hi),
                    mean_ci_coverage=mean(abs(y)<=qnorm(.975)*se[take]))
            }
            if(block=="stratified_random" && model=="loess") {
                p <- predict(historic,newdata=data.frame(x=seq(350,2300,10)),se=TRUE)
                q <- quantile(residual[abs(d$x-focal)<=150],c(.025,.975),na.rm=TRUE)
                grid_rows[[target]] <- data.frame(target,x=seq(350,2300,10),fit=p$fit,
                    mean_lo=p$fit-qnorm(.975)*p$se.fit,mean_hi=p$fit+qnorm(.975)*p$se.fit,
                    local_lo=p$fit+q[1],local_hi=p$fit+q[2])
                complete <- is.finite(residual)
                diagnostics[[target]] <- data.frame(target,n=sum(complete),
                    rank_abs_resid_vs_ko=cor(abs(residual[complete]),d$x[complete],method="spearman"),
                    local_sd=sd(residual[complete & abs(d$x-focal)<=150]), global_sd=sd(residual[complete]))
            }
        }
    }
    rank_groups <- sort(unique(paste(d$domain,d$order,sep=":")))
    index_groups <- split(seq_len(nrow(d)),paste(d$domain,d$order,sep=":"))
    set.seed(5239)
    predictions <- replicate(250, {
        ix <- unlist(index_groups[sample(rank_groups,length(rank_groups),replace=TRUE)],use.names=FALSE)
        as.numeric(predict(fit(d[ix,],target,"loess"),newdata=data.frame(x=focal)))
    })
    qi <- quantile(predictions,c(.025,.5,.975),na.rm=TRUE)
    boot_rows[[target]] <- data.frame(target,n=length(predictions),groups=length(rank_groups),
                                     finite=sum(is.finite(predictions)),lo=qi[1],median=qi[2],hi=qi[3])
    b <- cut(d$x,breaks=seq(0,3000,by=100),labels=seq(50,2950,by=100))
    bins[[target]] <- do.call(rbind,lapply(split(d[[target]],b),function(y) {
        data.frame(target,n=length(y),lo=if(length(y)>4) quantile(y,.1) else NA,
                   median=if(length(y)>4) median(y) else NA,hi=if(length(y)>4) quantile(y,.9) else NA)
    }))
    bins[[target]]$x <- row.names(bins[[target]])
    for(method in unique(mass$method)) {
        m <- if(method=="cog") fit(cog,target,"loess") else historic
        for(dependence in unique(mass$dependence)) {
            pm <- mass[mass$method==method & mass$dependence==dependence & mass$mass>0,]
            y <- as.numeric(predict(m,newdata=data.frame(x=pm$count)))
            ok <- is.finite(y)
            covered <- sum(pm$mass[ok])
            mu <- sum(pm$mass[ok]*y[ok])/covered
            propagation[[length(propagation)+1]] <- data.frame(target,method,dependence,
                count_mass_within_training_range=covered, conditional_mean=mu,
                conditional_count_only_sd=sqrt(sum(pm$mass[ok]*(y[ok]-mu)^2)/covered))
        }
    }
}
write_tsv(summary_rows,"genome-cross-validation")
write_tsv(point_rows,"genome-prediction-results")
write_tsv(grid_rows,"genome-regression-grid")
write_tsv(diagnostics,"genome-residual-diagnostics")
write_tsv(boot_rows,"genome-order-bootstrap")
write_tsv(bins,"genome-reference-bins")
write_tsv(propagation,"genome-count-propagation")
