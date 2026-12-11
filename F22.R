#!/usr/bin/env Rscript
# Nigeria GHS-Panel Wave 5 | F22 | Standalone SAP implementation | v0.3 | 2026-12-11
study <- "F22"
# Public copy omits the private audit targets in record() calls.
# Run from any directory. Each script includes all of its own derivation and validation code.
args <- commandArgs(trailingOnly = TRUE)
test <- identical(args, "--self-test")
if (!test && (length(args) < 3 || args[1] != "--run" || length(args) > 4)) {
  cat("Usage: Rscript study.R --self-test\n",
      "       Rscript study.R --run RELEASE_DIRECTORY NEW_OUTPUT_DIRECTORY [OPTIONAL_STUDY_INPUT]\n")
  quit(status = if (length(args) && !identical(args, "--help")) 2 else 0)
}
if (!requireNamespace("haven", quietly = TRUE)) stop("Install the haven package.")
stopifnot(length(args) != 4 || study %in% c("F07","F15"))
frame <- NULL
psus <- NULL
design_df <- NA_integer_
read_log <- list()
checks <- list()
linkage <- list()
estimates <- list()
record <- function(label, actual, expected = NA_real_) {
  checks[[length(checks)+1L]] <<- data.frame(check=label, observed=actual, audited=expected)
  if (!test && is.finite(expected) && actual != expected)
    stop(sprintf("%s: observed %s, expected %s for v03. Reconcile release or derivation.", label, actual, expected))
}
read_module <- function(name) {
  path <- file.path(input, paste0(name, ".sav"))
  if (!file.exists(path)) stop("Missing input: ", path)
  read_log[[name]] <<- data.frame(file=basename(path), md5=unname(tools::md5sum(path)))
  as.data.frame(haven::read_sav(path, user_na=FALSE))
}
save_table <- function(x, name) write.csv(x, file.path(stage, paste0(name,".csv")), row.names=FALSE, na="")
keys <- function(x, cols) {
  stopifnot(all(cols %in% names(x)), !anyNA(x[cols]))
  do.call(paste, c(unname(as.list(x[cols])), sep="/"))
}
join <- function(x, y, cols, add, label) {
  stopifnot(all(add %in% names(y)), !any(add %in% names(x)))
  left <- keys(x,cols); right <- keys(y,cols)
  if (anyDuplicated(right)) stop(label, ": duplicated source key")
  i <- match(left,right)
  linkage[[length(linkage)+1L]] <<- data.frame(join=label, rows=nrow(x), matched=sum(!is.na(i)), unmatched=sum(is.na(i)))
  for (v in add) x[[v]] <- y[[v]][i]
  x
}
person_key <- c("hhid","indiv")
roster <- function(visit) {
  x <- read_module(paste0("sect1_",visit,"w5"))
  stopifnot(!anyDuplicated(keys(x,person_key)))
  x[x$NEWMEMBER %in% 1 | (x$NEWMEMBER %in% 0 & x$s1q4 %in% 1),,drop=FALSE]
}
binary <- function(x) ifelse(x %in% 1,1,ifelse(x %in% 2,0,NA_real_))
nonneg <- function(x) is.finite(x) & x >= 0
init_frame <- function() {
  cv <- read_module("secta_plantingw5")
  stopifnot(!anyDuplicated(keys(cv,"hhid")))
  f <- cv[is.finite(cv$wt_cross_wave5) & cv$wt_cross_wave5>0,,drop=FALSE]
  f$ps <- keys(f,c("strata","cluster"))
  psus <<- unique(f[c("ps","strata")])
  counts <- table(psus$strata)
  stopifnot(all(counts >= 2))
  design_df <<- nrow(psus) - length(counts)
  record("Positive-weight households",nrow(f))
  record("Original planting PSUs",nrow(psus))
  record("Full-design degrees of freedom",design_df)
  frame <<- f
}
design_fields <- function(x) {
  i <- match(x$hhid,frame$hhid)
  x$w <- frame$wt_cross_wave5[i]
  x$ps <- frame$ps[i]
  x
}

# First-stage Taylor linearisation of weighted domain means. Every original PSU
# receives an influence total, including zero for absent/out-of-domain records.
# Adding influence vectors before computing variance retains paired covariance.
ratio <- function(d, value, domain=TRUE) {
  ok <- rep_len(domain,nrow(d)) %in% TRUE & is.finite(value) & is.finite(d$w)
  stopifnot(length(value)==nrow(d))
  x <- as.numeric(value[ok]); w <- d$w[ok]; p <- d$ps[ok]
  u <- rep(0,nrow(psus)); m <- NA_real_
  if (length(w)) {
    m <- weighted.mean(x,w)
    a <- rowsum(w*(x-m)/sum(w),p,reorder=FALSE)
    u[match(rownames(a),psus$ps)] <- a[,1]
  }
  list(m=m,u=u,rows=which(ok), ps=unique(p), event=unique(p[x!=0]), other=unique(p[x==0]),
       cases=sum(x!=0),hh=unique(d$hhid[ok]))
}
linear_se <- function(u) {
  by_stratum <- split(u, psus$strata)
  sqrt(sum(vapply(by_stratum,function(v) length(v)*var(v),numeric(1))))
}
# For quantitative means, strictly positive observations in two distinct
# PSUs support reporting. A zero observation is not required for amounts.
mean_supported <- function(r) length(r$event)>=2
report <- function(label,r,unit="mean",multiplier=1,ref=NULL,binary_terms=FALSE,flow=FALSE) {
  m <- r$m; u <- r$u
  binary <- unit=="percent" || binary_terms
  supported <- function(z) mean_supported(z) && (!binary || length(z$other)>=2)
  suppressed <- !supported(r)
  boundary_flow <- flow && length(r$rows)>0 && r$m %in% c(0,1)
  if(boundary_flow) suppressed <- FALSE
  allrows <- r$rows; allps <- r$ps; allhh <- r$hh
  if (!is.null(ref)) {
    m <- m-ref$m; u <- u-ref$u
    suppressed <- suppressed || !supported(ref)
    allrows <- union(allrows,ref$rows); allps <- union(allps,ref$ps); allhh <- union(allhh,ref$hh)
  }
  se <- linear_se(u)
  crit <- qt(.975,design_df)
  ci <- c(NA_real_,NA_real_)
  if (is.finite(m) && !suppressed && length(allps)>=2) {
    if (unit=="percent") {
      if (m>0 && m<1) ci <- plogis(qlogis(m)+c(-1,1)*crit*se/(m*(1-m)))
    } else ci <- m+c(-1,1)*crit*se
  }
  estimates[[length(estimates)+1L]] <<- data.frame(measure=label,unit=unit,n=length(allrows),
    households=length(allhh),PSUs=length(allps),nonzero_n=r$cases,nonzero_PSUs=length(r$event),
    zero_PSUs=length(r$other),reference_n=if(is.null(ref)) NA_integer_ else length(ref$rows),
    reference_nonzero_PSUs=if(is.null(ref)) NA_integer_ else length(ref$event),
    reference_zero_PSUs=if(is.null(ref)) NA_integer_ else length(ref$other),
    estimate=if(suppressed) NA_real_ else m*multiplier,lower95=ci[1]*multiplier,upper95=ci[2]*multiplier,
    status=if (!is.finite(m)) "empty domain" else if(suppressed) "sparse; internal counts only" else if(boundary_flow) "observed coverage boundary; interval unavailable" else if(anyNA(ci)) "precision unavailable" else "estimated")
  invisible(r)
}
average <- function(label,d,x,domain=TRUE) report(label,ratio(d,x,domain))
prop <- function(label,d,x,domain=TRUE) report(label,ratio(d,x,domain),"percent",100)
same <- function(a,b) stopifnot(isTRUE(all.equal(as.numeric(a),as.numeric(b),tolerance=1e-9)))
# Optional synthetic cross-check of variance against a separately implemented
# stratified svymean, including PSUs with zero domain contribution.
check_engine <- function() {
  if (!requireNamespace("survey",quietly=TRUE)) stop("Self-test requires the survey package.")
  g <- design_fields(frame); g$v <- seq_len(nrow(g)) %% 5; g$in_domain <- seq_len(nrow(g)) %% 4 != 0 & g$ps != psus$ps[1]
  z <- ratio(g,g$v,g$in_domain)
  des <- survey::svydesign(~cluster,strata=~strata,weights=~w,nest=TRUE,data=g)
  independent <- survey::svymean(~v,subset(des,in_domain))
  same(z$m,coef(independent)); same(linear_se(z$u),survey::SE(independent))
  g$den1 <- as.integer(g$in_domain); g$den2 <- as.integer(g$sector==1)
  g$num1 <- g$v*g$den1; g$num2 <- g$v*g$den2
  gdes <- survey::svydesign(~cluster,strata=~strata,weights=~w,nest=TRUE,data=g)
  totals <- survey::svytotal(~num1+den1+num2+den2,gdes)
  ref <- survey::svycontrast(totals,quote(num1/den1-num2/den2))
  z2 <- ratio(g,g$v,g$den2==1)
  same(z$m-z2$m,coef(ref)); same(linear_se(z$u-z2$u),survey::SE(ref))
  # Exercise the actual reporter, then discard fixture-only report rows.
  prior <- estimates
  on.exit(estimates <<- prior,add=TRUE)
  h <- g[!duplicated(g$ps),]
  amount <- as.numeric(seq_len(nrow(h))==1L)*5
  limited <- average("test sparse amount",h,amount)
  last <- function() tail(estimates,1)[[1]]
  stopifnot(is.na(last()$estimate),is.na(last()$lower95),last()$nonzero_PSUs==1)
  ample <- average("test positive-only amount",h,seq_len(nrow(h)))
  stopifnot(is.finite(last()$estimate),is.finite(last()$upper95),last()$zero_PSUs==0)
  report("test reference arm",ample,ref=limited)
  stopifnot(is.na(last()$estimate))
  prop("test substantive proportion",h,rep(TRUE,nrow(h)))
  stopifnot(is.na(last()$estimate))
  report("test perfect coverage",ratio(h,rep(TRUE,nrow(h))),"percent",100,flow=TRUE)
  stopifnot(last()$estimate==100,is.na(last()$upper95))
  report("test zero coverage",ratio(h,rep(FALSE,nrow(h))),"percent",100,flow=TRUE)
  stopifnot(last()$estimate==0,is.na(last()$lower95))

}

attribute_cover <- function(p,h,type,slots,quarantine=TRUE) {
  insured <- binary(h$s5aq16); flag <- binary(h[[type]])
  H <- ifelse(insured==0,0,flag)
  type_flags <- as.matrix(h[grep("^s5aq17a__",names(h))])
  conflict <- insured %in% 0 & rowSums(type_flags==1,na.rm=TRUE)>0
  if(quarantine) H[conflict] <- NA_real_
  slots_matrix <- as.matrix(h[slots])
  ij <- which(!is.na(slots_matrix),arr.ind=TRUE)
  listed <- paste(h$hhid[ij[,1]],slots_matrix[ij],sep="/")
  pk <- keys(p,person_key)
  badslot <- !(listed %in% pk) | duplicated(listed) | !(H[ij[,1]] %in% 1)
  count <- rowSums(!is.na(slots_matrix))
  size <- tabulate(match(p$hhid,h$hhid),nrow(h))
  bad <- h$hhid %in% h$hhid[ij[badslot,1]] | (H %in% 1 & count==0)
  capped <- H %in% 1 & count==ncol(slots_matrix) & size>count
  i <- match(p$hhid,h$hhid); named <- pk %in% listed
  known <- !is.na(i) & !is.na(H[i]) & !bad[i] & (named | !capped[i])
  M <- ifelse(known,as.integer(named),NA_real_)
  stopifnot(all(M<=H[i],na.rm=TRUE))
  list(H=H[i],M=M,hh=H,listed=length(listed),bad=sum(badslot),conflict_person=conflict[i] %in% TRUE,conflicts=sum(conflict),capped=sum(capped))
}
analyse <- function() {
  p <- design_fields(roster("planting"))
  ins <- read_module("sect5a2_plantingw5"); cv <- read_module("secta_plantingw5")
  cols <- grep("^s5aq(16$|17a__|17b_|17c_)",names(ins),value=TRUE)
  h <- design_fields(join(cv[cv$interview_result %in% 1,"hhid",drop=FALSE],ins,"hhid",cols,"completed households to insurance"))
  health <- attribute_cover(p,h,"s5aq17a__1",paste0("s5aq17b_",1:7))
  life <- attribute_cover(p,h,"s5aq17a__2",paste0("s5aq17c_",1:2))
  # Reconstruct the frozen audit definition and account for every loss
  # under the new rule before releasing estimates on the revised denominator.
  reconcile <- function(current,type,slots,domain,label) {
    legacy <- attribute_cover(p,h,type,slots,quarantine=FALSE)
    old <- is.finite(legacy$M) & is.finite(legacy$H) & domain
    now <- is.finite(current$M) & is.finite(current$H) & domain
    removed <- old & current$conflict_person
    stopifnot(identical(now,old & !removed),
      all(legacy$M[now]==current$M[now]),all(legacy$H[now]==current$H[now]))
    data.frame(outcome=label,legacy=sum(old),removed_by_screen=sum(removed),
      removed_households=length(unique(p$hhid[removed])),revised=sum(now))
  }
  recon_health <- reconcile(health,"s5aq17a__1",paste0("s5aq17b_",1:7),is.finite(p$w),"health, positive design")
  recon_life <- reconcile(life,"s5aq17a__2",paste0("s5aq17c_",1:2),rep(TRUE,nrow(p)),"life, full roster")
  save_table(rbind(recon_health,recon_life),"coverage_reconciliation")
  record("Revised health denominator after screen quarantine",recon_health$revised)
  record("Resolved health members lost solely to screen quarantine",recon_health$removed_by_screen)
  record("Households with negative screen and affirmative insurance type",health$conflicts)
  record("Linked unique health slots",health$listed-health$bad)
  record("Ambiguous health slots",health$bad); record("Potentially capped health lists",health$capped)
  record("Legacy unresolved life coverage, full roster",nrow(p)-recon_life$legacy)
  eligible <- is.finite(health$M) & is.finite(health$H)
  gap <- health$H-health$M
  record("Legacy design-supported health denominator",recon_health$legacy)
  stopifnot(sum(eligible & is.finite(p$w))==recon_health$revised)
  named <- prop("Individual named as covered",p,health$M,eligible)
  proxy <- prop("Lives in a health-insured household",p,health$H,eligible)
  record("Supported named covered members",named$cases)
  record("Named members' original PSUs",length(named$event))
  primary <- report("Primary: household proxy minus individually named",ratio(p,gap,eligible),"percentage points",100,binary_terms=TRUE)
  record("Original PSUs with a positive coverage-attribution gap",length(primary$event))
  same(primary$m,proxy$m-named$m)
  for(i in 0:1) for(j in 0:1) prop(sprintf("Household proxy %d / individual %d",i,j),p,health$H==i & health$M==j,eligible)
  prop("Named among people in health-insured households",p,health$M,health$H %in% 1)
  prop("Households reporting health cover",h,health$hh)
  prop("Individuals named for life cover",p,life$M)
  child <- ratio(p,gap,nonneg(p$s1q6) & p$s1q6<18)
  adult <- ratio(p,gap,nonneg(p$s1q6) & p$s1q6>=18)
  report("Proxy gap in children",child,"percentage points",100,binary_terms=TRUE)
  report("Proxy gap in adults",adult,"percentage points",100,binary_terms=TRUE)
  report("Child minus adult coverage gap",child,"percentage points",100,adult,TRUE)
  sector <- cv$sector[match(p$hhid,cv$hhid)]
  for(j in 1:2) {
    prop(paste("Coverage-attribution gap by sex",c("male","female")[j]),p,gap,eligible & p$s1q2 %in% j)
    prop(paste("Coverage-attribution gap by residence",c("urban","rural")[j]),p,gap,eligible & sector %in% j)
  }
  grouped <- tapply(gap,p$hhid,mean)
  report("Average within-household gap, each household weighted once",ratio(h,as.numeric(grouped[as.character(h$hhid)])),"percentage points",100)
  if(test) {
    people <- data.frame(hhid=1,indiv=1:8)
    slots <- paste0("s5aq17b_",1:7)
    hh <- data.frame(hhid=1,s5aq16=1,s5aq17a__1=1,s5aq17a__3=2)
    for(j in seq_along(slots)) hh[[slots[j]]] <- j
    classify <- function() attribute_cover(people,hh,"s5aq17a__1",slots)
    a <- classify()
    stopifnot(a$capped==1,all(a$M[1:7]==1),is.na(a$M[8]))
    hh[[slots[2]]] <- 1
    stopifnot(classify()$bad>0,all(is.na(classify()$M)))
    hh[[slots[2]]] <- 99
    stopifnot(classify()$bad>0,all(is.na(classify()$M)))
    hh[slots] <- NA_real_
    hh$s5aq17a__1 <- 2
    hh$s5aq17a__3 <- 1
    stopifnot(all(classify()$M==0),all(classify()$H==0))
    hh$s5aq16 <- 2
    a <- classify()
    stopifnot(a$conflicts==1,all(is.na(a$M)),all(is.na(a$H)),is.na(a$hh))
  }
  if(test) stopifnot(recon_health$removed_by_screen==3,recon_health$legacy==recon_health$revised+3,life$capped>0,any(is.na(life$M)),any(health$H==1 & health$M==0))
}

# Standalone fictional fixture. Source records are written to R's temporary
# directory as SPSS files, so self-test exercises the actual reader and joins.
make_fixture <- function() {
  cv <- data.frame(hhid=1:48,cluster=rep(1:8,each=6),strata=rep(1:2,each=24),
    wt_cross_wave5=1+((1:48)%%3)/4,sector=1+(1:48)%%2,interview_result=1,zone=rep(1:2,each=24))
  save_sav <- function(name,x) haven::write_sav(x,file.path(input,paste0(name,".sav")))
  save_sav("secta_plantingw5",cv)
  p <- cv[rep(1:48,each=3),c("hhid","zone","sector")]
  p$indiv <- rep(1:3,48); p$NEWMEMBER <- as.numeric(p$indiv==3); p$s1q4 <- ifelse(p$NEWMEMBER==0,1,NA_real_)
  p$s1q2 <- 1+(p$hhid+p$indiv)%%2; p$s1q6 <- c(34,66,15)[p$indiv]
  p$s1q6[p$hhid==1 & p$indiv==1] <- 14

  save_sav("sect1_plantingw5",p)
  h <- data.frame(hhid=cv$hhid,s5aq16=ifelse(cv$hhid%%3==0,2,1))
  h$s5aq17a__1 <- ifelse(h$s5aq16==2,NA_real_,ifelse(h$hhid%%4==0,2,1))
  h$s5aq17a__2 <- ifelse(h$s5aq16==2,NA_real_,ifelse(h$hhid%%4==0,1,2))
  for(j in 1:7) h[[paste0("s5aq17b_",j)]] <- ifelse(h$s5aq17a__1 %in% 1 & j==1,1,NA_real_)
  for(j in 1:2) h[[paste0("s5aq17c_",j)]] <- ifelse(h$s5aq17a__2 %in% 1,j,NA_real_)
  h$s5aq17a__1[which(h$s5aq16==2)[1]] <- 1
  save_sav("sect5a2_plantingw5",h)
}

run <- function() {
  if(test) {
    input <<- tempfile(paste0(study,"_fictional_")); dir.create(input)
    on.exit(unlink(input,recursive=TRUE),add=TRUE)
    make_fixture()
    destination <- file.path(input,"synthetic_results")
  } else {
    input <<- normalizePath(args[2],mustWork=TRUE)
    if(!dir.exists(input)) stop("Expected a release directory")
    destination <- path.expand(args[3])
  }
  if(file.exists(destination)) stop("Output already exists. Supply a new directory.")
  parent <- dirname(destination)
  if(!dir.exists(parent) && !dir.create(parent,recursive=TRUE)) stop("Cannot create output parent")
  stage <<- tempfile(paste0(".",study,"_"),tmpdir=parent)
  if(!dir.create(stage,mode="0700")) stop("Cannot create staging directory")
  on.exit(if(dir.exists(stage)) unlink(stage,recursive=TRUE),add=TRUE)
  diagnose <- function(e) {
    if (!test) {
      folder <- paste0(destination,"_diagnostics")
      if (file.exists(folder)) folder <- tempfile(paste0(basename(folder),"_"),tmpdir=parent)
      if (dir.create(folder,mode="0700")) {
        message("Failure diagnostics: ",folder)
        if(length(checks)) write.csv(do.call(rbind,checks),file.path(folder,"checks.csv"),row.names=FALSE)
        reconciliation <- file.path(stage,"coverage_reconciliation.csv")
        if(file.exists(reconciliation)) file.copy(reconciliation,folder)
        writeLines(conditionMessage(e),file.path(folder,"failure.txt"))
      }
    }
    stop(conditionMessage(e),call.=FALSE)
  }
  tryCatch({
  init_frame()
  if(test && study!="F42") check_engine()
  analyse()
  },error=diagnose)
  save_table(do.call(rbind,checks),"denominator_checks")
  save_table(do.call(rbind,linkage),"linkage")
  save_table(do.call(rbind,read_log),"input_manifest")
  # Freeze a per-study snapshot of the investigator-maintained history.
  history_path <- Sys.getenv("GHS_STUDY_HISTORY_CSV")
  history <- data.frame(study=study,date_utc="2026-12-11",event="protocol amendment",
    inspection_stage="before primary analysis",detail="Pre-analysis reporting and audit revision",
    basis="Final pre-analysis check",stringsAsFactors=FALSE)
  if (nzchar(history_path)) {
    ledger <- read.csv(history_path,colClasses="character",na.strings=character())
    stopifnot(all(names(history) %in% names(ledger)))
    history <- ledger[ledger$study %in% c(study,"ALL"),names(history),drop=FALSE]
    if(!nrow(history)) stop("Study history contains no entries for ",study)
  }
  save_table(history,"study_history")
  save_table(history[history$event=="deviation",,drop=FALSE],"deviation_log")
  if(length(estimates)) save_table(do.call(rbind,estimates),"survey_estimates")
  writeLines(c(paste("Study",study),"Nigeria GHS-Panel Wave 5 v03",
    paste("Execution time (UTC)",format(Sys.time(),tz="UTC",usetz=TRUE)),
    paste("Synthetic fixture",test),paste("haven",packageVersion("haven")),
    "Outputs are internal aggregate results. Review cells against the provider disclosure rules before release.",
    capture.output(sessionInfo())),file.path(stage,"run_record.txt"))
  if(file.exists(destination) || !file.rename(stage,destination)) stop("Could not commit completed outputs")
  message(if(test) paste(study,"synthetic end-to-end checks passed") else paste("Completed",study,"in",destination))
}
run()
