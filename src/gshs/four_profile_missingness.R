#!/usr/bin/env Rscript
# Four-profile GSHS analysis and missingness audit.
# Run from repository root after placing authorized WHO .dta files in data/raw/gshs.
# Requires: haven, survey, dplyr, readr, purrr, tibble, stringr.
suppressPackageStartupMessages({
  library(haven); library(survey); library(dplyr); library(readr)
  library(purrr); library(tibble); library(stringr)
})
options(survey.lonely.psu = "adjust")
raw_dir <- "data/raw/gshs"
out_dir <- "results/gshs_four_profile"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
files <- list.files(raw_dir, pattern = "\\.dta$", full.names = TRUE)
if (!length(files)) stop("No .dta files found in data/raw/gshs. Raw microdata are not stored in GitHub.")

# Harmonized core-item mapping used in the existing Python analysis.
source_map <- c(q1="de_age", q2="de_sex", q6="db_hungry", q49="pa_days",
         q50="pa_toschool", q51="pa_pe", q22="mh_lonely", q27="mh_friends",
         q54="pf_studentkind", weight="weight", stratum="stratum", psu="psu")
required <- names(source_map)
valid_ranges <- list(q1=3:7, q2=1:2, q6=1:5, q49=1:8, q50=1:8,
                     q51=1:6, q22=1:5, q27=1:4, q54=1:5)

clean_one <- function(path) {
  d <- read_dta(path)
  names(d) <- tolower(names(d))
  # Accept either source question names or previously harmonized names.
  for (nm in names(source_map)) {
    src <- unname(source_map[[nm]])
    if (!nm %in% names(d) && src %in% names(d)) names(d)[names(d)==src] <- nm
  }
  miss <- setdiff(required, names(d))
  if (length(miss)) stop(basename(path), ": missing fields: ", paste(miss, collapse=", "))
  d <- as.data.frame(d[, required])
  for (v in names(valid_ranges)) {
    z <- suppressWarnings(as.numeric(d[[v]]))
    z[!z %in% valid_ranges[[v]]] <- NA_real_
    d[[v]] <- z
  }
  d$weight <- suppressWarnings(as.numeric(d$weight))
  d$psu <- as.factor(d$psu); d$stratum <- as.factor(d$stratum)
  d$survey_id <- tools::file_path_sans_ext(basename(path))
  d
}

fit_one <- function(d) {
  # Exposures: >=1 day/week vs 0 days. q50/q51 valid codes 2:8 correspond to 1:7 days.
  d <- d %>% mutate(
    pe = as.integer(q51 >= 2),
    travel = as.integer(q50 >= 2),
    profile = factor(case_when(
      pe==1 & travel==1 ~ "both",
      pe==1 & travel==0 ~ "pe_only",
      pe==0 & travel==1 ~ "travel_only",
      is.na(pe) | is.na(travel) ~ NA_character_,
      TRUE ~ "neither"
    ), levels=c("neither","pe_only","travel_only","both")),
    friends3 = as.integer(q27 == 4),
    frequent_lonely = as.integer(q22 >= 4),
    joint_favorable = as.integer(friends3==1 & frequent_lonely==0),
    age = factor(q1), sex=factor(q2), hunger=factor(q6), mvpa=factor(q49)
  )
  # Missingness audit uses exposure classification where both exposure items are observed.
  observed_exposure <- !is.na(d$pe) & !is.na(d$travel)
  miss_vars <- c("q1","q2","q6","q49","q22","q27","q54","weight","stratum","psu")
  miss_tbl <- map_dfr(miss_vars, function(v) {
    tibble(variable=v, n_observed=sum(!is.na(d[[v]])),
           n_missing=sum(is.na(d[[v]])),
           missing_pct=100*mean(is.na(d[[v]])))
  })
  miss_by_profile <- d[observed_exposure,] %>%
    group_by(profile) %>%
    summarise(n=n(), across(all_of(miss_vars), ~mean(is.na(.x))*100,
                            .names="missing_pct_{.col}"), .groups="drop")
  # Complete-case analytic set; retain design fields and all model covariates.
  # Primary model does not adjust for total MVPA: it may partly lie downstream
  # of PE and active commuting. MVPA-adjusted models belong in sensitivity analysis.
  ccvars <- c("pe","travel","friends3","frequent_lonely","joint_favorable",
              "age","sex","hunger","weight","stratum","psu")
  a <- d[complete.cases(d[,ccvars]) & d$weight>0,]
  if (nrow(a)<100 || nlevels(droplevels(a$profile))<4) {
    return(list(missing=miss_tbl, miss_profile=miss_by_profile,
                estimates=tibble(), audit=tibble(survey_id=unique(d$survey_id),
                raw_n=nrow(d), complete_n=nrow(a), reason="insufficient complete cases or missing profile")))
  }
  a$stratum <- droplevels(a$stratum); a$psu <- droplevels(a$psu)
  des <- svydesign(ids=~psu, strata=~stratum, weights=~weight,
                   data=a, nest=TRUE)
  outcomes <- c("friends3","frequent_lonely","joint_favorable")
  # LPM coefficients are adjusted risk differences (percentage points after x100).
  est <- map_dfr(outcomes, function(y) {
    form <- as.formula(paste(y, "~ pe * travel + age + sex + hunger"))
    mod <- tryCatch(svyglm(form, design=des, family=gaussian()), error=function(e) NULL)
    if (is.null(mod)) return(tibble())
    b <- coef(mod); V <- vcov(mod); nm <- names(b)
    intname <- nm[grepl("pe:travel|travel:pe", nm)]
    get_contrast <- function(label, weights) {
      L <- setNames(rep(0,length(b)),nm)
      for (k in names(weights)) if (k %in% nm) L[k] <- weights[[k]]
      if (!length(intname)) return(tibble())
      if ("pe:travel" %in% intname) int <- "pe:travel" else int <- intname[1]
      if ("pe" %in% nm && "travel" %in% nm) {
        if (label=="pe_only_vs_neither") L["pe"] <- 1
        if (label=="travel_only_vs_neither") L["travel"] <- 1
        if (label=="both_vs_neither") {L["pe"]<-1; L["travel"]<-1; L[int]<-1}
        if (label=="additive_interaction") L[int] <- 1
        if (label=="both_vs_pe_only") {L["travel"]<-1; L[int]<-1}
        if (label=="both_vs_travel_only") {L["pe"]<-1; L[int]<-1}
      }
      estv <- sum(L*b); sev <- sqrt(as.numeric(t(L)%*%V%*%L))
      dfr <- tryCatch(degf(des), error=function(e) Inf)
      crit <- if (is.finite(dfr) && dfr > 0) qt(.975, dfr) else qnorm(.975)
      pv <- if (is.finite(dfr) && dfr > 0) 2*pt(-abs(estv/sev), df=dfr) else 2*pnorm(-abs(estv/sev))
      tibble(outcome=y, contrast=label, estimate_pp=100*estv,
             se_pp=100*sev, ci_low=100*(estv-crit*sev),
             ci_high=100*(estv+crit*sev), p_value=pv, design_df=dfr)
    }
    bind_rows(lapply(c("pe_only_vs_neither","travel_only_vs_neither",
                       "both_vs_neither","additive_interaction",
                       "both_vs_pe_only","both_vs_travel_only"),
                     function(z) get_contrast(z, numeric())))
  })
  audit <- tibble(survey_id=unique(d$survey_id), raw_n=nrow(d),
                  complete_n=nrow(a), complete_pct=100*nrow(a)/nrow(d),
                  psu_n=n_distinct(interaction(a$stratum,a$psu)),
                  strata_n=n_distinct(a$stratum),
                  singleton_strata=sum(table(a$stratum)==1),
                  both_n=sum(a$profile=="both"), pe_only_n=sum(a$profile=="pe_only"),
                  travel_only_n=sum(a$profile=="travel_only"), neither_n=sum(a$profile=="neither"))
  list(missing=miss_tbl, miss_profile=miss_by_profile, estimates=est, audit=audit)
}

res <- purrr::map(files, function(f) {
  message("Processing ", basename(f))
  tryCatch(fit_one(clean_one(f)), error=function(e) {
    warning(basename(f), ": ", conditionMessage(e))
    list(missing=tibble(), miss_profile=tibble(), estimates=tibble(),
         audit=tibble(survey_id=tools::file_path_sans_ext(basename(f)), error=conditionMessage(e)))
  })
})
names(res) <- purrr::map_chr(files, ~tools::file_path_sans_ext(basename(.x)))
write_csv(map_dfr(res, "missing", .id="survey_id"), file.path(out_dir,"missingness_overall.csv"))
write_csv(map_dfr(res, "miss_profile", .id="survey_id"), file.path(out_dir,"missingness_by_profile.csv"))
write_csv(map_dfr(res, "estimates", .id="survey_id"), file.path(out_dir,"country_estimates.csv"))
write_csv(map_dfr(res, "audit", .id="survey_id"), file.path(out_dir,"sample_audit.csv"))

# Equal-survey summaries: each country/territory contributes one estimate.
pooled <- map_dfr(c("friends3","frequent_lonely","joint_favorable"),
  function(y) map_dfr(c("pe_only_vs_neither","travel_only_vs_neither",
                        "both_vs_neither","additive_interaction",
                        "both_vs_pe_only","both_vs_travel_only"), function(cc) {
    z <- map_dfr(res, "estimates", .id="survey_id") %>%
      filter(outcome==y, contrast==cc, is.finite(estimate_pp))
    n <- nrow(z)
    if (n<2) return(tibble(outcome=y,contrast=cc,surveys=n))
    m <- mean(z$estimate_pp); se <- sd(z$estimate_pp)/sqrt(n)
    crit <- qt(.975,n-1)
    tibble(outcome=y,contrast=cc,surveys=n,equal_survey_mean_pp=m,
           ci_low=m-crit*se,ci_high=m+crit*se,
           positive_surveys=sum(z$estimate_pp>0))
  }))
write_csv(pooled,file.path(out_dir,"equal_survey_summary.csv"))
message("Completed. Outputs saved to ",out_dir)
