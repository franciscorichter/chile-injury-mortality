#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## docs/audit_sections.R — search every composed script for cross-section
##                         variable-capture defects.
##
## WHY THIS EXISTS
## Several scripts in R/ were assembled by concatenating a folder of scripts
## that, in the working repository, each ran as a SEPARATE PROCESS and each
## re-sourced a shared `00_common.R`. Concatenating them into one file removes
## that isolation: if section 6 rebinds a name that section 0 defined and
## section 7 reads, section 7 silently gets the wrong object. That is a real
## defect this repository hit — `R/12_car_bym_models.R` section (7) died with
## "non-positive number of entities" because section (6) had rebound `base` to
## a different table.
##
## WHAT IT FLAGS
## For each `## (n) ...` section of each script, a name is reported when it is
##   (a) READ by the section but never assigned inside it, AND
##   (b) assigned at top level in MORE THAN ONE section of the same file
##       (so which value it holds depends on execution order), AND
##   (c) not a name provided by R/00_setup.R.
## Condition (b) is what separates a genuine capture risk from the two large
## classes of false positive: base/package functions, and bare column names
## used inside dplyr's non-standard evaluation.
##
## PASS 2 — RNG REPRODUCIBILITY
## Separately, every call that consumes randomness is listed with the line of
## the nearest preceding set.seed() in the same file, and any parallel apply is
## flagged. A parallel apply is special: set.seed() does NOT reach forked
## workers, so a draw inside one is not reproducible and, under
## mc.preschedule = TRUE, not even invariant to the core count. The repository
## has exactly one parallel apply (R/25 section 3); all of its randomness is
## drawn in the parent before the fork, which is why it is reproducible.
##
## Usage:  Rscript docs/audit_sections.R
## Exit:   0 if nothing is flagged, 1 otherwise.
## ---------------------------------------------------------------------------

suppressWarnings(suppressPackageStartupMessages(library(codetools)))

root <- normalizePath(file.path(dirname(sub("^--file=", "",
  commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1])), ".."))
files <- sort(list.files(file.path(root, "R"), pattern = "^[0-9].*\\.R$", full.names = TRUE))

SETUP <- c("ROOT","DIR_DATA","DIR_RAW","DIR_DERIVED","DIR_OUT","DIR_FIG","DIR_TAB",
           "DIR_LOG","DIR_MODELS","Y0","Y1","YEARS","CAUSES7","ICD10_RANGES",
           "WHO_STD","AGE_MID5","SUICIDE","SEQ_RED","DIV_COLS","PAL_SEX","PAL_BAND",
           "PAL_CAUSE","INK","SUBTLE","ribbon_fill","DEIS_CSV")

assigned_names <- function(exprs) {
  out <- character()
  walk <- function(e) {
    if (is.call(e)) {
      h <- tryCatch(as.character(e[[1]])[1], error = function(...) "")
      if (h %in% c("<-", "=", "<<-") && length(e) >= 2L) {
        v <- tryCatch(all.vars(e[[2]])[1], error = function(...) NA_character_)
        if (!is.na(v)) out <<- c(out, v)
      }
      if (identical(h, "for") && length(e) >= 2L)
        out <<- c(out, tryCatch(deparse(e[[2]]), error = function(...) character()))
      for (k in seq_along(e)) {
        el <- tryCatch(e[[k]], error = function(...) NULL)
        ## e[[k]] can be the empty symbol (e.g. the blank index in `x[, 1]`);
        ## touching it raises "argument is missing", so skip those.
        skip <- tryCatch(is.name(el) && !nzchar(as.character(el)),
                         error = function(...) TRUE)
        if (!is.null(el) && !isTRUE(skip)) tryCatch(walk(el), error = function(...) invisible(NULL))
      }
    }
  }
  for (e in exprs) walk(e)
  unique(out[!is.na(out)])
}

flagged_total <- 0L
for (f in files) {
  src <- readLines(f, warn = FALSE)
  starts <- grep("^## \\([0-9]+\\)", src)
  if (length(starts) < 2L) next          # not a composed script
  ends <- c(starts[-1] - 2L, length(src))

  secs <- lapply(seq_along(starts), function(i) {
    body <- src[(starts[i] + 1):ends[i]]
    ex <- tryCatch(parse(text = paste(body, collapse = "\n")), error = function(...) NULL)
    if (is.null(ex)) return(NULL)
    fn <- tryCatch(eval(parse(text = paste0("function(){\n", paste(body, collapse = "\n"), "\n}"))),
                   error = function(...) NULL)
    glob <- if (is.null(fn)) character() else codetools::findGlobals(fn, merge = FALSE)$variables
    list(label = trimws(src[starts[i]]), assigned = assigned_names(ex), reads = glob)
  })
  secs <- Filter(Negate(is.null), secs)

  ## names assigned at top level in more than one section
  tab <- table(unlist(lapply(secs, `[[`, "assigned")))
  multi <- names(tab)[tab > 1L]

  hits <- list()
  for (i in seq_along(secs)) {
    inherited <- setdiff(secs[[i]]$reads, secs[[i]]$assigned)
    risky <- setdiff(intersect(inherited, multi), SETUP)
    ## only a risk if some EARLIER section assigns it
    earlier <- unique(unlist(lapply(secs[seq_len(i - 1L)], `[[`, "assigned")))
    risky <- intersect(risky, earlier)
    if (length(risky)) hits[[secs[[i]]$label]] <- risky
  }

  cat(sprintf("\n%-38s %d sections", basename(f), length(secs)))
  if (!length(hits)) {
    cat("  -> clean\n")
  } else {
    cat("  -> FLAGGED\n")
    for (nm in names(hits)) {
      cat(sprintf("   %s\n      captures: %s\n", nm, paste(hits[[nm]], collapse = ", ")))
      flagged_total <- flagged_total + length(hits[[nm]])
    }
  }
}

cat(sprintf("\n%s\ntotal flagged cross-section captures: %d\n", strrep("-", 60), flagged_total))

## ---------------------------------------------------------------------------
## PASS 2 — randomness
## ---------------------------------------------------------------------------
cat(sprintf("\n%s\nRNG AUDIT\n%s\n", strrep("=", 60), strrep("=", 60)))
RNGCALL <- "\\b(sample|runif|rnorm|rbinom|rpois|rnbinom|rexp|mvrnorm|rmvnorm|replicate)\\("
PARALLEL <- "\\b(mclapply|parLapply|parSapply|mcmapply|future_[a-z]+)\\("
rng_bad <- 0L
for (f in sort(list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE))) {
  src <- readLines(f, warn = FALSE)
  code <- grepl("^\\s*#", src)
  hits <- setdiff(grep(RNGCALL, src), which(code))
  pars <- setdiff(grep(PARALLEL, src), which(code))
  if (!length(hits) && !length(pars)) next
  seeds <- grep("set\\.seed\\(", src)
  cat(sprintf("\n%s\n", basename(f)))
  for (h in hits) {
    prior <- seeds[seeds <= h]
    ok <- length(prior) > 0L
    if (!ok) rng_bad <- rng_bad + 1L
    cat(sprintf("  line %-5d %-9s  nearest preceding set.seed: %s\n", h,
                if (ok) "seeded" else "UNSEEDED",
                if (ok) paste0("line ", max(prior)) else "NONE"))
  }
  for (pl in pars)
    cat(sprintf("  line %-5d PARALLEL  -> workers must not draw; verify draws happen in the parent\n", pl))
}
cat(sprintf("\n%s\nunseeded randomness calls: %d\n", strrep("-", 60), rng_bad))

quit(save = "no", status = if (flagged_total > 0L || rng_bad > 0L) 1L else 0L)
