origs <- list.files("vignettes", pattern = "\\.Rmd\\.orig$",
                    recursive = TRUE, full.names = TRUE)
stopifnot("No .orig files found: check getwd()" = length(origs) > 0)

knit_one <- function(f) {
  old <- setwd(dirname(f))
  on.exit(setwd(old))
  name <- sub("\\.Rmd\\.orig$", "", basename(f))
  message("Knitting ", name)
  knitr::opts_chunk$set(fig.path = paste0(name, "-figures/"), fig.cap = "")
  knitr::knit(basename(f), output = paste0(name, ".Rmd"), envir = new.env())
}

invisible(lapply(origs, knit_one))
