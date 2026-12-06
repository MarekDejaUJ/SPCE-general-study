url <- "https://raw.githubusercontent.com/Mixtape-Sessions/Advanced-DID/main/Exercises/Data/ehec_data.dta"
sha <- "449ba2e38df82c935c7ce78883c9a8768a90fb2e016990841fd96cd5e1523419"
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) > 0) args[1] else "."
raw <- file.path(root, "raw", "ehec_data.dta")
if (!file.exists(raw)) {
  dir.create(dirname(raw), showWarnings = FALSE, recursive = TRUE)
  download.file(url, raw, mode = "wb")
}
got <- digest::digest(file = raw, algo = "sha256")
if (got != sha) stop("checksum of ehec_data.dta: ", got)
d <- haven::read_dta(raw)
d <- data.frame(state = as.integer(d$stfips), year = as.integer(d$year),
                yexp2 = as.numeric(d$yexp2), dins = as.numeric(d$dins))
years <- 2008:2019
states <- sort(unique(d$state))
expyear <- sapply(states, function(s) unique(d$yexp2[d$state == s]))
group <- ifelse(is.na(expyear), "never", ifelse(expyear == 2014, "2014", "later"))
keep <- states[group != "later"]
out <- data.frame(state = keep, treated = as.integer(group[match(keep, states)] == "2014"))
for (y in years) {
  out[[paste0("y", y)]] <- sapply(keep, function(s) {
    v <- d$dins[d$state == s & d$year == y]
    if (length(v) == 1) 100 * v else NA_real_
  })
}
complete <- stats::complete.cases(out)
excluded <- out$state[!complete]
out <- out[complete, ]
dir.create(file.path(root, "results"), showWarnings = FALSE)
write.csv(out, file.path(root, "results", "panel.csv"), row.names = FALSE)
writeLines(c(paste("states", nrow(out)), paste("treated", sum(out$treated)),
             paste("control", sum(out$treated == 0)),
             paste("excluded_missing", paste(excluded, collapse = " "))),
           file.path(root, "results", "panel_counts.txt"))
