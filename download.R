# Step 1: the two tables this project analyses. Both are tiny, so they are committed.
#   - kidney stones: Charig et al., BMJ 1986, as tabulated in Julious & Mullee, BMJ 1994 (doi 10.1136/bmj.309.6967.1480). The BMJ and PMC pages
#     are behind a bot check, so the counts are read from Wikipedia's "Simpson's paradox" article, which quotes that table, and each is asserted.
#   - Berkeley 1973 graduate admissions: Bickel, Hammel & O'Connell, Science 1975, as shipped with R (datasets::UCBAdmissions).
#   Rscript download.R   -> data/kidney_stones.csv, data/berkeley.csv, results/pull.json
options(HTTPUserAgent = "research-portfolio (Rishit Raj Mathur)")
dir.create("data", showWarnings = FALSE); dir.create("results", showWarnings = FALSE)

url <- "https://en.wikipedia.org/w/api.php?action=parse&page=Simpson%27s_paradox&prop=wikitext&format=json&formatversion=2"
wikitext <- jsonlite::fromJSON(url)$parse$wikitext
kidney <- data.frame(treatment = rep(c("A", "B"), 2), size = rep(c("small", "large"), each = 2),
                     success = c(81, 234, 192, 55), n = c(87, 270, 263, 80))
for (i in seq_len(nrow(kidney))) stopifnot(grepl(sprintf("%d/%d", kidney$success[i], kidney$n[i]), wikitext, fixed = TRUE))
stopifnot(grepl("273/350", wikitext, fixed = TRUE), grepl("289/350", wikitext, fixed = TRUE))      # the "Both" row: 78% and 83%
write.csv(kidney, "data/kidney_stones.csv", row.names = FALSE)

berkeley <- as.data.frame(UCBAdmissions)                                   # Admit, Gender, Dept, Freq
write.csv(data.frame(dept = berkeley$Dept, gender = berkeley$Gender, admit = berkeley$Admit, applicants = berkeley$Freq), "data/berkeley.csv", row.names = FALSE)

jsonlite::write_json(list(pulled = as.character(Sys.Date()), R = R.version.string, kidney_counts_verified_in = url,
                          kidney_applicants = sum(kidney$n), berkeley_applicants = sum(berkeley$Freq)), "results/pull.json", auto_unbox = TRUE, pretty = TRUE)
cat(readLines("results/pull.json"), sep = "\n")
