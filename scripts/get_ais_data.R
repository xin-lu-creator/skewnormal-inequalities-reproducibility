# File: get_ais_data.R
# Author: Xin Lu
# Date: 2026-11-28
# Description: Export the published AIS observations locally from the R package DAAG.

if (!requireNamespace("DAAG", quietly = TRUE)) {
  stop("Install the DAAG package in R: install.packages('DAAG')")
}
if (as.character(utils::packageVersion("DAAG")) != "1.25.7") {
  warning("This reproduction was prepared with DAAG 1.25.7; a different version must pass the fingerprint check.")
}
data("ais", package = "DAAG")
if (!exists("ais", inherits = FALSE)) stop("DAAG::ais was not loaded")
stopifnot(nrow(ais) == 202, all(c("pcBfat", "sex") %in% names(ais)))
rows <- data.frame(pcBfat = ais$pcBfat, sex = as.character(ais$sex))
stopifnot(sum(rows$sex == "f") == 100L, sum(rows$sex == "m") == 102L)
if (!dir.exists("data")) stop("Run this script from the repository root")
utils::write.table(rows, file = "data/ais.csv", sep = ",", row.names = FALSE,
                   col.names = TRUE, quote = FALSE, na = "")
cat("Exported 202 AIS records to data/ais.csv (local, excluded from Git).\n")
