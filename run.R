# Użycie:  Rscript run.R plik.fasta     albo     Rscript run.R NM_002046
source("R/primer_design.R")
argumenty <- commandArgs(trailingOnly = TRUE)
wejscie <- if (length(argumenty)) argumenty[1] else "data/przyklad.fasta"

wynik <- zaprojektuj_startery(wejscie)
if (nrow(wynik)) {
  options(width = 200)
  print(wynik)
  write.csv(wynik, "wyniki.csv", row.names = FALSE)
}
