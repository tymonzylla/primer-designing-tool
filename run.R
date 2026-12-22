# Użycie:  Rscript run.R plik.fasta            albo  Rscript run.R NM_002046
# Ze specyficznością (drugi argument to baza):  Rscript run.R NM_002046 NM_001357943
source("R/primer_design.R")
source("R/specificity.R")
argumenty <- commandArgs(trailingOnly = TRUE)
wejscie <- if (length(argumenty)) argumenty[1] else "data/przyklad.fasta"

wynik <- if (length(argumenty) >= 2) {
  zaprojektuj_specyficzne(wejscie, argumenty[2])
} else {
  zaprojektuj_startery(wejscie)
}
if (nrow(wynik)) {
  options(width = 250)
  print(wynik)
  write.csv(wynik, "wyniki.csv", row.names = FALSE)
}
