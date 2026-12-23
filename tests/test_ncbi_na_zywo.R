# Test na prawdziwym NCBI (wymaga internetu). Uruchom z głównego folderu:  Rscript tests/test_ncbi_na_zywo.R
# Sprawdza to, czego testy offline nie mogą: czy NCBI zwraca adnotacje eksonów i listę izoform w oczekiwanym formacie.
source("R/primer_design.R"); source("R/specificity.R"); source("R/narzedzia.R"); source("R/anotacje.R")

cat("1. Pobieram rekord NM_002046 (GAPDH)...\n")
tr <- wczytaj_transkrypt("NM_002046")
cat("   ", tr$nazwa, "| gen:", tr$gene, "| GeneID:", tr$geneid, "| długość:", nchar(tr$seq), "pz\n")
stopifnot(!is.na(tr$geneid), nchar(tr$seq) > 500)
cat("    eksonów w adnotacji:", nrow(tr$exony), "| granice:", paste(tr$zlacza, collapse = ", "), "\n")
if (!length(tr$zlacza))
  cat("    UWAGA: rekord nie ma adnotacji eksonów. Napisz o tym w czacie, bo zmienia to plan.\n")

cat("2. Pobieram izoformy genu...\n")
inne <- pobierz_izoformy(tr$geneid)
print(tabela_izoform(tr, inne))
stopifnot(length(inne) >= 1)

cat("3. Projektuję: granica eksonów między starterami, produkt w każdej izoformie...\n")
izo <- sekwencje_izoform(tr, inne)
w <- zaprojektuj_startery(tr$seq, produkt = c(70, 200), ile = 3, zlacza = tr$zlacza,
                          exon_tryb = if (length(tr$zlacza)) "miedzy" else "brak",
                          izoformy = izo, izo_tryb = "wszystkie")
print(w[, c("forward", "reverse", "produkt_pz", "izo_ile", "izo_razem")])
cat("Test na żywo zakończony.\n")
