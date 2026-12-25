# Test na prawdziwym NCBI (wymaga internetu). Uruchom z głównego folderu:  Rscript tests/test_ncbi_na_zywo.R
# Sprawdza to, czego testy offline nie mogą: czy NCBI zwraca adnotacje eksonów i listę izoform w oczekiwanym formacie.
source("R/primer_design.R"); source("R/specificity.R"); source("R/narzedzia.R"); source("R/anotacje.R"); source("R/blast.R")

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

# --- BLAST (v0.6) --------------------------------------------------------------------
# Uwaga: publiczna kolejka NCBI bywa wolna, pojedyncze zapytanie potrafi czekać kilkanaście minut.
# Ten fragment czeka maksymalnie 20 minut, pytając raz na minutę (tak jak prosi NCBI).
# NCBI wymaga adresu kontaktowego i blokuje adresy IP, które wysyłają zapytania bez niego,
# więc bez ustawionej zmiennej ten fragment pomijamy, zamiast słać zapytanie anonimowo.
email <- Sys.getenv("NCBI_EMAIL", "")
if (!poprawny_email(email)) {
  cat("\n4. BLAST pominięty: ustaw NCBI_EMAIL na swój adres, np.\n")
  cat("   NCBI_EMAIL=ja@example.com Rscript tests/test_ncbi_na_zywo.R\n")
  cat("\nTesty na żywo OK (bez BLAST)\n")
  quit(save = "no", status = 0)
}
cat("\n4. Wysyłam parę starterów do BLAST...\n")
x <- w[1, ]
o <- blast_wyslij(x$forward, x$reverse, "refseq_select_rna", "9606", email)
cat("    RID:", o$rid, "| szacowany czas NCBI:", o$rtoe, "s (bywa mocno zawyżony)\n")
start <- Sys.time(); status <- "WAITING"
while (status == "WAITING" && difftime(Sys.time(), start, units = "mins") < 20) {
  Sys.sleep(60)
  status <- blast_status(o$rid)
  cat(sprintf("    %s: %s\n", format(Sys.time(), "%H:%M:%S"), status))
}
if (status != "READY") {
  cat("    Nie doczekałem się wyniku (status:", status, "). To kolejka NCBI, nie błąd kodu.\n")
} else {
  d <- parsuj_tabular(blast_wyniki_tekst(o$rid))
  cat("    trafień w tabeli:", nrow(d), "| startery:", paste(unique(d$starter), collapse = ", "), "\n")
  stopifnot(nrow(d) > 0, all(unique(d$starter) %in% c("F", "R")))
  wb <- produkty_blast(d, nchar(x$forward), nchar(x$reverse))
  cat("    produkty znalezione przez BLAST:", nrow(wb), "\n")
  print(head(wb, 5))
  # zamierzony produkt musi się znaleźć w matrycy, z której projektowaliśmy
  trafiony <- wb[grepl(sub("\\.[0-9]+$", "", tr$nazwa), wb$sekwencja, fixed = TRUE), ]
  stopifnot(nrow(trafiony) > 0, any(abs(trafiony$produkt_pz - x$produkt_pz) <= 1))
  cat("    zamierzony produkt (", x$produkt_pz, "pz ) odnaleziony w", tr$nazwa, "\n")
  cat("    po odsianiu zamierzonego zostaje:", nrow(odsiej_zamierzony(wb, tr$nazwa, x$produkt_pz)), "ubocznych\n")
}
cat("Test BLAST na żywo zakończony.\n")
