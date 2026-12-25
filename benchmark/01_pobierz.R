# Pobiera transkrypty referencyjne dla zestawu genów i zapisuje je na dysk.
# Osobny krok, bo pobieranie trwa kilka minut i nie ma sensu go powtarzać przy każdym
# przebiegu porównania. Wynik: benchmark/geny.csv (nazwa, accession, sekwencja, granice eksonów).
setwd(if (basename(getwd()) == "benchmark") ".." else ".")
invisible(lapply(list.files("R", full.names = TRUE), source))

GENY <- c(
  # geny referencyjne, czyli to, co ludzie najczęściej normalizują w qPCR
  "GAPDH","ACTB","TBP","B2M","HPRT1","PGK1","PPIA","RPLP0","SDHA","YWHAZ",
  "UBC","RPL13A","TFRC","POLR2A","EEF1A1",
  # onkologia i sygnalizacja
  "TP53","EGFR","KRAS","BRAF","PTEN","MYC","CCND1","CDKN2A","RB1","BRCA1",
  "BRCA2","VEGFA","MDM2","ERBB2","AKT1",
  # immunologia
  "IL6","IL1B","TNF","IFNG","IL10","CXCL8","CCL2","TGFB1","NFKB1","STAT3",
  # neuro
  "APP","SNCA","MAPT","BDNF","GFAP","NEFL",
  # metabolizm
  "INS","LEP","PPARG","HMGCR","LDLR",
  # różnicowanie i komórki macierzyste (SOX2 i POU5F1 bywają jednoeksonowe)
  "SOX2","POU5F1","NANOG","KLF4","MYOD1","JUN",
  # strukturalne
  "COL1A1","FN1","VIM","CDH1","KRT18")

plik <- "benchmark/geny.csv"
gotowe <- if (file.exists(plik)) read.csv(plik, stringsAsFactors = FALSE) else
  data.frame(gen = character(0), akcesja = character(0), sekwencja = character(0),
             zlacza = character(0), stringsAsFactors = FALSE)

for (g in setdiff(GENY, gotowe$gen)) {
  wynik <- tryCatch({
    info <- szukaj_genu(g, "9606"); Sys.sleep(1.2)
    rek <- pobierz_izoformy(info$geneid, 6); Sys.sleep(1.2)
    tr <- wybierz_transkrypt(rek)
    data.frame(gen = g, akcesja = tr$nazwa, sekwencja = tr$seq,
               zlacza = paste(tr$zlacza, collapse = ";"), stringsAsFactors = FALSE)
  }, error = function(e) { cat("  nie udalo sie:", g, "-", conditionMessage(e), "\n"); NULL })
  if (!is.null(wynik)) {
    gotowe <- rbind(gotowe, wynik)
    write.csv(gotowe, plik, row.names = FALSE)   # zapis po każdym genie: przerwanie nic nie kosztuje
    cat(sprintf("%-10s %-16s %5d nt, granic: %d\n", g, wynik$akcesja, nchar(wynik$sekwencja),
                length(tr$zlacza)))
  }
  Sys.sleep(1.0)
}
cat("\nRazem w pliku:", nrow(gotowe), "genow\n")
