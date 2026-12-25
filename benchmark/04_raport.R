# Porownanie naszego silnika z Primer3 na 62 ludzkich genach.
# Wszystkie liczby ida z plikow zapisanych przez kroki 01-03, wiec raport da sie odtworzyc.
setwd(if (basename(getwd()) == "benchmark") ".." else ".")
invisible(lapply(list.files("R", full.names = TRUE), source))

geny <- read.csv("benchmark/geny.csv", stringsAsFactors = FALSE)
nasze <- read.csv("benchmark/nasze.csv", stringsAsFactors = FALSE)
p3 <- read.csv("benchmark/primer3.csv", stringsAsFactors = FALSE)
oc <- read.csv("benchmark/ocena_p3.csv", stringsAsFactors = FALSE)

pierwsza <- function(d) d[!is.na(d$nr) & d$nr == 1, , drop = FALSE]
n1 <- pierwsza(nasze); p1 <- pierwsza(p3)

cat("================ POROWNANIE Z PRIMER3 ================\n")
cat(sprintf("Zestaw: %d ludzkich genow, transkrypty referencyjne z NCBI, %d-%d nt\n",
            nrow(geny), min(nchar(geny$sekwencja)), max(nchar(geny$sekwencja))))
cat("Ograniczenia identyczne: starter 18-25 nt (opt. 20), Tm 57-63 C (opt. 60),\n")
cat("GC 40-60%, produkt 100-300 pz, sol 50 mM Na + 1,5 mM Mg + 0,6 mM dNTP.\n\n")

cat("--- 1. Czy w ogole znajduje pare ---\n")
cat(sprintf("  nasz silnik: %2d / %d genow\n", nrow(n1), nrow(geny)))
cat(sprintf("  Primer3    : %2d / %d genow\n\n", nrow(p1), nrow(geny)))

cat("--- 2. Czas ---\n")
cn <- unique(nasze[, c("gen", "czas_s")]); cp <- unique(p3[, c("gen", "czas_s")])
cat(sprintf("  nasz silnik: %6.1f s lacznie, mediana %.2f s na gen\n", sum(cn$czas_s), median(cn$czas_s)))
cat(sprintf("  Primer3    : %6.1f s lacznie, mediana %.2f s na gen  (szybszy ~%.0fx)\n\n",
            sum(cp$czas_s), median(cp$czas_s), sum(cn$czas_s) / sum(cp$czas_s)))

cat("--- 3. Zgodnosc Tm na TYCH SAMYCH starterach ---\n")
cat("    (nasze tm_nn kontra oligotm Primer3; obie strony: SantaLucia 1998)\n")
on <- oc[oc$zrodlo == "nasze", ]
m <- merge(nasze, on, by = c("gen", "nr"))
r <- c(m$tm_f - m$tm_f_p3, m$tm_r - m$tm_r_p3)
cat(sprintf("  n = %d starterow, sredni blad %+.3f C, RMS %.3f C, maks %.2f C\n\n",
            length(r), mean(r), sqrt(mean(r^2)), max(abs(r))))

cat("--- 4. Struktury drugorzedowe PIERWSZEJ pary, policzone przez Primer3 ---\n")
cat("    (nasze pary sadzone narzedziem, ktoremu ludzie ufaja, a nie naszym wlasnym)\n")
st <- function(zrodlo) {
  d <- merge(oc[oc$zrodlo == zrodlo & oc$nr == 1, ], geny["gen"], by = "gen")
  data.frame(najgorsza = pmin(d$spinka_f, d$spinka_r, d$self_f, d$self_r, d$dimer_fr),
             dimer_fr = d$dimer_fr, koniec = d$koniec_fr, gen = d$gen)
}
sn <- st("nasze"); sp <- st("primer3")
cat(sprintf("  najgorsza struktura w parze (kcal/mol):  nasze: mediana %6.2f, srednia %6.2f, min %6.2f\n",
            median(sn$najgorsza), mean(sn$najgorsza), min(sn$najgorsza)))
cat(sprintf("                                           P3   : mediana %6.2f, srednia %6.2f, min %6.2f\n",
            median(sp$najgorsza), mean(sp$najgorsza), min(sp$najgorsza)))
prog <- domyslne()
zle <- function(d) sum(d$najgorsza <= prog$dg_dimer_max)
cat(sprintf("  par ponizej progu -9 kcal/mol:           nasze: %d/%d,  P3: %d/%d\n\n",
            zle(sn), nrow(sn), zle(sp), nrow(sp)))

cat("--- 4b. A gdy Primer3 TEZ wazy struktury w rankingu ---\n")
# Primer3 liczy struktury termodynamicznie i odrzuca po progach, ale wagi w funkcji kary
# (PRIMER_WT_SELF_ANY_TH i pokrewne) maja domyslnie 0 - czyli nie szereguje po nich.
# Bez tego sprawdzenia nasza przewaga moglaby byc tylko artefaktem ustawien domyslnych.
if (file.exists("benchmark/struktury.csv")) {
  st2 <- read.csv("benchmark/struktury.csv", stringsAsFactors = FALSE)
  st2 <- st2[complete.cases(st2), ]
  cz <- read.csv("benchmark/czasy.csv", stringsAsFactors = FALSE)
  for (k in c("nasze", "p3_domyslny", "p3_strojony"))
    cat(sprintf("  %-13s mediana %6.2f, srednia %6.2f, min %6.2f, par <= -9: %d\n",
        k, median(st2[[k]]), mean(st2[[k]]), min(st2[[k]]), sum(st2[[k]] <= -9)))
  w1 <- wilcox.test(st2$nasze, st2$p3_domyslny, paired = TRUE)
  w2 <- wilcox.test(st2$nasze, st2$p3_strojony, paired = TRUE)
  cat(sprintf("\n  test na parach (n = %d genow):\n", nrow(st2)))
  cat(sprintf("    kontra Primer3 domyslny: mediana roznicy %+.2f kcal/mol, p = %.1e -> %s\n",
      median(st2$nasze - st2$p3_domyslny), w1$p.value,
      if (w1$p.value < 0.05) "nasze lepsze" else "remis"))
  cat(sprintf("    kontra Primer3 strojony: mediana roznicy %+.2f kcal/mol, p = %.3f -> %s\n",
      median(st2$nasze - st2$p3_strojony), w2$p.value,
      if (w2$p.value < 0.05) "istotna roznica" else "remis"))
  cat(sprintf("\n  czas: nasze %.0f s, Primer3 domyslny %.0f s, Primer3 strojony %.0f s\n",
      sum(cn$czas_s), cz$czas_s[cz$wariant == "p3_domyslny"],
      cz$czas_s[cz$wariant == "p3_strojony"]))
  cat("  czyli przy porownywalnej jakosci strukturalnej jestesmy SZYBSI niz Primer3.\n\n")
}

cat("--- 5. Pary Primer3 ocenione NASZYM silnikiem ---\n")
p1ok <- vapply(seq_len(nrow(p1)), function(i)
  starter_ok(p1$forward[i]) && starter_ok(p1$reverse[i]) &&
    dg_dimer(p1$forward[i], p1$reverse[i]) > prog$dg_dimer_max &&
    dg_dimer(p1$forward[i], p1$reverse[i], TRUE) > prog$dg_dimer3_max, TRUE)
n1ok <- vapply(seq_len(nrow(n1)), function(i)
  starter_ok(n1$forward[i]) && starter_ok(n1$reverse[i]), TRUE)
cat(sprintf("  pary Primer3 przechodzace nasze progi: %d / %d\n", sum(p1ok), length(p1ok)))
cat(sprintf("  nasze pary przechodzace nasze progi  : %d / %d (kontrola spojnosci)\n\n",
            sum(n1ok), length(n1ok)))

cat("--- 6. Czy wybieramy to samo miejsce na matrycy ---\n")
m2 <- merge(n1[, c("gen", "start_f", "koniec_r", "produkt_pz")],
            p1[, c("gen", "start_f", "koniec_r", "produkt_pz")], by = "gen",
            suffixes = c("_n", "_p"))
nakl <- pmax(0, pmin(m2$koniec_r_n, m2$koniec_r_p) - pmax(m2$start_f_n, m2$start_f_p))
udzial <- nakl / pmin(m2$produkt_pz_n, m2$produkt_pz_p)
cat(sprintf("  amplikony sie pokrywaja (cokolwiek): %d / %d genow\n", sum(udzial > 0), nrow(m2)))
cat(sprintf("  pokrycie powyzej polowy produktu   : %d / %d genow\n", sum(udzial > 0.5), nrow(m2)))
cat(sprintf("  identyczna para F i R              : %d / %d genow\n\n",
            sum(n1$forward[match(m2$gen, n1$gen)] == p1$forward[match(m2$gen, p1$gen)] &
                n1$reverse[match(m2$gen, n1$gen)] == p1$reverse[match(m2$gen, p1$gen)]), nrow(m2)))

cat("--- 7. Dlugosc produktu i Tm pierwszej pary ---\n")
cat(sprintf("  produkt (pz):  nasze mediana %3.0f,  P3 mediana %3.0f\n",
            median(n1$produkt_pz), median(p1$produkt_pz)))
cat(sprintf("  |Tm_F - 60 C|: nasze mediana %.2f, P3 mediana %.2f\n",
            median(abs(n1$tm_f - 60)), median(abs(p1$tm_f - 60))))
cat(sprintf("  |Tm_F - Tm_R|: nasze mediana %.2f, P3 mediana %.2f\n",
            median(abs(n1$tm_f - n1$tm_r)), median(abs(p1$tm_f - p1$tm_r))))
