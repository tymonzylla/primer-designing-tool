# Uruchom z głównego folderu:  Rscript tests/test.R
source("R/primer_design.R")
stopifnot(revcomp("ATGC") == "GCAT")
stopifnot(ma_hairpin("GGGCAAAAGCCC"), !ma_hairpin("AAAAAAAAAAAAAAAA"))
s <- wczytaj_sekwencje("data/przyklad.fasta")
w <- zaprojektuj_startery(s)
stopifnot(nrow(w) > 0, all(w$produkt_pz >= 70 & w$produkt_pz <= 1000),
          all(abs(w$tm_f - w$tm_r) <= 3.1))
for (i in seq_len(nrow(w))) {
  produkt <- substr(s, w$start_f[i], w$koniec_r[i])
  stopifnot(startsWith(produkt, w$forward[i]), endsWith(produkt, revcomp(w$reverse[i])))
}
v <- zaprojektuj_startery(s, wlasny_f = w$forward[1], ile = 3)
stopifnot(all(v$forward == w$forward[1]))
z <- zaprojektuj_startery(s, zakres_f = c(100, 300), zakres_r = c(500, 800))
stopifnot(all(z$start_f >= 100), all(z$koniec_r <= 800))
cat("Wszystkie testy OK\n")
