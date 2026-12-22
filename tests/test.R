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

source("R/specificity.R")
p <- w[1, ]
cel <- substr(s, p$start_f, p$koniec_r)
krotszy <- paste0(substr(cel, 1, 30), substr(cel, nchar(cel) - 29, nchar(cel)))
stopifnot(is.null(produkty_uboczne(p$forward, p$reverse, cel, c(cel = s))))
u <- produkty_uboczne(p$forward, p$reverse, cel, c(wariant = krotszy))
stopifnot(!is.null(u), 60 %in% u$produkt_pz)
u2 <- produkty_uboczne(p$forward, p$reverse, cel, c(odwrotnie = revcomp(krotszy)))
stopifnot(60 %in% u2$produkt_pz)
cat("Testy specyficzności OK\n")
