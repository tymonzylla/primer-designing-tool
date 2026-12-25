# Uruchom z głównego folderu:  Rscript tests/test.R
source("R/primer_design.R")
stopifnot(revcomp("ATGC") == "GCAT")
# Spinka ma być wykryta tam, gdzie jest, i nie ma jej tam, gdzie nie ma czym parować
stopifnot(dg_spinka("GGGCAAAAGCCC") < 0, dg_spinka("AAAAAAAAAAAAAAAA") == 0)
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
# Produkt o sekwencji identycznej z zamierzonym też jest produktem ubocznym: w probówce
# powstaje i nie da się go odróżnić ani na żelu, ani po Tm topnienia. Do wersji 1.0 był
# pomijany, przez co paralog różniący się jedną zasadą był zgłaszany, a identyczny - czyli
# groźniejszy - przechodził jako czysty. Jest zgłaszany i oznaczany.
ident <- produkty_uboczne(p$forward, p$reverse, cel, c(cel = s))
stopifnot(!is.null(ident), any(ident$identyczny),
          all(ident$produkt_pz[ident$identyczny] == nchar(cel)))
u <- produkty_uboczne(p$forward, p$reverse, cel, c(wariant = krotszy))
stopifnot(!is.null(u), 60 %in% u$produkt_pz, !any(u$identyczny))   # inna długość, więc nie identyczny
u2 <- produkty_uboczne(p$forward, p$reverse, cel, c(odwrotnie = revcomp(krotszy)))
stopifnot(60 %in% u2$produkt_pz)
cat("Testy specyficzności OK\n")

# --- specyficzność: wykrywanie i omijanie produktów ubocznych --------------------------
# Paralog = cała matryca z jedną zmienioną zasadą w środku, więc jego produkt nie jest
# identyczny z zamierzonym i musi zostać policzony jako uboczny.
set.seed(5)
los_s <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
szab_s <- los_s(900)
zmien <- function(s, poz) {
  z <- strsplit(s, "")[[1]]
  z[poz] <- c(A = "C", C = "G", G = "T", T = "A")[[z[poz]]]
  paste(z, collapse = "")
}
paralog_s <- zmien(szab_s, 450)
ws <- zaprojektuj_specyficzne(szab_s, c(paralog = paralog_s), ile = 5, produkt = c(70, 400))
stopifnot(nrow(ws) == 5, !is.null(ws$uboczne), !is.unsorted(ws$uboczne))   # czyste pary idą pierwsze
# Para zgłoszona jako czysta naprawdę musi być czysta: liczba w kolumnie ma pasować do tego
# samego wiersza. Niegdyś test wymagał tu, żeby KTÓRAŚ z pięciu par miała produkt uboczny —
# po przejściu na termodynamikę silnik potrafi wybrać pięć par z pominięciem paraloga,
# więc tamto założenie sprawdzało już tylko to, że silnik jest gorszy, niż potrafi być.
for (i in which(ws$uboczne == 0)) {
  cel_i <- substr(szab_s, ws$start_f[i], ws$koniec_r[i])
  stopifnot(is.null(produkty_uboczne(ws$forward[i], ws$reverse[i], cel_i,
                                     c(paralog = paralog_s))))
}
# wymuszony konflikt: w wąskim zakresie każda para trafia w paralog
wk <- zaprojektuj_specyficzne(szab_s, c(paralog = paralog_s), ile = 5, produkt = c(70, 200),
                              zakres_f = c(300, 400), zakres_r = c(480, 600))
stopifnot(nrow(wk) > 0, all(wk$uboczne > 0))
# Identyczna kopia matrycy wpisana jako inna sekwencja: każda para powiela ją tak samo
# dobrze jak cel, a produktu nie da się odróżnić. Musi więc być zgłoszona i oznaczona jako
# identyczna, a nie przemilczana - to właśnie ten przypadek był wcześniej odwrotnie niż ryzyko.
wk2 <- zaprojektuj_specyficzne(szab_s, c(kopia = szab_s), ile = 3, produkt = c(70, 400))
stopifnot(all(wk2$uboczne > 0), all(grepl("identyczny", wk2$gdzie)))
# zupełnie obca sekwencja nie generuje fałszywych alarmów
wk3 <- zaprojektuj_specyficzne(szab_s, c(obcy = los_s(900)), ile = 3, produkt = c(70, 400))
stopifnot(all(wk3$uboczne == 0))
cat("Testy specyficzności OK\n")
