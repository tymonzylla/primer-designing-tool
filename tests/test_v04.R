# Uruchom z głównego folderu:  Rscript tests/test_v04.R
source("R/primer_design.R"); source("R/specificity.R"); source("R/narzedzia.R")
s <- wczytaj_sekwencje("data/przyklad.fasta")

# ogony i enzymy
stopifnot(zbuduj_ogon("BamHI", "cagtca") == "CAGTCAGGATCC", zbuduj_ogon("", "") == "")
stopifnot(inherits(try(zbuduj_ogon("BamHI", "XYZ"), silent = TRUE), "try-error"))
stopifnot(all(vapply(ENZYMY, function(m) m == revcomp(m), TRUE)))   # naprawdę palindromy
c1 <- ciecia_enzymow("AAGGATCCTTGGATCC", c("BamHI", "EcoRI"))
stopifnot(c1[["BamHI"]] == 2, c1[["EcoRI"]] == 0)

# pary z ogonami
w <- zaprojektuj_startery(s, ile = 3)
w2 <- dodaj_ogony(w, "CAGTCAGGATCC", "CTGACAGAATTC")
stopifnot(all(w2$produkt_calk == w$produkt_pz + 24), all(w2$forward_pelny == paste0("CAGTCAGGATCC", w$forward)))
stopifnot(all(w2$ta == pmin(w$tm_f, w$tm_r) - 5))
pr <- sekwencja_produktu(s, w2[1, ])
stopifnot(nchar(pr) == w2$produkt_calk[1], startsWith(pr, w2$forward_pelny[1]),
          endsWith(pr, revcomp(w2$reverse_pelny[1])))
w0 <- dodaj_ogony(w, "", "")   # bez ogonów nic się nie zmienia
stopifnot(all(w0$produkt_calk == w$produkt_pz), all(w0$forward_pelny == w$forward))

# warunki reakcji
x <- w$forward[1]
stopifnot(tm_nn(x, mg = 3) > tm_nn(x, mg = 1.5), tm_nn(x, oligo = 500) > tm_nn(x, oligo = 50))

# widok sekwencji i żel
h <- widok_sekwencji(s, w[1, ], enzymy = c("BamHI", "XhoI"))
stopifnot(grepl("class='k2'", h), grepl("class='k3'", h), grepl("class='k1'", h))
h2 <- widok_sekwencji(s, w[1, ]); stopifnot(!grepl("class='k4'", h2))
stopifnot(grepl("<svg", zel_svg(337)), grepl("5000 pz", zel_svg(9000)), grepl("50 pz", zel_svg(50)))

# analiza własnych starterów
a <- analiza_startera(w$forward[1])
stopifnot(a$dl == 20, a$tm > 55, a$tm < 65)
df <- dopasowania(w$forward[1], s); dr <- dopasowania(w$reverse[1], s)
stopifnot(df$poz[1] == w$start_f[1], df$nic[1] == "+", df$niedop[1] == 0, dr$nic[1] == "-", dr$niedop[1] == 0)
pp <- produkty_pary(df, dr, 20, 20)
stopifnot(nrow(pp) >= 1, pp$produkt_pz[1] == w$produkt_pz[1], pp$niedop_f[1] == 0)
# starter z 1 niedopasowaniem w środku wciąż znaleziony
x1 <- w$forward[1]; substr(x1, 8, 8) <- if (substr(x1, 8, 8) == "A") "C" else "A"
d1 <- dopasowania(x1, s); stopifnot(d1$niedop[1] == 1, d1$poz[1] == w$start_f[1])
stopifnot(inherits(try(czysc_starter("ACGTNNACGTACGT", "F"), silent = TRUE), "try-error"),
          czysc_starter("acgu acgtac", "F") == "ACGTACGTAC")
cat("Testy v0.4 OK\n")

# --- enzymy: trzy kategorie muszą pokryć całą tablicę ---------------------------------
# Wcześniej karta pokazywała tylko "tną raz" i "nie tną", więc enzymy tnące produkt
# dwa i więcej razy znikały z obu list — przy klonowaniu wyglądało to na brak sprawdzenia.
set.seed(3)
dluga <- paste(sample(c("A", "C", "G", "T"), 3000, TRUE), collapse = "")
ce <- ciecia_enzymow(dluga)
stopifnot(length(ce) == length(ENZYMY), !anyNA(ce), all(ce >= 0),
          sum(ce == 0) + sum(ce == 1) + sum(ce > 1) == length(ENZYMY),
          any(ce > 1))                       # w 3000 pz coś musi ciąć wielokrotnie
# licznik zgadza się z liczbą faktycznych wystąpień miejsca
for (e in names(ce)[ce > 0])
  stopifnot(ce[[e]] == length(pozycje_miejsca(dluga, ENZYMY[[e]])))
cat("Testy enzymów OK\n")
