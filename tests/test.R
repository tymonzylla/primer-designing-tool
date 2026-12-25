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

# --- ocena pary musi rozrozniac pary ------------------------------------------------------
# Same progi struktur tylko odrzucaja; wsrod par, ktore przeszly, bywa duza roznica.
# Bez czlonu struktur oceny wielu par wychodzily identyczne (dla GAPDH prawie wszystkie
# 0,07-0,22) i ranking nic nie mowil.
set.seed(1)
szab_o <- paste(sample(c("A", "C", "G", "T"), 1500, TRUE), collapse = "")
bez <- zaprojektuj_startery(szab_o, ile = 8, produkt = c(100, 400), waga_struktur = 0)
zcz <- zaprojektuj_startery(szab_o, ile = 8, produkt = c(100, 400))
stopifnot(!is.null(zcz$dimer_dg), nrow(zcz) == 8)
stopifnot(length(unique(zcz$kara)) >= length(unique(bez$kara)))   # wiecej roznych ocen
stopifnot(!is.unsorted(zcz$kara))                                 # wiersze ida wedlug oceny
# para na pierwszym miejscu nie moze miec najgorszej struktury ze wszystkich
stopifnot(zcz$dimer_dg[1] > min(zcz$dimer_dg))
# waga 0 przywraca dawne zachowanie, wiec da sie to wylaczyc
stopifnot(all(zcz$dimer_dg <= 0), all(bez$dimer_dg <= 0))

# --- litery N: starter ich nie zawiera, ale produkt moze je obejmowac ---------------------
set.seed(4)
szab_n <- paste0(paste(sample(c("A", "C", "G", "T"), 300, TRUE), collapse = ""),
                 strrep("N", 30),
                 paste(sample(c("A", "C", "G", "T"), 300, TRUE), collapse = ""))
wn <- zaprojektuj_startery(szab_n, ile = 10, produkt = c(100, 600))
stopifnot(!any(grepl("N", c(wn$forward, wn$reverse))))   # w samym starterze N byc nie moze
stopifnot(!is.null(wn$n_w_produkcie), any(wn$n_w_produkcie > 0))
# liczba musi sie zgadzac z rzeczywistoscia
for (i in seq_len(nrow(wn)))
  stopifnot(wn$n_w_produkcie[i] ==
            nchar(gsub("[^N]", "", substr(szab_n, wn$start_f[i], wn$koniec_r[i]))))
# bez liter N kolumny w ogole nie ma
stopifnot(is.null(zaprojektuj_startery(szab_o, ile = 2, produkt = c(100, 400))$n_w_produkcie))

# --- komunikat o zlych znakach mowi, o ktore chodzi ---------------------------------------
# Wzorce tylko ASCII, zeby test nie zalezal od kodowania konsoli.
bialko <- enc2utf8(tryCatch(czysc_sekwencje("MKWVTFISLLLLFSSAYSRGV"),
                            error = function(e) conditionMessage(e)))
stopifnot(grepl("F, I, L", bialko, fixed = TRUE))      # nazywa konkretne litery
stopifnot(!grepl("IUPAC", bialko, fixed = TRUE))       # to komunikat o bialku, nie ogolny
inne <- enc2utf8(tryCatch(czysc_sekwencje("ACGTJJJACGT"),
                          error = function(e) conditionMessage(e)))
stopifnot(grepl("J", inne, fixed = TRUE), grepl("IUPAC", inne, fixed = TRUE))
cat("Testy oceny, liter N i komunikatow OK\n")
