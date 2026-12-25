# Test modelu termodynamicznego struktur drugorzędowych (R/termodynamika.R).
#
# Wzorzec: silnik termodynamiczny Primer3 (primer3-py 2.4.0, calc_heterodimer / calc_homodimer /
# calc_hairpin) na 310 sekwencjach, zamrożony w tests/dane/termo_ref.csv. Dzięki temu test
# chodzi bez Pythona i bez internetu, a każdy może go powtórzyć skryptem z README.
#
# Primer3 ma pełne tablice niedopasowań, wybrzuszenia i staking koaksjalny, których nie mamy,
# więc nie celujemy w zgodność co do cyfry — pilnujemy, żeby rozjazd nie urósł.

setwd(if (basename(getwd()) == "tests") ".." else ".")
source("R/teksty.R"); source("R/primer_design.R")

# --- 1. Zgodność z tablicami publikowanymi, policzona ręcznie ----------------------------
# GGGGG/CCCCC przy 1 M Na: 4 kroki GG + dwa człony inicjacji G·C.
gg <- -8.0 - 310.15 * (-19.9 / 1000)           # dG°37 kroku GG
igc <- 0.1 - 310.15 * (-2.8 / 1000)            # inicjacja na parze G·C
recznie <- 4 * gg + 2 * igc
stopifnot(abs(dg_dimer("GGGGG", "CCCCC", FALSE, 1000, 0, 0) - recznie) < 1e-6)
stopifnot(abs(recznie - (-5.375)) < 0.01)      # wartość z tablic SantaLucia 1998

# Tabela NN i tabela dG muszą opisywać te same kroki
stopifnot(setequal(names(NN_DG), NN$para), !anyNA(NN_DG))

# --- 2. Zachowanie jakościowe ------------------------------------------------------------
# Poli-G nie tworzy dupleksu Watsona-Cricka sam ze sobą (G nie paruje z G). To nie jest błąd:
# poli-G jest groźne z innego powodu (struktury czteroniciowe), którego ten model nie obejmuje.
stopifnot(dg_dimer("GGGGGGGGGGGGGGGGGGGG", "GGGGGGGGGGGGGGGGGGGG") == 0,
          dg_dimer("AAAAAAAAAAAAAAAAAAAA", "AAAAAAAAAAAAAAAAAAAA") == 0)
# Sekwencja samokomplementarna skleja się na całej długości
stopifnot(dg_dimer("GCGCGCGCGCGCGCGCGCGC", "GCGCGCGCGCGCGCGCGCGC") < -25)
# GC waży więcej niż AT przy tej samej długości ciągu — o to w całej zmianie chodziło
stopifnot(dg_dimer("GGGGG", "CCCCC") < dg_dimer("AAAAA", "TTTTT") - 2)
# Dłuższa helisa jest stabilniejsza
dl <- vapply(3:10, function(n) dg_dimer(strrep("GC", n), strrep("GC", n)), 0)
stopifnot(!is.unsorted(rev(dl)))
# Wariant "koniec 3' w dupleksie" to zawężenie, więc nigdy nie może wyjść stabilniej
set.seed(11)
los <- replicate(40, paste(sample(c("A","C","G","T"), 20, TRUE), collapse = ""))
for (i in seq(1, 39, by = 2))
  stopifnot(dg_dimer(los[i], los[i+1], TRUE) >= dg_dimer(los[i], los[i+1], FALSE) - 1e-9)
# Więcej soli = stabilniejszy dupleks
stopifnot(dg_dimer("GCGCGCGC","GCGCGCGC", FALSE, 1000, 0, 0) <
          dg_dimer("GCGCGCGC","GCGCGCGC", FALSE, 20, 0, 0))
# Pętla krótsza niż 3 nt się nie domyka
stopifnot(is.infinite(petla_dg(2)), petla_dg(6) == 4.0, petla_dg(40) > petla_dg(30))

# --- 3. Rozjazd z Primer3 na zamrożonych 310 sekwencjach ---------------------------------
d <- read.csv("tests/dane/termo_ref.csv", stringsAsFactors = FALSE)
stopifnot(nrow(d) >= 300)
n_het <- mapply(function(a, b) dg_dimer(a, b), d$a, d$b)
n_hom <- vapply(d$a, function(a) dg_dimer(a, a), 0)
n_spi <- vapply(d$a, function(a) dg_spinka(a), 0)
rms <- function(x, y) sqrt(mean((x - y)^2))
stopifnot(rms(n_het, d$p3_hetero)  < 1.0, cor(n_het, d$p3_hetero)  > 0.88)
stopifnot(rms(n_hom, d$p3_homo_a)  < 1.6, cor(n_hom, d$p3_homo_a)  > 0.92)
stopifnot(rms(n_spi, d$p3_hairpin_a) < 0.8, cor(n_spi, d$p3_hairpin_a) > 0.90)
# Bez systematycznego zaniżania stabilności: zaniżanie oznaczałoby przepuszczanie złych par
stopifnot(abs(mean(n_het - d$p3_hetero)) < 0.5, abs(mean(n_hom - d$p3_homo_a)) < 0.5)

# To, co naprawdę ma znaczenie: ta sama decyzja o odrzuceniu co u Primer3
for (prog in c(-8, -9)) {
  nasze <- c(n_het, n_hom) <= prog
  p3 <- c(d$p3_hetero, d$p3_homo_a) <= prog
  stopifnot(mean(nasze == p3) > 0.93)
}

# --- 4. Progi i werdykt ------------------------------------------------------------------
source("R/narzedzia.R")
p <- domyslne()
stopifnot(p$dg_dimer_max == -9, p$dg_dimer3_max == -5, p$dg_spinka_max == -3)
stopifnot(!starter_ok("GCGCGCGCGCGCGCGCGCGC"), starter_ok("CTTCCTTCCTGGGCATGGAG"))
stopifnot(werdykt_startera(analiza_startera("CTTCCTTCCTGGGCATGGAG"))$stan == "ok")
# Seria pięciu tych samych zasad dyskwalifikuje, nawet gdy reszta jest w normie
stopifnot(werdykt_startera(analiza_startera("GAAAAAGTCCTGGGCATGAG"))$stan == "odrzuc")
# Starter bez klamry GC trafia do "do sprawdzenia", a nie do kosza
w <- werdykt_startera(analiza_startera("CTTCCTTCCTGGGCATGGAA"))
stopifnot(w$stan == "uwaga", length(w$powody) >= 1)
# Każdy powód musi być tekstem ze słownika, nie nazwą zmiennej
stopifnot(all(nzchar(w$powody)), !any(grepl("_", w$powody)))

# --- 5. zapis sekwencji nie moze zmieniac wyniku -------------------------------------------
# Interfejs podaje sekwencje oczyszczone, ale te funkcje sa publiczne i README pokazuje
# wywolywanie ich wprost z konsoli R. "acgt" cicho dawalo dG = 0, czyli odpowiedz
# wygladajaca jak "brak struktury", zamiast tej samej liczby co "ACGT".
for (g in c("CCTGAGGTTGGCTCTGACTG", "GGGGCAAAATGCCCC", "GCGCGCGCGCGCGCGCGCGC")) {
  zapisy <- c(g, tolower(g), chartr("T", "U", g), tolower(chartr("T", "U", g)))
  stopifnot(length(unique(vapply(zapisy, function(z) dg_dimer(z, z), 0))) == 1,
            length(unique(vapply(zapisy, dg_spinka, 0))) == 1,
            length(unique(vapply(zapisy, function(z) dg_dimer(z, z, TRUE), 0))) == 1)
}

# --- 6. rysunek pokazuje te sama strukture, co liczba obok ---------------------------------
# Najwazniejszy niezmiennik calosci: uzytkownik widzi liczbe i obrazek, i musza mowic o tym
# samym ulozeniu. Przy wyborze po dlugosci ciagu zasad rozchodzily sie w 40% przypadkow.
source("R/narzedzia.R")
set.seed(23)
for (i in 1:50) {
  a <- paste(sample(c("A", "C", "G", "T"), sample(16:26, 1), TRUE), collapse = "")
  b <- paste(sample(c("A", "C", "G", "T"), sample(16:26, 1), TRUE), collapse = "")
  stopifnot(abs(najlepszy_dimer(a, b)$dg - dg_dimer(a, b)) < 1e-9)
  sp <- najlepsza_spinka(a)
  stopifnot(is.null(sp) || abs(sp$dg - dg_spinka(a)) < 1e-9)
}

cat("Testy termodynamiki struktur OK\n")
