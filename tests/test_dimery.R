# Uruchom z głównego folderu:  Rscript tests/test_dimery.R
# Sprawdza rysunki dimerów i spinek. Najważniejsze: każda narysowana kreska musi odpowiadać
# parze zasad, która naprawdę się paruje — inaczej rysunek kłamie.
if (!isTRUE(l10n_info()[["UTF-8"]]))
  for (loc in c("C.UTF-8", "en_US.UTF-8", "pl_PL.UTF-8"))
    if (nzchar(suppressWarnings(Sys.setlocale("LC_ALL", loc)))) break
source("R/primer_design.R"); source("R/narzedzia.R")

znaki <- function(x) strsplit(x, "")[[1]]
# Sprawdza rysunek dimeru: pod każdą kreską muszą stać komplementarne zasady,
# a tam, gdzie kreski nie ma, pary być nie może (poza miejscami pustymi).
sprawdz_rysunek <- function(r) {
  g <- znaki(substr(r[1], 4, nchar(r[1]) - 3))
  m <- znaki(substr(r[2], 4, nchar(r[2]) - 3))
  d <- znaki(substr(r[3], 4, nchar(r[3]) - 3))
  stopifnot(length(g) == length(m), length(m) == length(d))
  for (k in seq_along(m)) {
    para <- g[k] != " " && d[k] != " " && komplementarne(g[k], d[k])
    stopifnot(if (m[k] == "|") para else !para)
  }
  sum(m == "|")
}

# --- 1. komplementarność ------------------------------------------------------------
stopifnot(komplementarne("A", "T"), komplementarne("T", "A"), komplementarne("G", "C"),
          komplementarne("C", "G"), !komplementarne("A", "G"), !komplementarne("A", " "))

# --- 2. dimer dobrany ręcznie -------------------------------------------------------
# Te dwa startery są w pełni komplementarne, więc muszą dać 10 par w jednym ciągu
a <- "AAAAGGGGCC"; b <- "GGCCCCTTTT"
d <- najlepszy_dimer(a, b)
stopifnot(d$ciag == 10, d$pary == 10, d$przesuniecie == 0)
r <- rysuj_dimer(a, b, d$przesuniecie)
stopifnot(sprawdz_rysunek(r) == 10, grepl("^5'-AAAAGGGGCC-3'$", r[1]), grepl("^3'-TTTTCCCCGG-5'$", r[3]))

# --- 3. zgodność z silnikiem --------------------------------------------------------
# Dla wielu losowych par długość najdłuższego ciągu musi się zgadzać z max_komplementarnosc
set.seed(11)
los <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
for (i in 1:40) {
  x <- los(sample(16:24, 1)); y <- los(sample(16:24, 1))
  dd <- najlepszy_dimer(x, y)
  stopifnot(dd$ciag == max_komplementarnosc(x, y))
  if (dd$ciag > 0) stopifnot(sprawdz_rysunek(rysuj_dimer(x, y, dd$przesuniecie)) == dd$pary)
  # self-dimer
  ds <- najlepszy_dimer(x, x)
  stopifnot(ds$ciag == max_komplementarnosc(x, x))
  if (ds$ciag > 0) sprawdz_rysunek(rysuj_dimer(x, x, ds$przesuniecie))
}

# --- 4. wariant z końcem 3' ----------------------------------------------------------
# Ułożenie musi parować koniec 3' któregoś startera; wynik nie może być dłuższy niż bez tego warunku
for (i in 1:25) {
  x <- los(20); y <- los(20)
  bez <- najlepszy_dimer(x, y)$ciag
  z3 <- najlepszy_dimer(x, y, tylko_koniec3 = TRUE)$ciag
  stopifnot(z3 <= bez)
}

# --- 5. spinki ------------------------------------------------------------------------
stopifnot(is.null(najlepsza_spinka("AAAAAAAAAAAAAAAA")), is.null(najlepsza_spinka("ACGT")))
s <- najlepsza_spinka("GGGCAAAAGCCC")
stopifnot(!is.null(s), s$dlugosc == 4, s$petla == 4, s$lewy == 1)
s2 <- najlepsza_spinka("GGGGCCCCAAATTTGGGGCCCC")
stopifnot(s2$dlugosc == 9, s2$petla >= 3)

# rysunek spinki: kreski muszą odpowiadać sparowanym ramionom trzonu
sprawdz_spinke <- function(p) {
  s <- najlepsza_spinka(p)
  if (is.null(s)) return(invisible(NULL))
  z <- znaki(p)
  lewa <- z[s$lewy:(s$lewy + s$dlugosc - 1L)]
  prawa <- z[(s$prawy + s$dlugosc - 1L):s$prawy]
  stopifnot(all(komplementarne(lewa, prawa)))          # trzon naprawdę się paruje
  stopifnot(s$petla >= 3, s$prawy > s$lewy + s$dlugosc - 1L)
  r <- rysuj_spinke(p, s)
  stopifnot(length(r) == 3, sum(znaki(r[2]) == "|") == s$dlugosc)
  # ramiona w rysunku zgadzają się z sekwencją
  stopifnot(grepl(paste(lewa, collapse = ""), r[1], fixed = TRUE),
            grepl(paste(prawa, collapse = ""), r[3], fixed = TRUE))
}
for (p in c("GGGCAAAAGCCC", "GGGGCCCCAAATTTGGGGCCCC", "ACGTTTTTTTTACGT",
            "TTGGGGCCCCAAAGGGGCCCCAA")) sprawdz_spinke(p)
# zgodność z ma_hairpin na losowych starterach
for (i in 1:60) {
  x <- los(sample(18:25, 1))
  stopifnot(ma_hairpin(x) == !is.null(najlepsza_spinka(x)))
  sprawdz_spinke(x)
}
cat("Testy dimerów i spinek OK\n")

# --- 6. stabilność końca 3' ------------------------------------------------------------------
# Koniec bogaty w G/C trzyma się mocniej (bardziej ujemne dG) niż koniec z samych A/T.
stopifnot(dg_koniec3("ACGTACGTACGTACGGGCCC") < dg_koniec3("ACGTACGTACGTACGTAAAA"))
stopifnot(is.na(dg_koniec3("A")), !is.na(dg_koniec3("AC")))
stopifnot(dg_koniec3("AAAAAAAAAA") < 0, dg_koniec3("GGGGGGGGGG") < dg_koniec3("AAAAAAAAAA"))
# liczy tylko ostatnie `ile` zasad: doklejenie czegokolwiek z przodu nic nie zmienia
stopifnot(abs(dg_koniec3("TTTTTTTTTTACGTA") - dg_koniec3("GGGGGGGGGGACGTA")) < 1e-9)
# dłuższe okno daje wartość nie mniej ujemną niż krótsze (sumujemy ujemne składniki)
stopifnot(dg_koniec3("ACGTACGTACGTACGT", 8) <= dg_koniec3("ACGTACGTACGTACGT", 5))
# wartość dla pary sąsiednich zasad zgadza się z ręcznym rachunkiem z tabeli NN
i <- match("GC", NN$para)
stopifnot(abs(dg_koniec3("GC") - (NN$dH[i] - 310.15 * NN$dS[i] / 1000)) < 1e-9)
a <- analiza_startera("CCATGGGGAAGGTGAAGGTC")
stopifnot(!is.null(a$dg3), a$dg3 < 0)
cat("Testy stabilności końca 3' OK\n")
