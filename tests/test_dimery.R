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

# --- 3. rysunek pokazuje TĘ strukturę, którą wyceniliśmy -----------------------------
# To jest najważniejszy niezmiennik tego pliku. Do wersji 1.0 rysunek wybierał ułożenie
# z najdłuższym ciągiem komplementarnych zasad, a liczba obok pochodziła z ułożenia
# o najniższej energii - i w czterech przypadkach na dziesięć były to różne układy.
set.seed(11)
los <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
for (i in 1:40) {
  x <- los(sample(16:24, 1)); y <- los(sample(16:24, 1))
  dd <- najlepszy_dimer(x, y)
  stopifnot(abs(dd$dg - dg_dimer(x, y)) < 1e-9)              # rysunek zgadza się z oceną
  if (dd$dg < 0) {
    stopifnot(dd$pary >= 2, dd$ciag >= 2, dd$ciag <= dd$pary)
    stopifnot(sprawdz_rysunek(rysuj_dimer(x, y, dd$przesuniecie)) == dd$pary)
  }
  ds <- najlepszy_dimer(x, x)
  stopifnot(abs(ds$dg - dg_dimer(x, x)) < 1e-9)
  if (ds$dg < 0) stopifnot(sprawdz_rysunek(rysuj_dimer(x, x, ds$przesuniecie)) == ds$pary)
}

# --- 4. wariant z końcem 3' ----------------------------------------------------------
# To zawężenie, więc struktura nie może wyjść stabilniejsza niż bez warunku
for (i in 1:25) {
  x <- los(20); y <- los(20)
  stopifnot(najlepszy_dimer(x, y, tylko_koniec3 = TRUE)$dg >= najlepszy_dimer(x, y)$dg - 1e-9)
}

# --- 5. spinki ------------------------------------------------------------------------
stopifnot(is.null(najlepsza_spinka("AAAAAAAAAAAAAAAA")), is.null(najlepsza_spinka("ACGT")))
s <- najlepsza_spinka("GGGCAAAAGCCC")
stopifnot(!is.null(s), abs(s$dg - dg_spinka("GGGCAAAAGCCC")) < 1e-9)
s2 <- najlepsza_spinka("GGGGCCCCAAATTTGGGGCCCC")
stopifnot(!is.null(s2), s2$dlugosc >= 4, s2$petla >= 3)

# rysunek spinki: kreski muszą odpowiadać sparowanym ramionom trzonu
sprawdz_spinke <- function(p) {
  s <- najlepsza_spinka(p)
  if (is.null(s)) return(invisible(NULL))
  stopifnot(abs(s$dg - dg_spinka(p)) < 1e-9)       # rysunek zgadza się z oceną
  z <- znaki(p)
  lewa <- z[s$lewy:(s$lewy + s$dlugosc - 1L)]
  prawa <- z[(s$prawy + s$dlugosc - 1L):s$prawy]
  stopifnot(all(komplementarne(lewa, prawa)))      # trzon naprawdę się paruje
  stopifnot(s$petla >= 3, s$prawy > s$lewy + s$dlugosc - 1L)
  r <- rysuj_spinke(p, s)
  stopifnot(length(r) == 3, sum(znaki(r[2]) == "|") == s$dlugosc)
  stopifnot(grepl(paste(lewa, collapse = ""), r[1], fixed = TRUE),
            grepl(paste(prawa, collapse = ""), r[3], fixed = TRUE))
}
for (p in c("GGGCAAAAGCCC", "GGGGCCCCAAATTTGGGGCCCC", "ACGTTTTTTTTACGT",
            "TTGGGGCCCCAAAGGGGCCCCAA")) sprawdz_spinke(p)
for (i in 1:60) sprawdz_spinke(los(sample(18:25, 1)))

# --- 6. stare kryterium nie moze wrocic tylnymi drzwiami -------------------------------
# Funkcje liczace dlugosc ciagu komplementarnych zasad zostaly usuniete z silnika.
stopifnot(!exists("max_komplementarnosc", mode = "function"),
          !exists("ma_hairpin", mode = "function"))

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
