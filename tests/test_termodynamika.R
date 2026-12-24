# Uruchom z głównego folderu:  Rscript tests/test_termodynamika.R
#
# Sprawdza liczby, które najłatwiej sprawdzić komuś z zewnątrz: temperaturę topnienia.
#
# tests/dane/tm_referencyjne.csv to wartości policzone niezależnie przez Biopython
# (Bio.SeqUtils.MeltingTemp.Tm_NN, tablica DNA_NN3 = Allawi i SantaLucia 1997, poprawka
# na sól metodą 5 = SantaLucia 1998). Nasz silnik musi je odtworzyć co do 0,01 °C.
# Dzięki temu test nie wymaga Pythona ani internetu, a wynik da się prześledzić do publikacji.
source("R/teksty.R"); source("R/primer_design.R")

ref <- read.csv("tests/dane/tm_referencyjne.csv", stringsAsFactors = FALSE)
stopifnot(nrow(ref) >= 150)
nasze <- mapply(function(s, na, oligo) tm_nn(s, na = na, mg = 0, dntp = 0, oligo = oligo),
                ref$sekwencja, ref$na_mM, ref$oligo_nM)
roznica <- abs(nasze - ref$tm_oczekiwane)
if (max(roznica) > 0.01) {
  i <- which.max(roznica)
  stop(sprintf("Tm rozjechało się z Biopythonem: %s (Na %d mM, starter %d nM): nasze %.4f, wzorzec %.4f",
               ref$sekwencja[i], ref$na_mM[i], ref$oligo_nM[i], nasze[i], ref$tm_oczekiwane[i]))
}
cat(sprintf("Tm zgodne z Biopythonem na %d przypadkach (najwieksza roznica %.5f C)\n",
            nrow(ref), max(roznica)))

# --- parametry nearest-neighbor: komplet i symetria ---------------------------------
# Każdy z 16 dinukleotydów musi być w tablicy, a wartość dla XY musi równać się wartości
# dla jego odwrotnego dopełnienia — na tym opiera się cały model.
wszystkie <- as.vector(outer(c("A","C","G","T"), c("A","C","G","T"), paste0))
stopifnot(setequal(NN$para, wszystkie), nrow(NN) == 16, !anyDuplicated(NN$para))
for (p in NN$para) {
  rc <- revcomp(p)
  stopifnot(NN$dH[NN$para == p] == NN$dH[NN$para == rc],
            NN$dS[NN$para == p] == NN$dS[NN$para == rc])
}
# wartości z tablicy ujednoliconej (SantaLucia 1998), wyrywkowo
stopifnot(NN$dH[NN$para == "AA"] == -7.9, NN$dS[NN$para == "AA"] == -22.2,
          NN$dH[NN$para == "CG"] == -10.6, NN$dS[NN$para == "CG"] == -27.2,
          NN$dH[NN$para == "GC"] == -9.8,  NN$dS[NN$para == "GC"] == -24.4,
          all(NN$dH < 0), all(NN$dS < 0))

# --- zachowanie Tm: kierunki zmian muszą być fizycznie sensowne ----------------------
p1 <- "ACGTACGTACGTACGTAC"
stopifnot(
  tm_nn(p1, na = 100) > tm_nn(p1, na = 50),              # więcej soli -> wyższe Tm
  tm_nn(p1, oligo = 500) > tm_nn(p1, oligo = 50),        # więcej startera -> wyższe Tm
  tm_nn(p1, mg = 3) > tm_nn(p1, mg = 1.5),               # więcej magnezu -> wyższe Tm
  tm_nn(p1, mg = 1.5, dntp = 1.4) < tm_nn(p1, mg = 1.5, dntp = 0.6),  # dNTP wiążą magnez
  tm_nn(strrep("GC", 10)) > tm_nn(strrep("AT", 10)),     # pary GC mocniejsze niż AT
  tm_nn(strrep("ACGT", 6)) > tm_nn(strrep("ACGT", 4)))   # dłuższy starter -> wyższe Tm
# dNTP nie mogą zabrać więcej magnezu, niż go jest (ujemny pierwiastek)
stopifnot(is.finite(tm_nn(p1, mg = 0.5, dntp = 5)), tm_nn(p1, mg = 0.5, dntp = 5) == tm_nn(p1, mg = 0, dntp = 0))

# --- stabilność końca 3' ------------------------------------------------------------
# dG liczymy z tych samych tablic; koniec bogaty w GC musi wyjść bardziej ujemny niż AT.
stopifnot(dg_koniec3("AAAAAAAAAAAAAAAGGGCC") < dg_koniec3("GGGGGGGGGGGGGGGAATTA"),
          dg_koniec3("ACGTACGTACGTACGTACGT", ile = 5) == dg_koniec3("TTTTTTTTTTTTTTTTACGT", ile = 5),
          is.na(dg_koniec3("A")), dg_koniec3("GC") < 0)
# ręcznie: dG dla GGGCC = GG + GG + GC + CC przy 37 st. C
reczne <- sum(c(-8.0, -8.0, -9.8, -8.0) - 310.15 * c(-19.9, -19.9, -24.4, -19.9) / 1000)
stopifnot(abs(dg_koniec3("AAAAAAAAAAAAAAAGGGCC", ile = 5) - reczne) < 1e-9)

cat("Testy termodynamiki OK\n")
