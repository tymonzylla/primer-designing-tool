# Projektuje startery naszym silnikiem na zestawie z 01_pobierz.R.
#
# Uczciwość porównania: Primer3 nie wie nic o granicach eksonów, więc tutaj TEŻ ich nie
# używamy (kara_bez_zlacza = 0, zlacza puste). Porównujemy same silniki doboru, a nie
# funkcje, których druga strona nie ma. To, że mamy tryb eksonów, jest osobną sprawą.
setwd(if (basename(getwd()) == "benchmark") ".." else ".")
invisible(lapply(list.files("R", full.names = TRUE), source))

geny <- read.csv("benchmark/geny.csv", stringsAsFactors = FALSE)
OGR <- list(dl_min = 18, dl_opt = 20, dl_max = 25,
            tm_min = 57, tm_opt = 60, tm_max = 63,
            gc_min = 40, gc_max = 60, produkt = c(100, 300), ile = 5)

wiersze <- list(); czasy <- numeric(nrow(geny))
for (i in seq_len(nrow(geny))) {
  t0 <- Sys.time()
  w <- tryCatch(do.call(zaprojektuj_startery,
                        c(list(wejscie = geny$sekwencja[i], kara_bez_zlacza = 0), OGR)),
                error = function(e) NULL)
  czasy[i] <- as.numeric(Sys.time() - t0, units = "secs")
  if (is.null(w) || !nrow(w)) {
    wiersze[[length(wiersze) + 1]] <- data.frame(gen = geny$gen[i], nr = NA_integer_,
      forward = NA_character_, reverse = NA_character_, tm_f = NA_real_, tm_r = NA_real_,
      produkt_pz = NA_integer_, start_f = NA_integer_, koniec_r = NA_integer_,
      czas_s = czasy[i], stringsAsFactors = FALSE)
    next
  }
  for (j in seq_len(nrow(w)))
    wiersze[[length(wiersze) + 1]] <- data.frame(gen = geny$gen[i], nr = j,
      forward = w$forward[j], reverse = w$reverse[j], tm_f = w$tm_f[j], tm_r = w$tm_r[j],
      produkt_pz = w$produkt_pz[j], start_f = w$start_f[j], koniec_r = w$koniec_r[j],
      czas_s = czasy[i], stringsAsFactors = FALSE)
}
d <- do.call(rbind, wiersze)
write.csv(d, "benchmark/nasze.csv", row.names = FALSE)
znalezione <- length(unique(d$gen[!is.na(d$nr)]))
cat(sprintf("Nasz silnik: para znaleziona dla %d z %d genow, laczny czas %.1f s (mediana %.2f s/gen)\n",
            znalezione, nrow(geny), sum(czasy), median(czasy)))
