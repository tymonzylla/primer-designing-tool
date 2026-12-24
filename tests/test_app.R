# Uruchom z głównego folderu:  Rscript tests/test_app.R   (sprawdza logikę serwera aplikacji bez przeglądarki)
suppressMessages(library(shiny))
source("app.R", local = TRUE)
seq_testowa <- paste(readLines("data/przyklad.fasta")[-1], collapse = "")
domyslne_wej <- list(zakladka = "projekt", wejscie = seq_testowa, zastosowanie = "pcr", baza = "",
  enz_f = "", klamra_f = "", enz_r = "", klamra_r = "", enz_pokaz = NULL,
  exon_tryb = "brak", zlacza_reczne = "", izo_tryb = "brak",
  prod_min = 70, prod_max = 1000, tm_min = 57, tm_max = 63, tm_opt = 60, tm_roznica = 3,
  dl_min = 18, dl_max = 25, dl_opt = 20, ile = 5, gc_min = 40, gc_max = 60,
  zakres_f = "", zakres_r = "", wlasny_f = "", wlasny_r = "", preferuj_3 = FALSE,
  na = 50, mg = 1.5, dntp = 0.6, oligo = 50, szablon2 = "", chk_f = "", chk_r = "")
ustaw <- function(session, ...) do.call(session$setInputs, modifyList(domyslne_wej, list(...), keep.null = TRUE))
html <- function(x) paste(as.character(x), collapse = "")

testServer(server, {
  # 1. zwykłe projektowanie
  ustaw(session, start = 1, sprawdz = 0)
  r <- wynik(); stopifnot(is.null(r$blad), nrow(r$w) == 5, all(r$w$produkt_calk == r$w$produkt_pz))
  h <- html(output$wyniki); stopifnot(grepl("wybierz\\(3\\)", h), !grepl("class=\"karty\"", h))
  stopifnot(grepl("class=\"por\"", h), grepl("sortuj\\(this\\)", h), grepl("data-para=\"5\"", h), grepl("Produkt \\(pz\\)", h))
  stopifnot(grepl("Wybrana para: 1", html(output$szczegoly)), grepl("svg", html(output$szczegoly)))
  # wybór pary
  session$setInputs(wybor = 3L); stopifnot(sel() == 3L)
  d <- html(output$szczegoly); stopifnot(grepl("Wybrana para: 3", d), grepl("class='k2'", d))
  # eksport
  plik <- tempfile(fileext = ".csv"); output$zamowienie  # uruchamia handler
  # 2. ogony: BamHI/EcoRI z klamrą
  ustaw(session, start = 2, enz_f = "BamHI", klamra_f = "cagtca", enz_r = "EcoRI", klamra_r = "ctgaca")
  r <- wynik(); stopifnot(is.null(r$blad), all(r$w$ogon_f == "CAGTCAGGATCC"), all(r$w$ogon_r == "CTGACAGAATTC"),
                          all(r$w$produkt_calk == r$w$produkt_pz + 24), sel() == 1L)
  d <- html(output$szczegoly); stopifnot(grepl("class=\"ogon\"", d), grepl("BamHI", d), grepl("EcoRI", d))
  # 3. błędy
  ustaw(session, start = 3, klamra_f = "XYZ"); stopifnot(grepl("tylko A, C, G, T", wynik()$blad))
  ustaw(session, start = 4, wejscie = "data/przyklad.fasta"); stopifnot(grepl("nie nazwę pliku", wynik()$blad))
  ustaw(session, start = 5, baza = "R/narzedzia.R"); stopifnot(grepl("accession", wynik()$blad))
  ustaw(session, start = 6, wejscie = ""); stopifnot(grepl("Wklej", wynik()$blad))
  ustaw(session, start = 7, oligo = 0); stopifnot(grepl("Warunki reakcji", wynik()$blad))
  ustaw(session, start = 8, ile = 99); stopifnot(grepl("od 1 do 30", wynik()$blad))
  # 4. sprawdzanie własnych starterów
  r0 <- zaprojektuj_startery(seq_testowa, ile = 1)
  ustaw(session, start = 8, sprawdz = 1, zakladka = "sprawdz", chk_f = r0$forward, chk_r = r0$reverse, szablon2 = seq_testowa)
  s <- sprawdzenie(); stopifnot(is.null(s$blad), length(s$startery) == 2, s$para$produkty$produkt_pz[1] == r0$produkt_pz)
  h <- html(output$sprawdzenie); stopifnot(grepl("Forward", h), grepl("Reverse", h), grepl("Długość", h), grepl("Ta ≈", h))
  ustaw(session, sprawdz = 2, chk_f = r0$forward, chk_r = "", szablon2 = "")      # sam forward, bez matrycy
  s <- sprawdzenie(); stopifnot(is.null(s$para), length(s$startery) == 1); html(output$sprawdzenie)
  ustaw(session, sprawdz = 3, chk_f = "", chk_r = ""); stopifnot(grepl("co najmniej jeden", sprawdzenie()$blad))
  ustaw(session, sprawdz = 4, chk_f = "ACGTNNACGTACGT"); stopifnot(grepl("tylko A, C, G, T", sprawdzenie()$blad))
  ustaw(session, sprawdz = 5, chk_f = "ACGTACGTACGTACGTAC", szablon2 = "R/narzedzia.R")
  stopifnot(grepl("nie nazwę pliku", sprawdzenie()$blad))
})
cat("Testy aplikacji OK\n")

# --- adres strony nie może nieść adresu e-mail --------------------------------------------
# Adres niesie ustawienia formularza, żeby po rozłączeniu dało się wrócić do swojej pracy,
# a gotowy zestaw wysłać linkiem. Link bywa przekazywany dalej, więc e-mail podany do BLAST
# musi zostać poza nim. Sprawdzamy to na źródle, bo to warunek, którego nie wolno zgubić.
zrodlo <- paste(readLines("app.R", warn = FALSE, encoding = "UTF-8"), collapse = "\n")
wykluczone <- regmatches(zrodlo, regexpr("POLA_POZA_ADRESEM <- c\\((?s).*?\\)\\n", zrodlo, perl = TRUE))
stopifnot(length(wykluczone) == 1, grepl('"blast_email"', wykluczone, fixed = TRUE))
# Przyciski też, bo zapisany numer kliknięcia uruchamiałby obliczenia zaraz po wejściu z linku
for (guzik in c("start", "sprawdz", "panel_start"))
  stopifnot(grepl(sprintf('"%s"', guzik), wykluczone, fixed = TRUE))
# Obserwator zastosowania musi mieć ignoreInit, inaczej nadpisze przywrócone z adresu
# długości produktu wartością domyślną
stopifnot(grepl("observeEvent(input$zastosowanie", zrodlo, fixed = TRUE),
          grepl("}, ignoreInit = TRUE)", zrodlo, fixed = TRUE))
cat("Testy adresu z ustawieniami OK\n")

# --- każde pole liczbowe ma podpowiedź -----------------------------------------------------
# Pola zaawansowane bez wyjaśnienia są bezużyteczne dla kogoś, kto nie zna się na rzeczy,
# a przy dokładaniu nowego pola łatwo o podpowiedzi zapomnieć. Stąd ten test.
uzyte_pola <- unique(sub('"$', "", sub('^liczba\\("', "",
  regmatches(zrodlo, gregexpr('liczba\\("[a-z_0-9]+"', zrodlo))[[1]])))
bez_podpowiedzi <- setdiff(sub("^panel_(prod_(min|max))$", "\\1", uzyte_pola), names(PODPOWIEDZI))
if (length(bez_podpowiedzi))
  stop("Pola liczbowe bez podpowiedzi: ", paste(bez_podpowiedzi, collapse = ", "))
stopifnot(length(uzyte_pola) >= 20)
# Podpowiedź musi być zdaniem, a nie powtórzeniem etykiety
for (k in PODPOWIEDZI) stopifnot(nchar(tlumacz(k)) > 30)
cat("Testy podpowiedzi przy polach OK\n")
