# Uruchom z głównego folderu:  Rscript tests/test_odpornosc.R
# Odporność na dziwne dane: aplikacja ma zawsze odpowiedzieć zrozumiałym komunikatem
# albo poprawnym wynikiem, nigdy surowym błędem R ani pustym ekranem.
# Bez internetu — pobieranie jest zablokowane, więc wszystko liczy się lokalnie.
suppressMessages(library(shiny))
source("app.R", local = TRUE)
pobierz_tekst <- function(url) stop("siec wylaczona w tescie")

sekw <- paste(readLines("data/przyklad.fasta", warn = FALSE)[-1], collapse = "")
blad <- function(kod) tryCatch({ kod; "" }, error = function(e) conditionMessage(e))

# --- 1. odwrócone zakresy. W R zapis 30:15 liczy w dół, więc bez jawnego sprawdzenia
# silnik po cichu projektował startery długości 15-30 i ignorował to, o co proszono.
stopifnot(
  grepl("odwrócony", blad(zaprojektuj_startery(sekw, dl_min = 30, dl_max = 15, ile = 2))),
  grepl("odwrócony", blad(zaprojektuj_startery(sekw, tm_min = 70, tm_max = 50, ile = 2))),
  grepl("odwrócony", blad(zaprojektuj_startery(sekw, gc_min = 80, gc_max = 20, ile = 2))),
  grepl("odwrócony", blad(zaprojektuj_startery(sekw, produkt = c(900, 100), ile = 2))),
  nrow(zaprojektuj_startery(sekw, ile = 3)) == 3,                   # poprawne nadal działa
  nrow(zaprojektuj_startery(sekw, dl_min = 18, dl_max = 18, ile = 2)) > 0)   # równe granice są OK

# --- 2. nieznany enzym nie może przejść po cichu
stopifnot(grepl("Nie znam enzymu", blad(zbuduj_ogon("NieMaTakiego", ""))),
          zbuduj_ogon("BamHI", "cagtca") == "CAGTCAGGATCC",
          zbuduj_ogon("", "cagtca") == "CAGTCA", zbuduj_ogon("", "") == "")

# --- 3. przemiał dziwnych danych przez całą aplikację --------------------------------
dom <- list(zakladka = "projekt", wejscie = sekw, zastosowanie = "pcr", baza = "",
  enz_f = "", klamra_f = "", enz_r = "", klamra_r = "", enz_pokaz = NULL,
  prod_min = 70, prod_max = 1000, tm_min = 57, tm_max = 63, tm_opt = 60, tm_roznica = 3,
  dl_min = 18, dl_max = 25, dl_opt = 20, ile = 5, gc_min = 40, gc_max = 60,
  zakres_f = "", zakres_r = "", wlasny_f = "", wlasny_r = "", preferuj_3 = FALSE,
  na = 50, mg = 1.5, dntp = 0.6, oligo = 50, szablon2 = "", chk_f = "", chk_r = "",
  exon_tryb = "brak", zlacza_reczne = "", izo_tryb = "brak", tylko_cds = FALSE,
  organizm = "9606", blast_baza = "refseq_select_rna", blast_email = "test@example.com",
  panel_geny = "", panel_prod_min = 70, panel_prod_max = 250, panel_rozrzut = 2,
  panel_qpcr = TRUE, panel_multipleks = FALSE, panel_roznica = 40,
  v_reakcji = 25, n_reakcji = 1, zapas_proc = 10, polimeraza = "taq", cykli = 35,
  pcr_z_pary = FALSE, pcr_ta = 55, pcr_produkt = 500)

wybuchy <- character(0); sprawdzonych <- 0L; licznik <- 0L
# Gdy tekst ma dwa pola, a kod podaje trzy, R tylko ostrzega i po cichu gubi wartosc - tak
# wlasnie przeszla bokiem liczba kcal/mol w podpisach rysunkow. Lapiemy te ostrzezenia
# podczas przebiegu interfejsu i traktujemy jak blad.
zle_formaty <- character(0)
withCallingHandlers(
testServer(server, {
  probuj <- function(co, opis, ustawienia, czytaj) {
    licznik <<- licznik + 1L; sprawdzonych <<- sprawdzonych + 1L
    ustawienia$start <- licznik; ustawienia$sprawdz <- licznik; ustawienia$panel_start <- licznik
    do.call(session$setInputs, modifyList(dom, ustawienia, keep.null = TRUE))
    r <- tryCatch(czytaj(), error = function(e) structure(conditionMessage(e), class = "wybuch"))
    if (inherits(r, "wybuch"))
      return(wybuchy <<- c(wybuchy, sprintf("%s / %s: %s", co, opis, as.character(r))))
    # wynik bez błędu musi dać się jeszcze wyrysować
    h <- tryCatch(paste(as.character(switch(co, projekt = output$wyniki,
                        sprawdz = output$sprawdzenie, panel = output$panel_wynik)), collapse = ""),
                  error = function(e) structure(conditionMessage(e), class = "wybuch"))
    if (inherits(h, "wybuch"))
      wybuchy <<- c(wybuchy, sprintf("%s / %s (rysowanie): %s", co, opis, as.character(h)))
    else if (!nzchar(h)) wybuchy <<- c(wybuchy, sprintf("%s / %s: pusty ekran", co, opis))
    invisible(NULL)
  }

  dziwne <- list("pusta" = "", "same spacje" = "   ", "za krotka" = "ACGT",
    "same N" = strrep("N", 300), "polowa N" = paste0(strrep("N", 150), substr(sekw, 1, 150)),
    "male litery" = tolower(sekw), "z U zamiast T" = chartr("T", "U", sekw),
    "ze spacjami i enterami" = gsub("(.{10})", "\\1 \n", sekw),
    "fasta z dwoma rekordami" = paste0(">a\n", substr(sekw, 1, 200), "\n>b\n", substr(sekw, 1, 200)),
    "sam naglowek fasta" = ">tylko naglowek", "nazwa ze spacja" = "GAP DH",
    "nazwa z srednikiem" = "GAPDH; DROP TABLE", "znaki specjalne" = "<script>alert(1)</script>",
    "sama kreska" = "-", "bardzo dluga sekwencja" = strrep(substr(sekw, 1, 170), 60))
  for (n in names(dziwne)) probuj("projekt", n, list(wejscie = dziwne[[n]]), function() wynik())

  liczby <- list("prod_min > prod_max" = list(prod_min = 900, prod_max = 100),
    "tm_min > tm_max" = list(tm_min = 70, tm_max = 50),
    "gc_min > gc_max" = list(gc_min = 80, gc_max = 20),
    "dl_min > dl_max" = list(dl_min = 30, dl_max = 15),
    "ujemna dlugosc" = list(prod_min = -100, prod_max = -10),
    "zero par" = list(ile = 0), "ogromna liczba par" = list(ile = 1e6),
    "NA w parametrze" = list(tm_opt = NA), "NA w soli" = list(na = NA),
    "zero soli" = list(na = 0, mg = 0, dntp = 0, oligo = 0),
    "ujemne stezenia" = list(na = -50, mg = -1),
    "ogromny produkt" = list(prod_min = 1e9, prod_max = 1e10),
    "dl_opt poza zakresem" = list(dl_opt = 90), "tm_roznica ujemna" = list(tm_roznica = -5),
    "zakres w zlej skladni" = list(zakres_f = "abc"), "zakres odwrocony" = list(zakres_f = "400-100"),
    "zakres poza sekwencja" = list(zakres_f = "9000-9999"),
    "klamra ze znakami" = list(enz_f = "BamHI", klamra_f = "!@#"),
    "bardzo dluga klamra" = list(enz_f = "BamHI", klamra_f = strrep("ACGT", 30)))
  for (n in names(liczby)) probuj("projekt", n, liczby[[n]], function() wynik())

  startery <- list("oba puste" = list(chk_f = "", chk_r = ""),
    "starter za krotki" = list(chk_f = "ACGT"),
    "starter z N" = list(chk_f = "ACGTACGTACGTACGTNNNN"),
    "starter dluzszy niz matryca" = list(chk_f = strrep("ACGT", 20), szablon2 = "ACGTACGTACGTACGTACGT"),
    "F i R takie same" = list(chk_f = substr(sekw, 1, 20), chk_r = substr(sekw, 1, 20), szablon2 = sekw),
    "startery nie z tej matrycy" = list(chk_f = strrep("AC", 10), chk_r = strrep("GT", 10), szablon2 = sekw),
    "matryca pusta a startery sa" = list(chk_f = substr(sekw, 1, 20), szablon2 = ""),
    "starter z malych liter" = list(chk_f = tolower(substr(sekw, 1, 20)), szablon2 = sekw),
    "starter ze spacjami" = list(chk_f = gsub("(..)", "\\1 ", substr(sekw, 1, 20)), szablon2 = sekw))
  for (n in names(startery))
    probuj("sprawdz", n, c(list(zakladka = "sprawdz"), startery[[n]]), function() sprawdzenie())

  panele <- list("puste wiersze" = list(panel_geny = "\n\n\n"),
    "przecinki i srednki" = list(panel_geny = ",,;;"),
    "sekwencja w trybie qpcr" = list(panel_geny = sekw),
    "sekwencja bez qpcr" = list(panel_geny = sekw, panel_qpcr = FALSE),
    "dwie sekwencje" = list(panel_geny = paste0(sekw, "\n", substr(sekw, 20, 169)), panel_qpcr = FALSE),
    "za duzo genow" = list(panel_geny = paste(sprintf("GEN%02d", 1:11), collapse = "\n")),
    "rozrzut ujemny" = list(panel_geny = sekw, panel_qpcr = FALSE, panel_rozrzut = -5),
    "rozrzut NA" = list(panel_geny = sekw, panel_qpcr = FALSE, panel_rozrzut = NA),
    "roznica ujemna" = list(panel_geny = sekw, panel_qpcr = FALSE, panel_multipleks = TRUE, panel_roznica = -10),
    "roznica NA" = list(panel_geny = sekw, panel_qpcr = FALSE, panel_multipleks = TRUE, panel_roznica = NA),
    "ogromna roznica" = list(panel_geny = sekw, panel_qpcr = FALSE, panel_multipleks = TRUE, panel_roznica = 1e6))
  for (n in names(panele))
    probuj("panel", n, c(list(zakladka = "panel"), panele[[n]]), function() panel_dane())

  # komunikaty, na których nam zależy, muszą być konkretne, a nie ogólne
  do.call(session$setInputs, modifyList(dom, list(zakladka = "panel", panel_start = 900L,
    panel_geny = sekw, panel_qpcr = FALSE, panel_rozrzut = -5), keep.null = TRUE))
  stopifnot(grepl("nieujemn", panel_dane()$blad))
})

, warning = function(w) {
  if (grepl("not used by format|arguments not used|too few arguments", conditionMessage(w)))
    zle_formaty <<- c(zle_formaty, conditionMessage(w))
  invokeRestart("muffleWarning")
})
if (length(zle_formaty))
  stop("Teksty o niezgodnej liczbie pol: ", paste(unique(zle_formaty), collapse = " | "))
if (length(wybuchy)) { cat("WYBUCHY:\n"); cat(paste0(" - ", wybuchy, collapse = "\n"), "\n"); stop("sa wybuchy") }
cat(sprintf("Testy odpornosci OK (%d przypadkow, zadnego wybuchu)\n", sprawdzonych))
