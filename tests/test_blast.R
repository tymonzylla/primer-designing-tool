# Uruchom z głównego folderu:  Rscript tests/test_blast.R
# Testuje moduł BLAST bez internetu: odpowiedzi NCBI podmieniamy makietą.
# Test na prawdziwym NCBI: Rscript tests/test_ncbi_na_zywo.R
source("R/primer_design.R"); source("R/blast.R")

# --- 1. budowa zapytania i odczyt RID -------------------------------------------------
log_url <- character(0)
makieta <- function(adres, limit_s = 90) {
  log_url <<- c(log_url, adres)
  if (grepl("CMD=Put", adres)) return("<p><!--QBlastInfoBegin\n    RID = ABCD1234567\n    RTOE = 27\nQBlastInfoEnd\n-->")
  if (grepl("FORMAT_OBJECT=SearchInfo", adres)) return("QBlastInfoBegin\n\tStatus=WAITING\nQBlastInfoEnd")
  "x"
}
blast_pobierz <- makieta

o <- blast_wyslij("CCATGGGGAAGGTGAAGGTC", "AAATGAGCCCCAGCCTTCTC", "refseq_select_rna", "9606", "a@b.pl")
stopifnot(o$rid == "ABCD1234567", o$rtoe == 27)
u <- log_url[1]
stopifnot(grepl("CMD=Put", u), grepl("PROGRAM=blastn", u), grepl("TASK=blastn-short", u),
          grepl("DATABASE=refseq_select_rna", u), grepl("txid9606", u), grepl("tool=primer-designing-tool", u),
          grepl("email=a%40b.pl", u), grepl("%3EF", u), grepl("CCATGGGGAAGGTGAAGGTC", u))
# bez organizmu nie wysyłamy pustego ENTREZ_QUERY
log_url <- character(0)
invisible(blast_wyslij("ACGTACGTACGTACGTACGT", "TGCATGCATGCATGCATGCA", "nt", "", "a@b.pl"))
stopifnot(!grepl("ENTREZ_QUERY", log_url[1]), grepl("DATABASE=nt", log_url[1]))
stopifnot(inherits(try(blast_wyslij("A", "C", "zla_baza", "9606", "a@b.pl"), silent = TRUE), "try-error"))

# --- adres kontaktowy jest wymagany ---------------------------------------------------------
# NCBI blokuje adresy IP wysyłające zapytania bez kontaktu, więc jeden użytkownik bez e-maila
# mógłby odciąć od BLAST wszystkich pozostałych. Puste pole musi zatrzymać zapytanie.
stopifnot(poprawny_email("tymon.zylla@gmail.com"), poprawny_email(" a@b.pl "),
          !poprawny_email(""), !poprawny_email(NULL), !poprawny_email(NA),
          !poprawny_email("a@b"), !poprawny_email("brak"), !poprawny_email("a b@c.pl"),
          !poprawny_email("a@@b.pl"))
log_url <- character(0)
for (zly in list("", "   ", "nie-jest-mailem", "a@b")) {
  e <- try(blast_wyslij("ACGTACGTACGTACGTACGT", "TGCATGCATGCATGCATGCA", "nt", "", zly), silent = TRUE)
  stopifnot(inherits(e, "try-error"))
}
stopifnot(length(log_url) == 0)      # żadne z tych zapytań nie poszło do NCBI
# odmowa NCBI
blast_pobierz <- function(...) "<p>Message ID#99 Error: CPU usage limit exceeded</p>"
e <- try(blast_wyslij("A", "C", "nt", "9606", "a@b.pl"), silent = TRUE)
stopifnot(inherits(e, "try-error"), grepl("Message ID#99", e))
blast_pobierz <- makieta
stopifnot(blast_status("ABCD1234567") == "WAITING")
blast_pobierz <- function(...) "QBlastInfoBegin\n\tStatus=READY\n\tThereAreHits=yes\nQBlastInfoEnd"
stopifnot(blast_status("x") == "READY")
blast_pobierz <- function(...) "cos zupelnie innego"
stopifnot(blast_status("x") == "UNKNOWN")

# --- 2. parsowanie tabeli ---------------------------------------------------------------
tab <- paste(c(
  "# BLASTN 2.16.0+",
  "# Query: F",
  "# Database: refseq_select_rna",
  "# Fields: query acc.ver, subject acc.ver, % identity, alignment length, mismatches, gap opens, q. start, q. end, s. start, s. end, evalue, bit score",
  "# 4 hits found",
  "F\tNM_002046.7\t100.000\t20\t0\t0\t1\t20\t75\t94\t2e-05\t40.1",
  "R\tNM_002046.7\t100.000\t20\t0\t0\t1\t20\t411\t392\t2e-05\t40.1",
  "F\tNM_999999.1\t95.000\t20\t1\t0\t1\t20\t500\t519\t3e-03\t34.2",
  "R\tNM_999999.1\t95.000\t20\t1\t0\t1\t20\t900\t881\t3e-03\t34.2",
  "F\tNM_888888.1\t90.000\t15\t0\t0\t1\t15\t10\t24\t1e-01\t28.0",   # nie obejmuje końca 3' (q_do 15 < 20)
  "R\tNM_888888.1\t95.000\t20\t1\t0\t1\t20\t300\t281\t3e-03\t34.2",
  ""), collapse = "\n")
d <- parsuj_tabular(tab)
stopifnot(nrow(d) == 6, identical(unique(d$starter), c("F", "R")), d$s_od[2] == 411, d$s_do[2] == 392,
          d$niedop[3] == 1, is.numeric(d$evalue))
stopifnot(nrow(parsuj_tabular("")) == 0, nrow(parsuj_tabular("# tylko komentarz")) == 0)
# nazwy nadane przez NCBI zamiast tych z FASTA
d2 <- parsuj_tabular("Query_1\tNM_1.1\t100\t20\t0\t0\t1\t20\t5\t24\t1e-5\t40\nQuery_2\tNM_1.1\t100\t20\t0\t0\t1\t20\t300\t281\t1e-5\t40")
stopifnot(identical(d2$starter, c("F", "R")))

# --- 3. miejsca startu -------------------------------------------------------------------
m <- miejsca_startu(d, 20L, 20L)
stopifnot(nrow(m) == 5)                                    # odpada trafienie bez końca 3'
stopifnot(all(m$dlugosc >= 20 | m$q_do == 20))
plus <- m[m$starter == "F" & m$sekwencja == "NM_002046.7", ]
minus <- m[m$starter == "R" & m$sekwencja == "NM_002046.7", ]
stopifnot(plus$nic == "+", minus$nic == "-", plus$poczatek5 == 75, minus$poczatek5 == 411)
stopifnot(nrow(miejsca_startu(d, 20L, 20L, max_niedop = 0)) == 2)   # tylko dopasowania bez niedopasowań

# --- 4. produkty ---------------------------------------------------------------------------
w <- produkty_blast(d, 20L, 20L)
stopifnot(nrow(w) == 2)
gapdh <- w[w$sekwencja == "NM_002046.7", ]
stopifnot(gapdh$produkt_pz == 337, gapdh$startery == "F+R", gapdh$niedop == 0)   # zgadza się z aplikacją
inny <- w[w$sekwencja == "NM_999999.1", ]
stopifnot(inny$produkt_pz == 401, inny$niedop == 2)
# NM_888888.1 nie daje produktu, bo starter F nie może tam zainicjować syntezy
stopifnot(!"NM_888888.1" %in% w$sekwencja)
# limit długości produktu
stopifnot(nrow(produkty_blast(d, 20L, 20L, max_produkt = 350)) == 1)
# produkt z dwóch takich samych starterów (F+F) też jest wykrywany
dff <- parsuj_tabular(paste(
  "F\tNM_7.1\t100\t20\t0\t0\t1\t20\t100\t119\t1e-5\t40",
  "F\tNM_7.1\t100\t20\t0\t0\t1\t20\t600\t581\t1e-5\t40", sep = "\n"))
wff <- produkty_blast(dff, 20L, 20L)
stopifnot(nrow(wff) == 1, wff$startery == "F+F", wff$produkt_pz == 501)
stopifnot(nrow(produkty_blast(parsuj_tabular(""), 20L, 20L)) == 0)

# --- 5. odsiewanie zamierzonego produktu -------------------------------------------------
stopifnot(nrow(odsiej_zamierzony(w, "NM_002046.7", 337L)) == 1)          # zostaje tylko obcy
stopifnot(nrow(odsiej_zamierzony(w, "NM_002046", 337L)) == 1)            # wersja bez numeru po kropce
stopifnot(nrow(odsiej_zamierzony(w, "ref|NM_002046.7|", 337L)) == 1)     # format z kreskami
stopifnot(nrow(odsiej_zamierzony(w, "NM_002046.7", 999L)) == 2)          # inna długość = to nie ten produkt
stopifnot(nrow(odsiej_zamierzony(w, NA_character_, 337L)) == 2)
stopifnot(grepl("^Brak produktów ubocznych", podsumuj_blast(odsiej_zamierzony(w[1, ], "NM_002046.7", 337L))))
stopifnot(grepl("Produkty uboczne: 1", podsumuj_blast(odsiej_zamierzony(w, "NM_002046.7", 337L))))
cat("Testy BLAST OK\n")

# --- 6. BLAST z obu zakładek (poziom aplikacji) -------------------------------------------
suppressMessages(library(shiny))
source("app.R", local = TRUE)
html <- function(x) paste(as.character(x), collapse = "")
TAB_APP <- paste(c(
  "F\tNM_002046.7\t100\t20\t0\t0\t1\t20\t75\t94\t2e-05\t40.1",
  "R\tNM_002046.7\t100\t20\t0\t0\t1\t20\t411\t392\t2e-05\t40.1",
  "F\tNM_777777.1\t95\t20\t1\t0\t1\t20\t50\t69\t3e-03\t34.2",
  "R\tNM_777777.1\t95\t20\t1\t0\t1\t20\t300\t281\t3e-03\t34.2"), collapse = "\n")
# W teście wynik jest gotowy od razu: odstęp między odpytaniami liczy się z zegara systemowego,
# więc czekanie na drugie odpytanie oznaczałoby realną minutę przestoju.
blast_pobierz <<- function(adres, limit_s = 90) {
  if (grepl("CMD=Put", adres)) return("RID = TEST1234567\nRTOE = 9")
  if (grepl("SearchInfo", adres)) return("Status=READY")
  TAB_APP
}
seq_t <- paste(readLines("data/przyklad.fasta")[-1], collapse = "")
wej <- list(zakladka = "sprawdz", wejscie = seq_t, zastosowanie = "pcr", baza = "",
  enz_f = "", klamra_f = "", enz_r = "", klamra_r = "", enz_pokaz = NULL,
  exon_tryb = "brak", zlacza_reczne = "", izo_tryb = "brak",
  prod_min = 70, prod_max = 1000, tm_min = 57, tm_max = 63, tm_opt = 60, tm_roznica = 3,
  dl_min = 18, dl_max = 25, dl_opt = 20, ile = 5, gc_min = 40, gc_max = 60,
  zakres_f = "", zakres_r = "", wlasny_f = "", wlasny_r = "", preferuj_3 = FALSE,
  na = 50, mg = 1.5, dntp = 0.6, oligo = 50, szablon2 = "", chk_f = "", chk_r = "",
  blast_baza = "refseq_select_rna", organizm = "9606", blast_email = "test@example.com",
  v_reakcji = 25, n_reakcji = 8, zapas = 10, cykli = 35, polimeraza = "taq",
  pcr_z_pary = FALSE, pcr_ta = 55, pcr_produkt = 500, start = 0, sprawdz = 0)
ustaw <- function(session, ...) do.call(session$setInputs, modifyList(wej, list(...), keep.null = TRUE))

testServer(server, {
  # bez obu starterów dostajemy czytelny komunikat, a przyciski startu zostają
  ustaw(session, sprawdz = 1, chk_f = "CCATGGGGAAGGTGAAGGTC")
  session$setInputs(blast_start_sprawdz = 1)
  st <- blast()
  stopifnot(!is.null(st$blad), grepl("oba startery", st$blad), st$skad == "sprawdz")
  h <- html(output$sprawdzenie)
  stopifnot(grepl("blast_start_sprawdz", h), !grepl("blast_start_projekt", h))   # bez duplikatu id
  # z obiema starterami, bez matrycy: nie wiemy, co jest celem
  ustaw(session, sprawdz = 2, chk_f = "CCATGGGGAAGGTGAAGGTC", chk_r = "AAATGAGCCCCAGCCTTCTC")
  session$setInputs(blast_start_sprawdz = 2)
  st <- blast()
  stopifnot(is.null(st$blad), st$rid == "TEST1234567", is.na(st$akcesja), st$skad == "sprawdz")
  for (i in 1:4) { session$elapse(6000); if (!is.null(blast()$wynik)) break }
  st <- blast()
  stopifnot(!is.null(st$wynik), nrow(st$wynik) == 2)          # nic nie odsiane: cel nieznany
  h <- html(output$sprawdzenie)
  stopifnot(grepl("Znalezione produkty: 2", h), grepl("nie wiem, który produkt", h),
            grepl("NM_002046.7", h))
  # panel nie pokazuje się w drugiej zakładce
  stopifnot(!grepl("TEST1234567", html(output$wyniki)))
  # wyjście awaryjne: odnośnik do strony NCBI z tym numerem RID
  stopifnot(grepl("blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&amp;RID=TEST1234567", h, fixed = TRUE),
            grepl("Otwórz na stronie NCBI", h))
  cat("  (zakładka sprawdzania: OK)\n")

  # Puste pole e-maila zatrzymuje zapytanie i mówi dlaczego, zamiast iść do NCBI bez kontaktu.
  # Ten sprawdzian jest na końcu, bo nadpisuje stan BLAST-a błędem.
  ustaw(session, sprawdz = 9, chk_f = "CCATGGGGAAGGTGAAGGTC", chk_r = "AAATGAGCCCCAGCCTTCTC",
        blast_email = "")
  session$setInputs(blast_start_sprawdz = 9)
  st <- blast()
  stopifnot(!is.null(st$blad), grepl("e-mail", st$blad), is.null(st$rid))
})

# adres wyniku na stronie NCBI
stopifnot(blast_url_wyniku("JSP7ZE0X016") == "https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&RID=JSP7ZE0X016",
          is.na(blast_url_wyniku("")), is.na(blast_url_wyniku(NA_character_)),
          is.na(blast_url_wyniku(NULL)), is.na(blast_url_wyniku(character(0))))
cat("Testy BLAST w aplikacji OK\n")

# --- 7. prawdziwa odpowiedź NCBI --------------------------------------------------------------
# tests/dane/blast_odpowiedz.txt to wycinek autentycznej odpowiedzi BLAST z 24.12.2026
# (startery GAPDH, baza refseq_select_rna). Pilnuje, żeby parser nie rozjechał się z formatem NCBI:
# otoczka HTML, linie komentarza, nazwy zapytań "F"/"R" i dwanaście kolumn rozdzielonych tabulatorem.
prawdziwa <- paste(readLines("tests/dane/blast_odpowiedz.txt", warn = FALSE), collapse = "\n")
dp <- parsuj_tabular(prawdziwa)
stopifnot(nrow(dp) == 12, identical(sort(unique(dp$starter)), c("F", "R")))
stopifnot(!anyNA(dp$q_od), !anyNA(dp$s_od), !anyNA(dp$evalue), !anyNA(dp$tozsamosc))
# otoczka HTML i komentarze nie trafiły do danych
stopifnot(!any(grepl("PRE|QBlast|^#", dp$sekwencja)))
# zamierzona para GAPDH: F na 75..94 (nić +), R na 411..392 (nić −)
gf <- dp[dp$starter == "F" & dp$sekwencja == "NM_002046.7", ]
gr <- dp[dp$starter == "R" & dp$sekwencja == "NM_002046.7", ]
stopifnot(nrow(gf) == 1, nrow(gr) == 1, gf$s_od == 75, gf$s_do == 94, gr$s_od == 411, gr$s_do == 392,
          gf$niedop == 0, gr$niedop == 0)
wp <- produkty_blast(dp, 20L, 20L)
stopifnot(nrow(wp) == 1, wp$sekwencja == "NM_002046.7", wp$produkt_pz == 337, wp$niedop == 0)
stopifnot(nrow(odsiej_zamierzony(wp, "NM_002046.7", 337L)) == 0)

# --- 8. produkt musi pomieścić oba startery ------------------------------------------------------
# dwa miejsca startu tak blisko siebie, że startery by na siebie nachodziły: to nie jest produkt
nachodzace <- parsuj_tabular(paste(
  "F\tNM_9.1\t100\t20\t0\t0\t1\t20\t100\t119\t1e-5\t40",
  "R\tNM_9.1\t100\t20\t0\t0\t1\t20\t114\t95\t1e-5\t40", sep = "\n"))
stopifnot(nrow(produkty_blast(nachodzace, 20L, 20L)) == 0)
# odsunięte o tyle, że oba się mieszczą: już jest produkt
rozsuniete <- parsuj_tabular(paste(
  "F\tNM_9.1\t100\t20\t0\t0\t1\t20\t100\t119\t1e-5\t40",
  "R\tNM_9.1\t100\t20\t0\t0\t1\t20\t139\t120\t1e-5\t40", sep = "\n"))
wr <- produkty_blast(rozsuniete, 20L, 20L)
stopifnot(nrow(wr) == 1, wr$produkt_pz == 40)
cat("Testy na prawdziwej odpowiedzi NCBI OK\n")
