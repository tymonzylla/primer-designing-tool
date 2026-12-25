# Specyficzność przez prawdziwy BLAST w NCBI (v0.6). Tylko base R.
# Wymaga wcześniej wczytanego R/primer_design.R.
#
# Jak to działa: BLAST w NCBI jest asynchroniczny. Wysyłamy zapytanie (dostajemy RID),
# potem co jakiś czas pytamy o status, a gdy jest gotowy, pobieramy wyniki. Publiczna kolejka
# potrafi liczyć kilka minut, dlatego aplikacja nie czeka w pętli, tylko odpytuje co kilkanaście sekund.
#
# Zasady NCBI, których trzymają się te funkcje: nie częściej niż jedno zapytanie na 10 sekund,
# jeden RID odpytywany nie częściej niż raz na minutę, oraz parametry tool i email.

BLAST_URL <- "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
BLAST_TOOL <- "primer-designing-tool"
BLAST_ODSTEP_S <- 60      # minimalny odstęp między pytaniami o ten sam RID

# Bazy od najszybszej do najwolniejszej. refseq_select_rna ma jeden transkrypt na gen,
# więc wystarcza do pytania "czy startery trafiają w inny gen" i wraca najszybciej.
BLAST_BAZY_KLUCZE <- c(refseq_select_rna = "blast_baza_select", refseq_rna = "blast_baza_rna", nt = "blast_baza_nt")
blast_bazy <- function() setNames(vapply(BLAST_BAZY_KLUCZE, tlumacz, ""), names(BLAST_BAZY_KLUCZE))

# Najczęstsze organizmy; wartość to identyfikator taksonomiczny NCBI
BLAST_ORGANIZMY_KLUCZE <- c("9606" = "org_czlowiek", "10090" = "org_mysz", "10116" = "org_szczur",
  "7955" = "org_danio", "7227" = "org_muszka", "6239" = "org_nicien", "4932" = "org_drozdze",
  "562" = "org_ecoli", "3702" = "org_rzodkiewnik")
# Nazwy lacinskie dla Primer-BLAST: jego pole ORGANISM przyjmuje nazwe gatunku, a nie taxid.
# Dla wlasnego taxid zostawiamy puste - lepiej, zeby uzytkownik wpisal gatunek na stronie
# NCBI sam, niz zebysmy wyslali tam cos, czego nie umiemy sprawdzic.
BLAST_ORGANIZMY_LAC <- c("9606" = "Homo sapiens", "10090" = "Mus musculus",
  "10116" = "Rattus norvegicus", "7955" = "Danio rerio", "7227" = "Drosophila melanogaster",
  "6239" = "Caenorhabditis elegans", "4932" = "Saccharomyces cerevisiae",
  "562" = "Escherichia coli", "3702" = "Arabidopsis thaliana")

PRIMER_BLAST_URL <- "https://www.ncbi.nlm.nih.gov/tools/primer-blast/primertool.cgi"

# Formularz, ktory otwiera Primer-BLAST z juz wpisanymi starterami. Musi byc formularzem
# POST, a nie linkiem: primertool.cgi oczekuje pol w tresci zadania. Wysylamy czesc
# przylaczajaca sie do matrycy, bo tylko ona decyduje o specyficznosci - ogon 5' sie nie paruje.
primer_blast_formularz <- function(forward, reverse, taxid = "9606", baza = "refseq_rna",
                                   etykieta = "Primer-BLAST") {
  pola <- list(PRIMER_LEFT_INPUT = forward, PRIMER_RIGHT_INPUT = reverse,
               PRIMER_SPECIFICITY_DATABASE = baza, SEARCH_SPECIFIC_PRIMER = "on",
               PRIMER_PRODUCT_MIN = "70", PRIMER_PRODUCT_MAX = "4000",
               ORGANISM = unname(BLAST_ORGANIZMY_LAC[taxid]))
  pola <- pola[!vapply(pola, function(x) is.null(x) || is.na(x) || !nzchar(x), TRUE)]
  shiny::tags$form(
    action = PRIMER_BLAST_URL, method = "post", target = "_blank", rel = "noopener noreferrer",
    class = "pb-form",
    lapply(names(pola), function(k)
      shiny::tags$input(type = "hidden", name = k, value = pola[[k]])),
    shiny::tags$button(type = "submit", class = "kopiuj", etykieta))
}

blast_organizmy <- function()
  setNames(vapply(BLAST_ORGANIZMY_KLUCZE, tlumacz, ""), names(BLAST_ORGANIZMY_KLUCZE))

# Jedyne miejsce łączące się z siecią (testy podmieniają tę funkcję)
blast_pobierz <- function(adres, limit_s = 90) {
  stary <- getOption("timeout")
  options(timeout = limit_s)
  on.exit(options(timeout = stary), add = TRUE)
  con <- url(adres, open = "r")
  on.exit(close(con), add = TRUE)
  paste(readLines(con, warn = FALSE), collapse = "\n")
}

param <- function(...) {
  p <- c(...)
  p <- p[nzchar(p)]
  paste(sprintf("%s=%s", names(p), vapply(p, utils::URLencode, "", reserved = TRUE, USE.NAMES = FALSE)),
        collapse = "&")
}

# Wysyła parę starterów jako jedno zapytanie (NCBI prosi, by łączyć krótkie zapytania).
# Zwraca listę: rid (identyfikator) i rtoe (szacowany czas w sekundach — bywa mocno zawyżony).
# Prosty test składni adresu: ma sens tylko taki, bo i tak nie sprawdzimy, czy adres istnieje.
# Chodzi o to, żeby do NCBI nie poszło puste pole ani "a@b".
poprawny_email <- function(x) {
  x <- trimws(if (is.null(x)) "" else as.character(x))
  length(x) == 1 && nzchar(x) &&
    grepl("^[^[:space:]@]+@[^[:space:]@]+\\.[A-Za-z]{2,}$", x)
}

blast_wyslij <- function(forward, reverse, baza = "refseq_select_rna", taxid = "9606",
                         email = "", max_trafien = 100) {
  if (!baza %in% names(BLAST_BAZY_KLUCZE)) stop(tlumacz("blad_baza_blast", baza))
  # NCBI wymaga adresu kontaktowego przy korzystaniu z BLAST URL API i blokuje adresy IP,
  # które wysyłają zapytania bez niego. Bez tego pojedynczy użytkownik mógłby odciąć od BLAST
  # wszystkich pozostałych, więc puste pole musi zatrzymać zapytanie, a nie je tylko osłabić.
  if (!poprawny_email(email)) stop(tlumacz("blad_blast_email"))
  zapytanie <- paste0(">F\n", forward, "\n>R\n", reverse, "\n")
  adres <- paste0(BLAST_URL, "?", param(
    CMD = "Put", PROGRAM = "blastn", TASK = "blastn-short", DATABASE = baza,
    QUERY = zapytanie,
    WORD_SIZE = "7",        # krótkie startery wymagają krótkiego słowa zasiewu
    EXPECT = "1000",        # luźny próg, żeby zobaczyć także słabe dopasowania
    FILTER = "F",           # bez maskowania regionów o niskiej złożoności
    HITLIST_SIZE = as.character(max_trafien),
    ENTREZ_QUERY = if (nzchar(taxid)) paste0("txid", taxid, "[ORGN]") else "",
    tool = BLAST_TOOL, email = email))
  odp <- blast_pobierz(adres)
  rid <- sub(".*RID = ([A-Za-z0-9_-]+).*", "\\1", odp)
  if (!grepl("RID = ", odp, fixed = TRUE) || !nzchar(rid) || identical(rid, odp)) {
    kom <- regmatches(odp, regexpr("Message ID#[0-9]+[^<\n]*", odp))
    stop(tlumacz("blad_blast_odmowa", if (length(kom)) paste0(": ", kom) else "."))
  }
  rtoe <- suppressWarnings(as.integer(sub(".*RTOE = ([0-9]+).*", "\\1", odp)))
  list(rid = rid, rtoe = if (is.na(rtoe)) NA_integer_ else rtoe)
}

# Adres zwykłej strony NCBI z wynikiem tego zapytania. Potrzebny jako wyjście awaryjne:
# kolejka potrafi trwać godzinami, a numer RID żyje na serwerze NCBI niezależnie od naszej karty.
blast_url_wyniku <- function(rid) {
  if (!length(rid) || is.na(rid) || !nzchar(rid)) return(NA_character_)
  paste0(BLAST_URL, "?CMD=Get&RID=", utils::URLencode(rid, reserved = TRUE))
}

# WAITING, READY, FAILED lub UNKNOWN (RID wygasł — NCBI trzyma wyniki ograniczony czas)
blast_status <- function(rid) {
  odp <- blast_pobierz(paste0(BLAST_URL, "?", param(CMD = "Get", FORMAT_OBJECT = "SearchInfo", RID = rid)))
  st <- regmatches(odp, regexpr("Status=[A-Z]+", odp))
  if (!length(st)) return("UNKNOWN")
  sub("Status=", "", st[1])
}

blast_wyniki_tekst <- function(rid, max_trafien = 100) {
  blast_pobierz(paste0(BLAST_URL, "?", param(
    CMD = "Get", RID = rid, FORMAT_TYPE = "Text", ALIGNMENT_VIEW = "Tabular",
    DESCRIPTIONS = as.character(max_trafien), ALIGNMENTS = as.character(max_trafien))), limit_s = 120)
}

# Tabela BLAST: 12 kolumn, linie zaczynające się od # to komentarze
parsuj_tabular <- function(txt) {
  puste <- data.frame(starter = character(0), sekwencja = character(0), tozsamosc = numeric(0),
                      dlugosc = integer(0), niedop = integer(0), przerwy = integer(0),
                      q_od = integer(0), q_do = integer(0), s_od = integer(0), s_do = integer(0),
                      evalue = numeric(0), stringsAsFactors = FALSE)
  linie <- strsplit(txt, "\n")[[1]]
  linie <- linie[nzchar(trimws(linie)) & !startsWith(linie, "#")]
  if (!length(linie)) return(puste)
  pola <- strsplit(linie, "\t")
  pola <- pola[lengths(pola) >= 11]
  if (!length(pola)) return(puste)
  licz <- function(i) suppressWarnings(as.numeric(vapply(pola, function(v) v[i], "")))
  # NCBI czasem zastępuje nazwy z FASTA własnymi (Query_1, Query_2), więc przyjmujemy oba warianty
  nazwa_startera <- function(x) {
    x <- sub("^(lcl\\||Query_)", "", x)
    ifelse(x %in% c("F", "1"), "F", ifelse(x %in% c("R", "2"), "R", x))
  }
  d <- data.frame(
    starter = nazwa_startera(vapply(pola, function(v) v[1], "")),
    sekwencja = vapply(pola, function(v) v[2], ""),
    tozsamosc = licz(3), dlugosc = as.integer(licz(4)), niedop = as.integer(licz(5)),
    przerwy = as.integer(licz(6)), q_od = as.integer(licz(7)), q_do = as.integer(licz(8)),
    s_od = as.integer(licz(9)), s_do = as.integer(licz(10)), evalue = licz(11),
    stringsAsFactors = FALSE)
  d[!is.na(d$q_od) & !is.na(d$s_od), ]
}

# Które trafienia mogą faktycznie zainicjować syntezę.
# Warunek: dopasowanie obejmuje koniec 3' startera (bez tego polimeraza nie wydłuży)
# i nie ma za dużo niedopasowań. Tabela BLAST nie mówi, gdzie leżą niedopasowania,
# więc pozycji niedopasowań w okolicy 3' nie sprawdzamy — to uproszczenie względem Primer-BLAST.
miejsca_startu <- function(d, dl_f, dl_r, max_niedop = 3) {
  if (!nrow(d)) return(cbind(d, nic = character(0), koniec3 = integer(0), poczatek5 = integer(0)))
  dl <- ifelse(d$starter == "F", dl_f, dl_r)
  d$nic <- ifelse(d$s_od <= d$s_do, "+", "-")
  # koniec 3' startera musi leżeć w dopasowaniu
  ok <- d$q_do == dl & d$niedop <= max_niedop & d$przerwy == 0
  d <- d[ok, , drop = FALSE]
  if (!nrow(d)) return(cbind(d, koniec3 = integer(0), poczatek5 = integer(0)))
  # koniec 3' w układzie bazy oraz pozycja końca 5' (tam zaczyna się produkt)
  d$koniec3 <- ifelse(d$nic == "+", d$s_do, d$s_do)
  d$poczatek5 <- ifelse(d$nic == "+", d$s_od - (d$q_od - 1L), d$s_od + (d$q_od - 1L))
  d
}

# Produkty, jakie dałaby ta para w znalezionych sekwencjach.
# Produkt powstaje między starterem na nici + a starterem na nici − leżącym dalej w prawo.
produkty_blast <- function(d, dl_f, dl_r, max_produkt = 4000, max_niedop = 3) {
  m <- miejsca_startu(d, dl_f, dl_r, max_niedop)
  pusty <- data.frame(sekwencja = character(0), startery = character(0), produkt_pz = integer(0),
                      niedop = integer(0), stringsAsFactors = FALSE)
  if (!nrow(m)) return(pusty)
  wynik <- list()
  for (akc in unique(m$sekwencja)) {
    s <- m[m$sekwencja == akc, , drop = FALSE]
    lewe <- s[s$nic == "+", , drop = FALSE]
    prawe <- s[s$nic == "-", , drop = FALSE]
    if (!nrow(lewe) || !nrow(prawe)) next
    g <- expand.grid(i = seq_len(nrow(lewe)), j = seq_len(nrow(prawe)))
    dl <- prawe$poczatek5[g$j] - lewe$poczatek5[g$i] + 1L
    # Produkt musi pomieścić oba startery w całości. Bez tego warunku wychodzą
    # "produkty" krótsze od samych starterów, czyli takie, w których startery na siebie nachodzą.
    min_dl <- ifelse(lewe$starter[g$i] == "F", dl_f, dl_r) + ifelse(prawe$starter[g$j] == "F", dl_f, dl_r)
    ok <- dl >= min_dl & dl <= max_produkt
    if (!any(ok)) next
    g <- g[ok, , drop = FALSE]
    wynik[[length(wynik) + 1L]] <- data.frame(
      sekwencja = akc,
      startery = paste0(lewe$starter[g$i], "+", prawe$starter[g$j]),
      produkt_pz = dl[ok],
      niedop = lewe$niedop[g$i] + prawe$niedop[g$j],
      stringsAsFactors = FALSE)
  }
  if (!length(wynik)) return(pusty)
  w <- do.call(rbind, wynik)
  w <- w[order(w$niedop, w$produkt_pz), , drop = FALSE]
  rownames(w) <- NULL
  w
}

# Odsiewa produkt zamierzony (ta sama sekwencja co matryca i ta sama długość)
odsiej_zamierzony <- function(w, akcesja_matrycy = NA_character_, produkt_pz = NA_integer_, tol = 1L) {
  if (!nrow(w) || is.na(akcesja_matrycy)) return(w)
  rdzen <- function(x) sub("\\.[0-9]+$", "", sub("^.*\\|([^|]+)\\|?$", "\\1", x))
  ten_sam <- rdzen(w$sekwencja) == rdzen(akcesja_matrycy)
  zamierzony <- ten_sam & !is.na(produkt_pz) & abs(w$produkt_pz - produkt_pz) <= tol & w$startery == "F+R"
  w[!zamierzony, , drop = FALSE]
}

# Krótkie podsumowanie dla interfejsu
podsumuj_blast <- function(w) {
  if (!nrow(w)) return(tlumacz("blast_brak_ubocznych"))
  gdzie <- unique(w$sekwencja)
  tlumacz("blast_sa_uboczne", nrow(w), length(gdzie),
     tlumacz(if (length(gdzie) == 1) "slowo_sekwencji_1" else "slowo_sekwencji_n"), min(w$produkt_pz))
}
