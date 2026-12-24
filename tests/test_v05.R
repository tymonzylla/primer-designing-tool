# Uruchom z głównego folderu:  Rscript tests/test_v05.R
# Sprawdza eksony i izoformy bez internetu: rekordy GenBank budujemy w układzie zwracanym przez NCBI,
# a pobieranie z sieci podmieniamy makietą. Test na prawdziwym NCBI: Rscript tests/test_ncbi_na_zywo.R
suppressMessages(library(shiny))
source("R/primer_design.R"); source("R/specificity.R"); source("R/narzedzia.R"); source("R/anotacje.R")
html <- function(x) paste(as.character(x), collapse = "")

# --- rekordy testowe --------------------------------------------------------------
set.seed(42)
los <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
ex <- list(e1 = los(150), e2 = los(100), e3 = los(150), e4 = los(200))
izo_seq <- c(A = paste0(ex$e1, ex$e2, ex$e3, ex$e4), B = paste0(ex$e1, ex$e3, ex$e4), C = paste0(ex$e1, ex$e2, ex$e4))
izo_ekson <- list(A = c(150, 100, 150, 200), B = c(150, 150, 200), C = c(150, 100, 200))

rekord_gb <- function(nazwa, opis, seq, dl_eksonow, geneid = "99999") {
  n <- nchar(seq)
  od <- cumsum(c(1, head(dl_eksonow, -1))); do <- cumsum(dl_eksonow)
  kw <- function(...) paste0(strrep(" ", 21), c(...))
  cecha <- function(typ, lok, ...) c(sprintf("     %-16s%s", typ, lok), kw(...))
  linie_seq <- vapply(seq(1, n, by = 60), function(s) {
    bloki <- substring(tolower(substr(seq, s, min(n, s + 59))), seq(1, 60, by = 10), seq(10, 60, by = 10))
    sprintf("%9d %s", s, paste(bloki[nzchar(bloki)], collapse = " "))
  }, "")
  c(sprintf("LOCUS       %-16s%7d bp    mRNA    linear   PRI 05-NOV-2026", nazwa, n),
    "DEFINITION  Homo sapiens testowy gen (TST1), ", paste0("            ", opis),
    sprintf("ACCESSION   %s", sub("\\.[0-9]+$", "", nazwa)),
    sprintf("VERSION     %s", nazwa),
    "FEATURES             Location/Qualifiers",
    cecha("source", sprintf("1..%d", n), "/organism=\"Homo sapiens\"", "/mol_type=\"mRNA\"", "/db_xref=\"taxon:9606\""),
    cecha("gene", sprintf("1..%d", n), "/gene=\"TST1\"", "/note=\"testowy gen; opis zawiniety",
          "w drugiej linii\"", "/db_xref=\"GeneID:99999\"", "/db_xref=\"HGNC:HGNC:1\""),
    unlist(lapply(seq_along(od), function(i)
      cecha("exon", sprintf("%d..%d", od[i], do[i]), "/gene=\"TST1\"", "/inference=\"alignment:Splign:2.1.0\"",
            sprintf("/number=%d", i)))),
    cecha("CDS", sprintf("<21..>%d", n - 30), "/gene=\"TST1\"", "/codon_start=1", "/product=\"testowe bialko\"",
          "/translation=\"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ", "FEIVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQF\""),
    sprintf("ORIGIN      "), linie_seq, "//")
}
nazwy <- c(A = "NM_999001.1", B = "NM_999002.1", C = "NR_999003.1")
opisy <- c(A = "transcript variant 1, mRNA.", B = "transcript variant 2, mRNA.", C = "transcript variant 3, non-coding RNA.")
rek <- lapply(names(nazwy), function(k) rekord_gb(nazwy[[k]], opisy[[k]], izo_seq[[k]], izo_ekson[[k]]))
names(rek) <- names(nazwy)
uid <- c("101", "102", "103"); names(uid) <- c("A", "B", "C")

# Makieta sieci: efetch zwraca rekordy po accession lub UID, elink listę UID izoform
log_url <- character(0)
makieta <- function(url) {
  log_url <<- c(log_url, url)
  if (grepl("esearch", url)) return(if (grepl("TST1", url))
    c("<eSearchResult><Count>1</Count>", "<IdList><Id>99999</Id></IdList>", "</eSearchResult>")
    else c("<eSearchResult><Count>0</Count><IdList></IdList></eSearchResult>"))
  if (grepl("esummary", url)) return(c("<eSummaryResult><DocumentSummary>",
    "<Name>TST1</Name>", "<Description>testowy gen</Description>",
    "<Organism><ScientificName>Homo sapiens</ScientificName></Organism>",
    "</DocumentSummary></eSummaryResult>"))
  if (grepl("elink", url)) return(c("<eLinkResult>", "<LinkSet>", "<IdList><Id>99999</Id></IdList>", "<LinkSetDb>",
    "<DbTo>nuccore</DbTo><LinkName>gene_nuccore_refseqrna</LinkName>",
    sprintf("<Link>\n<Id>%s</Id>\n</Link>", uid), "</LinkSetDb>", "</LinkSet>", "</eLinkResult>"))
  id <- strsplit(sub("^.*[?&]id=", "", url), ",")[[1]]
  k <- if (identical(id, "NM_999001")) "A" else names(uid)[match(id, uid)]
  if (anyNA(k)) return("Error: nie ma takiego rekordu")
  unlist(rek[k], use.names = FALSE)
}
pobierz_tekst <- makieta

# --- 1. lokalizacje -----------------------------------------------------------------
l <- parsuj_lokalizacje("complement(join(300..400,1..78,\n                     200..250))")
stopifnot(l$nic == "-", identical(l$od, c(1L, 200L, 300L)), identical(l$do, c(78L, 250L, 400L)))
l <- parsuj_lokalizacje("<1..>50"); stopifnot(l$od == 1, l$do == 50, l$nic == "+")
stopifnot(parsuj_lokalizacje("79")$do == 79L, is.null(parsuj_lokalizacje("NC_000001.11:100..200")))

# --- 2. parser rekordu -------------------------------------------------------------------
a <- parsuj_rekord_gb(rek$A)
stopifnot(a$nazwa == "NM_999001.1", a$gene == "TST1", a$geneid == "99999", a$seq == izo_seq[["A"]],
          nrow(a$exony) == 4, identical(a$zlacza, c(150L, 250L, 400L)), identical(unname(a$cds), c(21L, 570L)),
          grepl("transcript variant 1", a$opis), grepl("^Homo sapiens testowy gen", a$opis))
b <- parsuj_rekord_gb(rek$B); stopifnot(identical(b$zlacza, c(150L, 300L)), nchar(b$seq) == 500)
bez <- parsuj_rekord_gb(rekord_gb("NM_1.1", "x", ex$e1, 150))
stopifnot(length(bez$zlacza) == 0, nrow(bez$exony) == 1)
wiele <- parsuj_gb(unlist(rek, use.names = FALSE))
stopifnot(length(wiele) == 3, identical(vapply(wiele, function(x) x$nazwa, ""), unname(nazwy)))
stopifnot(length(parsuj_gb("Error: nie ma takiego rekordu")) == 0)
stopifnot(inherits(try(parsuj_rekord_gb(c("LOCUS x", "FEATURES")), silent = TRUE), "try-error"))

# --- 3. pobieranie (makieta sieci) ---------------------------------------------------------
tr <- wczytaj_transkrypt("nm_999001")
stopifnot(tr$nazwa == "NM_999001.1", any(grepl("efetch.*rettype=gb.*id=NM_999001$", log_url)))
inne <- pobierz_izoformy(tr$geneid)
stopifnot(length(inne) == 3, any(grepl("elink.*gene_nuccore_refseqrna.*id=99999$", log_url)),
          any(grepl("efetch.*id=101,102,103$", log_url)))
izo <- sekwencje_izoform(tr, inne)
stopifnot(identical(names(izo), unname(nazwy)), identical(unname(izo), unname(izo_seq)))
ti <- tabela_izoform(tr, inne)
stopifnot(nrow(ti) == 3, identical(ti$Eksony, c(4L, 3L, 3L)), identical(ti[["Długość (pz)"]], c(600L, 500L, 450L)),
          ti$Opis[2] == "testowy gen (TST1), transcript variant 2, mRNA.")
stopifnot(inherits(try(wczytaj_transkrypt("NC_000001.11"), silent = TRUE), "try-error"),
          inherits(try(wczytaj_transkrypt("NM_000000"), silent = TRUE), "try-error"))
stopifnot(wczytaj_transkrypt("ACGTACGTAC")$seq == "ACGTACGTAC", is.na(wczytaj_transkrypt("ACGTACGTAC")$nazwa))

# --- 3b. wyszukiwanie po nazwie genu --------------------------------------------------------
stopifnot(wyglada_na_gen("TST1"), wyglada_na_gen("GAPDH"), wyglada_na_gen("tp53"),
          !wyglada_na_gen("NM_999001"), !wyglada_na_gen(izo_seq[["A"]]),
          !wyglada_na_gen("ACGTACGTACGTACGT"), wyglada_na_gen("CAT"))
g <- szukaj_genu("TST1", "9606")
stopifnot(!is.null(g), g$geneid == "99999", g$nazwa == "TST1", g$organizm == "Homo sapiens", g$ile == 1)
stopifnot(is.null(szukaj_genu("NIEMATAKIEGO", "9606")))
wyb <- wybierz_transkrypt(pobierz_izoformy("99999"))
stopifnot(wyb$nazwa == "NM_999001.1")                     # wariant 1 z NM_, nie NR_
stopifnot(is.null(wybierz_transkrypt(list())))
# gdy nie ma wariantu 1 ani NM_, bierzemy pierwszy z brzegu
tylko_nr <- Filter(function(x) startsWith(x$nazwa, "NR_"), pobierz_izoformy("99999"))
stopifnot(wybierz_transkrypt(tylko_nr)$nazwa == "NR_999003.1")

# --- 4. silnik: granice eksonów --------------------------------------------------------------
s <- izo_seq[["A"]]; Z <- c(150L, 250L, 400L)
stopifnot(identical(zlacze_w(Z, c(1, 150, 151, 400, 401), c(149, 150, 249, 400, 600)), c(FALSE, TRUE, FALSE, TRUE, FALSE)),
          !any(zlacze_w(integer(0), 1:3, 5:7)))
bazowe <- zaprojektuj_startery(s, produkt = c(70, 600), ile = 15)
w1 <- zaprojektuj_startery(s, produkt = c(70, 600), ile = 15, zlacza = Z, exon_tryb = "miedzy")
stopifnot(nrow(w1) >= 3, is.null(w1$izo_ile))
sr <- function(w) w$koniec_r - nchar(w$reverse) + 1L
kf <- function(w) w$start_f + nchar(w$forward) - 1L
for (i in seq_len(nrow(w1))) stopifnot(any(Z >= kf(w1)[i] & Z <= sr(w1)[i] - 1L))
# przynajmniej część par bazowych tego warunku nie spełnia, więc filtr coś robi
stopifnot(any(!vapply(seq_len(nrow(bazowe)), function(i) any(Z >= kf(bazowe)[i] & Z <= sr(bazowe)[i] - 1L), TRUE)))
w2 <- zaprojektuj_startery(s, produkt = c(70, 600), ile = 15, zlacza = Z, exon_tryb = "na_zlaczu")
stopifnot(nrow(w2) >= 3)
for (i in seq_len(nrow(w2))) {
  f_na <- any(Z >= w2$start_f[i] + 6L & Z <= kf(w2)[i] - 4L)                 # >= 7 zasad po 5' i >= 4 po 3'
  r_na <- any(Z >= sr(w2)[i] + 3L & Z <= w2$koniec_r[i] - 7L)                # R: koniec 5' po prawej
  stopifnot(f_na || r_na)
}
w3 <- zaprojektuj_startery(s, produkt = c(70, 600), ile = 15, zlacza = Z, exon_tryb = "na_zlaczu", zl_min5 = 12, zl_min3 = 8)
for (i in seq_len(nrow(w3)))
  stopifnot(any(Z >= w3$start_f[i] + 11L & Z <= kf(w3)[i] - 8L) || any(Z >= sr(w3)[i] + 7L & Z <= w3$koniec_r[i] - 12L))
msg <- function(kod) tryCatch({ kod; "" }, error = function(e) conditionMessage(e))
stopifnot(grepl("wymaga granic eksonów", msg(zaprojektuj_startery(s, exon_tryb = "miedzy"))),
          grepl("zakresie 1 do 599", msg(zaprojektuj_startery(s, zlacza = 600L))),
          grepl("Nieznany tryb eksonów", msg(zaprojektuj_startery(s, zlacza = Z, exon_tryb = "x"))),
          grepl("Nieznany tryb izoform", msg(zaprojektuj_startery(s, izo_tryb = "x"))),
          grepl("wymaga sekwencji izoform", msg(zaprojektuj_startery(s, izo_tryb = "wszystkie"))))

# --- 5. silnik: izoformy -----------------------------------------------------------------------
pp <- produkty_w_izoformach("ACGT", "TTTT", c(x = "AAACGTAAAAAAATTT", y = "GGGG"))
stopifnot(pp[["x"]] == 8L, is.na(pp[["y"]]))
p1 <- produkty_w_izoformach(substr(s, 10, 30), revcomp(substr(s, 480, 500)), izo_seq)
stopifnot(identical(names(p1), c("A", "B", "C")), p1[["A"]] == 491L, p1[["B"]] == 391L, p1[["C"]] == 341L)
p2 <- produkty_w_izoformach(substr(s, 160, 180), revcomp(substr(s, 300, 320)), izo_seq)   # F w eksonie 2
stopifnot(p2[["A"]] == 161L, is.na(p2[["B"]]), is.na(p2[["C"]]))   # F tylko w eksonie 2 (brak w B), R tylko w eksonie 3 (brak w C)
poka <- zaprojektuj_startery(s, produkt = c(70, 600), ile = 20, izoformy = izo_seq)
stopifnot(nrow(poka) >= 5, all(poka$izo_razem == 3), all(poka$izo_ile >= 1), any(poka$izo_ile < 3),
          all(grepl(sprintf("A: %d pz", poka$produkt_pz[1]), poka$izo_opis[1], fixed = TRUE)))
wsz <- zaprojektuj_startery(s, produkt = c(70, 600), ile = 15, izoformy = izo_seq, izo_tryb = "wszystkie")
stopifnot(nrow(wsz) >= 3, all(wsz$izo_ile == 3))
for (i in seq_len(nrow(wsz))) {            # w każdej izoformie dokładnie jedno miejsce przyłączenia obu starterów
  v <- produkty_w_izoformach(wsz$forward[i], wsz$reverse[i], izo_seq)
  stopifnot(!anyNA(v), v[["A"]] == wsz$produkt_pz[i])
  # produkt w B jest o 100 krótszy, jeśli obejmuje cały ekson 2 (150+1..250), a o tyle samo krótszy w C, jeśli obejmuje ekson 3
  if (wsz$start_f[i] <= 150 && wsz$koniec_r[i] > 250 && wsz$koniec_r[i] <= 400) stopifnot(v[["B"]] == v[["A"]] - 100L)
}
# starter w eksonie 2 (nieobecny w B) nigdy nie trafia do trybu "wszystkie"
stopifnot(!any(wsz$start_f >= 151 & wsz$start_f + nchar(wsz$forward) - 1L <= 250))
# eksony + izoformy razem
oba <- zaprojektuj_startery(s, produkt = c(70, 600), ile = 10, zlacza = Z, exon_tryb = "miedzy",
                            izoformy = izo_seq, izo_tryb = "wszystkie")
stopifnot(nrow(oba) >= 1, all(oba$izo_ile == 3))
brak <- tryCatch(zaprojektuj_startery(s, produkt = c(70, 600), izoformy = c(A = s, X = los(600)), izo_tryb = "wszystkie"),
                 message = function(m) conditionMessage(m))
stopifnot(is.character(brak), grepl("wspólnym|Żadna", brak))
# specyficzność nadal działa z nowymi kolumnami
baza_plik <- tempfile(fileext = ".fasta"); writeLines(c(">inne", los(300)), baza_plik)
sp <- zaprojektuj_specyficzne(s, baza_plik, ile = 3, produkt = c(70, 600), izoformy = izo_seq)
stopifnot(nrow(sp) == 3, !is.null(sp$izo_ile), !is.null(sp$uboczne))
cat("Silnik v0.5 OK\n")

# --- 6. widok sekwencji ------------------------------------------------------------------------
x <- w1[1, ]
h <- widok_sekwencji(s, x, zlacza = Z)
stopifnot(length(gregexpr("class='k[0-9] zl'", h)[[1]]) >= 1, !grepl("class='k1[0-9]", h))
n_zl <- length(regmatches(h, gregexpr("class='k[0-9] zl'", h))[[1]])
stopifnot(n_zl == sum(Z >= max(1, x$start_f - 60) - 1 & Z < min(nchar(s), x$koniec_r + 60)))
stopifnot(!grepl(" zl'", widok_sekwencji(s, x)))

# --- 7. aplikacja ----------------------------------------------------------------------------------
source("app.R", local = TRUE)
pobierz_tekst <- makieta                       # app.R ponownie wczytało anotacje.R, więc podmieniamy jeszcze raz
domyslne_wej <- list(zakladka = "projekt", wejscie = "NM_999001", zastosowanie = "pcr", baza = "",
  enz_f = "", klamra_f = "", enz_r = "", klamra_r = "", enz_pokaz = NULL,
  exon_tryb = "brak", zlacza_reczne = "", izo_tryb = "brak", tylko_cds = FALSE,
  prod_min = 70, prod_max = 600, tm_min = 57, tm_max = 63, tm_opt = 60, tm_roznica = 3,
  dl_min = 18, dl_max = 25, dl_opt = 20, ile = 8, gc_min = 40, gc_max = 60,
  zakres_f = "", zakres_r = "", wlasny_f = "", wlasny_r = "", preferuj_3 = FALSE,
  na = 50, mg = 1.5, dntp = 0.6, oligo = 50, szablon2 = "", chk_f = "", chk_r = "")
ustaw <- function(session, ...) do.call(session$setInputs, modifyList(domyslne_wej, list(...), keep.null = TRUE))

testServer(server, {
  # accession z adnotacjami, granice eksonów i pokazywanie izoform
  ustaw(session, start = 1, exon_tryb = "miedzy", izo_tryb = "pokaz")
  r <- wynik()
  stopifnot(is.null(r$blad), identical(r$zl, c(150L, 250L, 400L)), nrow(r$izo) == 3, nrow(r$w) >= 3, !is.null(r$w$izo_ile))
  h <- html(output$wyniki)
  stopifnot(grepl("Izoformy genu \\(3\\)", h), grepl("NM_999002.1", h), grepl("Pomarańczowe linie", h),
            grepl("Granica eksonów po pozycji 250", h), grepl("Granice eksonów", h),
            grepl("<td[^>]*>[0-9]+/3</td>", h))                      # kolumna izoform w tabeli porównawczej
  d <- html(output$szczegoly)
  stopifnot(grepl("class='k[0-9] zl'", d), grepl("granica eksonów", d), grepl("NR_999003.1", d),
            grepl("brak produktu|pz", d), grepl("Izoformy: produkt w", d),   # szczegóły pary, nie lista
            grepl("Granice eksonów między starterami|starter . obejmuje granicę", d))
  # tryb "wszystkie izoformy": każda para daje produkt w każdej izoformie
  ustaw(session, start = 2, izo_tryb = "wszystkie")
  r <- wynik(); stopifnot(is.null(r$blad), all(r$w$izo_ile == 3), grepl("3/3", html(output$wyniki)))
  # ręczne granice na surowej sekwencji
  ustaw(session, start = 3, wejscie = izo_seq[["A"]], exon_tryb = "miedzy", zlacza_reczne = "150, 250;400")
  r <- wynik(); stopifnot(is.null(r$blad), identical(r$zl, c(150L, 250L, 400L)), is.null(r$izo))
  # błędy
  ustaw(session, start = 4, wejscie = izo_seq[["A"]], exon_tryb = "miedzy")
  stopifnot(grepl("nie ma adnotacji eksonów", wynik()$blad))
  ustaw(session, start = 5, wejscie = izo_seq[["A"]], zlacza_reczne = "abc"); stopifnot(grepl("liczby oddzielone", wynik()$blad))
  ustaw(session, start = 6, wejscie = izo_seq[["A"]], zlacza_reczne = "9999"); stopifnot(grepl("zakresie 1 do 599", wynik()$blad))
  ustaw(session, start = 7, wejscie = izo_seq[["A"]], izo_tryb = "pokaz"); stopifnot(grepl("numeru accession", wynik()$blad))
  ustaw(session, start = 8, wejscie = "NC_000001.11"); stopifnot(grepl("nie całego chromosomu|a nie całego", wynik()$blad))
  pobierz_tekst <<- function(url) if (grepl("elink", url)) stop("cannot open the connection") else makieta(url)
  ustaw(session, start = 9, izo_tryb = "pokaz"); stopifnot(grepl("Nie udało się pobrać izoform", wynik()$blad))
  pobierz_tekst <<- makieta
  # ograniczenie do regionu kodującego (w rekordzie testowym CDS to 21..570)
  ustaw(session, start = 11, tylko_cds = TRUE)
  r <- wynik()
  stopifnot(is.null(r$blad), nrow(r$w) > 0, all(r$w$start_f >= 21), all(r$w$koniec_r <= 570))
  # razem z własnym zakresem bierzemy część wspólną
  ustaw(session, start = 12, tylko_cds = TRUE, zakres_f = "100-200", zakres_r = "300-400")
  r <- wynik()
  stopifnot(is.null(r$blad), all(r$w$start_f >= 100), all(r$w$koniec_r <= 400))
  # brak adnotacji CDS daje czytelny komunikat
  ustaw(session, start = 13, wejscie = izo_seq[["A"]], tylko_cds = TRUE)
  stopifnot(grepl("regionu kodującego", wynik()$blad))
  # zawężenie do pustego zakresu też
  ustaw(session, start = 14, tylko_cds = TRUE, zakres_f = "580-599", zakres_r = "580-599")
  stopifnot(grepl("nie zostaje miejsca", wynik()$blad))

  # nazwa genu zamiast accession
  ustaw(session, start = 15, wejscie = "TST1")
  r <- wynik()
  stopifnot(is.null(r$blad), !is.null(r$gen), r$gen$nazwa == "TST1", r$uzyty == "NM_999001.1",
            nrow(r$w) > 0)
  stopifnot(grepl("Użyto transkryptu NM_999001.1", html(output$wyniki)))
  ustaw(session, start = 16, wejscie = "NIEMATAKIEGO")
  stopifnot(grepl("nie zna genu", wynik()$blad))
  # nazwa genu działa też jako matryca w zakładce sprawdzania
  r0 <- zaprojektuj_startery(izo_seq[["A"]], ile = 1)
  ustaw(session, start = 16, sprawdz = 1, zakladka = "sprawdz", szablon2 = "TST1",
        chk_f = r0$forward, chk_r = r0$reverse)
  sp <- sprawdzenie()
  stopifnot(is.null(sp$blad), sp$ma_szablon, sp$akcesja == "NM_999001.1",
            sp$para$produkty$produkt_pz[1] == r0$produkt_pz)

  # zwykłe projektowanie bez tych opcji nadal działa
  ustaw(session, start = 10); r <- wynik()
  stopifnot(is.null(r$blad), is.null(r$izo), length(r$zl) == 3, !grepl("Izoformy genu", html(output$wyniki)))
})
cat("Testy v0.5 OK\n")

# --- wybór transkryptu: MANE Select decyduje -----------------------------------------------
# Do wersji 1.0 o wyborze decydowało, ile izoform akurat pobraliśmy, więc ten sam gen dostawał
# w zakładce "Projektuj" inny transkrypt niż w "Panelu wielu genów".
rekord_gb <- function(acc, opis, mane, seq = "atgcatgcatgcatgcatgc") {
  c(sprintf("LOCUS       %s               %d bp    mRNA    linear   PRI 01-JAN-2026", acc, nchar(seq)),
    sprintf("DEFINITION  %s", opis),
    sprintf("ACCESSION   %s", sub("\\..*$", "", acc)),
    sprintf("VERSION     %s", acc),
    if (mane) "KEYWORDS    RefSeq; MANE Select." else "KEYWORDS    RefSeq.",
    "FEATURES             Location/Qualifiers",
    "     source          1..20",
    "ORIGIN      ",
    sprintf("        1 %s", seq),
    "//")
}
r_mane  <- parsuj_rekord_gb(rekord_gb("NM_000546.6", "Homo sapiens TP53, transcript variant 4", TRUE))
r_zwykly <- parsuj_rekord_gb(rekord_gb("NM_001126112.3", "Homo sapiens TP53, transcript variant 1", FALSE))
stopifnot(isTRUE(r_mane$mane), !isTRUE(r_zwykly$mane))
# MANE wygrywa nawet wtedy, gdy stoi dalej na liście i gdy inny rekord jest "transcript variant 1"
stopifnot(wybierz_transkrypt(list(r_zwykly, r_mane))$nazwa == "NM_000546.6",
          wybierz_transkrypt(list(r_mane, r_zwykly))$nazwa == "NM_000546.6")
# Bez MANE wracamy do dawnej reguły: NM_ i wariant 1
stopifnot(wybierz_transkrypt(list(
  parsuj_rekord_gb(rekord_gb("XM_999999.1", "PREDICTED: something", FALSE)),
  r_zwykly))$nazwa == "NM_001126112.3")

# Porządkowanie UID: NM_ przed NR_ przed XM_, a wewnątrz rangi rosnąco po numerze accession.
# Dzięki temu rekord referencyjny (najniższy numer) trafia do pobieranej części listy.
local({
  mapa <- c(`11` = "XM_005260.4", `12` = "NM_001126112.3", `13` = "NM_000546.6", `14` = "NR_123456.1")
  nazwy_uid <<- function(uid) mapa[uid]
  on.exit(rm(nazwy_uid, envir = globalenv()))
  stopifnot(identical(uporzadkuj_uid(c("11", "12", "13", "14")),
                      c("13", "12", "14", "11")))
})
cat("Testy wyboru transkryptu OK\n")

# --- remis w ocenie rozstrzyga granica eksonow -------------------------------------------
# Przy adnotowanym mRNA wiele par dostaje identyczna ocene (dla ACTB wszystkie szesc
# pierwszych mialo 0,1) i o pierwszym miejscu decydowala kolejnosc, a nie jakosc. Para bez
# granicy w produkcie powiela takze DNA genomowe, wiec przy rownej reszcie jest gorsza.
set.seed(77)
szab_zl <- paste(sample(c("A", "C", "G", "T"), 2000, TRUE), collapse = "")
granice <- c(400L, 900L, 1400L)
bez_kary <- zaprojektuj_startery(szab_zl, ile = 8, produkt = c(100, 600),
                                 zlacza = granice, kara_bez_zlacza = 0)
z_kara <- zaprojektuj_startery(szab_zl, ile = 8, produkt = c(100, 600),
                               zlacza = granice, kara_bez_zlacza = 0.3)
# kolumna z liczba granic musi byc policzona, bo panel wielu genow z niej korzysta
stopifnot(!is.null(bez_kary$zlacza_miedzy), !is.null(z_kara$zlacza_miedzy))
licz_granice <- function(w) vapply(seq_len(nrow(w)),
  function(i) sum(granice >= w$start_f[i] & granice < w$koniec_r[i]), 0L)
stopifnot(identical(as.integer(z_kara$zlacza_miedzy), licz_granice(z_kara)))
# kara ma przesuwac pary z granica do przodu, a nie psuc jakosci
stopifnot(mean(z_kara$zlacza_miedzy > 0) >= mean(bez_kary$zlacza_miedzy > 0))
stopifnot(max(z_kara$kara) <= max(bez_kary$kara) + 0.31)
# bez adnotacji kolumny nie ma i nic sie nie zmienia
bez_adn <- zaprojektuj_startery(szab_zl, ile = 4, produkt = c(100, 600))
stopifnot(is.null(bez_adn$zlacza_miedzy))
# kara = 0 przywraca dawne zachowanie, wiec da sie ja wylaczyc
stopifnot(identical(bez_kary$forward,
                    zaprojektuj_startery(szab_zl, ile = 8, produkt = c(100, 600),
                                         zlacza = granice, kara_bez_zlacza = 0)$forward))
cat("Testy rozstrzygania remisow granica eksonow OK\n")
