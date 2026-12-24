# Uruchom z głównego folderu:  Rscript tests/test_panel.R
# Panel wielu genów: wybór wspólnej Ta, omijanie sklejeń między genami i cała zakładka.
# Bez internetu — rekordy GenBank budujemy sami, a pobieranie podmieniamy makietą.
suppressMessages(library(shiny))
source("R/teksty.R"); source("R/primer_design.R"); source("R/specificity.R")
source("R/narzedzia.R"); source("R/anotacje.R"); source("R/panel.R")
html <- function(x) paste(as.character(x), collapse = "")
blad <- function(kod) tryCatch({ kod; "" }, error = function(e) conditionMessage(e))

# --- 1. lista genów z pola tekstowego ------------------------------------------------
stopifnot(identical(parsuj_liste_genow("GAPDH\nACTB"), c("GAPDH", "ACTB")),
          identical(parsuj_liste_genow(" GAPDH , ACTB ;TBP "), c("GAPDH", "ACTB", "TBP")),
          identical(parsuj_liste_genow("GAPDH\n\nGAPDH\n"), "GAPDH"),     # bez powtórzeń
          length(parsuj_liste_genow("   ")) == 0, length(parsuj_liste_genow("")) == 0)

# --- 2. Ta pary i ocena sklejeń ------------------------------------------------------
stopifnot(ta_pary(60, 58) == 53, ta_pary(58, 60) == 53,
          identical(ta_pary(c(60, 61), c(59, 61)), c(54, 56)))
a <- "AAACCCGGGTTTAAACCCGG"
stopifnot(sklejenie(a, revcomp(a))$ciag == 20, zle_sklejenie(sklejenie(a, revcomp(a))),
          !zle_sklejenie(sklejenie("AAAAAAAAAAAAAAAAAAAA", "AAAAAAAAAAAAAAAAAAAA")))
# pamięć wyników daje to samo co liczenie wprost
licz <- pamiec_sklejen()
stopifnot(identical(licz(a, revcomp(a)), sklejenie(a, revcomp(a))),
          identical(licz(revcomp(a), a), sklejenie(a, revcomp(a))))   # kolejność nie ma znaczenia

# --- 3. wybór wspólnej Ta ------------------------------------------------------------
gen <- function(nazwa, tmy, f, r) list(gen = nazwa, transkrypt = paste0("NM_", nazwa),
  pary = data.frame(forward = f, reverse = r, tm_f = tmy, tm_r = tmy,
                    produkt_pz = rep(200L, length(tmy)), kara = seq_along(tmy),
                    stringsAsFactors = FALSE))
los <- function(n, ziarno) { set.seed(ziarno); paste(sample(c("A","C","G","T"), n, TRUE), collapse = "") }
st <- vapply(1:12, function(i) los(20, 1000 + i), "")
g1 <- gen("A", c(60, 62), st[1:2], st[3:4])
g2 <- gen("B", c(60.5, 58), st[5:6], st[7:8])
g3 <- gen("C", 59.8, st[9], st[10])
p <- zbuduj_panel(list(g1, g2, g3), rozrzut = 2)
stopifnot(nrow(p$wybrane) == 3, nrow(p$pominiete) == 0, p$rozrzut <= 2,
          max(abs(p$wybrane$ta - p$ta)) <= 1,
          identical(sort(p$wybrane$gen), c("A", "B", "C")),
          all(p$wybrane$transkrypt == paste0("NM_", p$wybrane$gen)))
# gen o Ta nie do pogodzenia z resztą wypada z panelu, a reszta zostaje
g4 <- gen("D", 40, st[11], st[12])
p2 <- zbuduj_panel(list(g1, g2, g3, g4), rozrzut = 2)
stopifnot(nrow(p2$wybrane) == 3, nrow(p2$pominiete) == 1, p2$pominiete$gen == "D",
          grepl("35.0", p2$pominiete$powod))
# szerszy rozrzut mieści więcej genów
p3 <- zbuduj_panel(list(g1, g2, g3, g4), rozrzut = 60)
stopifnot(nrow(p3$wybrane) == 4, nrow(p3$pominiete) == 0)
# rozrzut 0 wymusza identyczne Ta
p4 <- zbuduj_panel(list(g1, g2, g3), rozrzut = 0)
stopifnot(length(unique(p4$wybrane$ta)) == 1, p4$rozrzut == 0)
stopifnot(grepl("pusta", blad(zbuduj_panel(list()))),
          grepl("nieujemn", blad(zbuduj_panel(list(g1), rozrzut = -1))))

# --- 4. omijanie sklejeń między genami -----------------------------------------------
fA <- "AAACCCGGGTTTAAACCCGG"
h1 <- gen("A", 60, fA, st[3])
# najlepsza para genu B jest idealnie komplementarna do startera F genu A -> trzeba wziąć drugą
h2 <- gen("B", c(60, 60), c(revcomp(fA), st[5]), c(st[7], st[8]))
k <- zbuduj_panel(list(h1, h2), rozrzut = 2)
stopifnot(k$zmienione == 1, nrow(k$kolizje) == 0,
          k$wybrane$forward[k$wybrane$gen == "B"] == st[5])
# gdy gen B nie ma alternatywy, kolizja musi zostać zgłoszona, a para i tak wybrana
h3 <- gen("B", 60, revcomp(fA), st[7])
k2 <- zbuduj_panel(list(h1, h3), rozrzut = 2)
stopifnot(nrow(k2$wybrane) == 2, nrow(k2$kolizje) == 1, k2$zmienione == 0,
          k2$kolizje$gen_a == "A", k2$kolizje$starter_a == "F",
          k2$kolizje$gen_b == "B", k2$kolizje$starter_b == "F", k2$kolizje$ciag == 20)
# sklejenie F z własnym R tego samego genu nie jest kolizją panelu (pilnuje tego silnik)
sam <- data.frame(gen = "A", forward = fA, reverse = revcomp(fA), stringsAsFactors = FALSE)
stopifnot(nrow(kolizje_panelu(sam)) == 0)
dwa <- data.frame(gen = c("A", "B"), forward = c(fA, revcomp(fA)), reverse = c(st[3], st[7]),
                  stringsAsFactors = FALSE)
stopifnot(nrow(kolizje_panelu(dwa)) == 1)
# --- 4b. przyłączanie do transkryptu innego genu z panelu ----------------------------
# Gen B zawiera ten sam odcinek co gen A (jak paralog), więc para genu A daje na nim produkt.
sX <- los(600, 31)
wspolny <- substr(sX, 101, 320)
wyb <- data.frame(gen = c("A", "B"),
                  forward = substr(sX, 101, 120), reverse = revcomp(substr(sX, 301, 320)),
                  stringsAsFactors = FALSE)
wyb$forward[2] <- st[5]; wyb$reverse[2] <- st[7]
sek <- c(A = sX, B = paste0(los(40, 32), wspolny, los(40, 33)))
kr <- krzyzowe_produkty(wyb, sek)
stopifnot(nrow(kr) >= 1, kr$gen[1] == "A", kr$cel[1] == "B", 220 %in% kr$produkt_pz,
          !any(kr$gen == "A" & kr$cel == "A"))         # własny transkrypt się nie liczy
# geny bez wspólnego odcinka: nic do zgłoszenia
czyste <- c(A = los(600, 41), B = los(600, 42))
stopifnot(nrow(krzyzowe_produkty(wyb, czyste)) == 0,
          nrow(krzyzowe_produkty(wyb[1, ], sek[1])) == 0)   # jeden gen to nie panel
# zbuduj_panel liczy to samo, gdy rekordy genów niosą sekwencje
gA <- list(gen = "A", transkrypt = "tA", seq = sek[["A"]],
           pary = data.frame(forward = wyb$forward[1], reverse = wyb$reverse[1], tm_f = 60, tm_r = 60,
                             produkt_pz = 220L, kara = 1, stringsAsFactors = FALSE))
gB <- list(gen = "B", transkrypt = "tB", seq = sek[["B"]],
           pary = data.frame(forward = st[5], reverse = st[7], tm_f = 60, tm_r = 60,
                             produkt_pz = 200L, kara = 1, stringsAsFactors = FALSE))
pk <- zbuduj_panel(list(gA, gB), rozrzut = 2)
stopifnot(!is.null(pk$krzyzowe), nrow(pk$krzyzowe) >= 1, pk$krzyzowe$cel[1] == "B")
# bez sekwencji w rekordach sprawdzenia nie da się zrobić i wynik jest pusty, a nie błędny
stopifnot(is.null(zbuduj_panel(list(g1, g2), rozrzut = 2)$krzyzowe))

# --- 4c. panel sam omija pary przyłączające się do innego genu -----------------------
# Gen A ma dwie pary: pierwsza (lepsza) leży w odcinku, który gen B też ma; druga leży
# w odcinku wyłącznie genu A. Panel musi wziąć drugą.
sA <- los(600, 51)
sB <- paste0(los(40, 52), substr(sA, 101, 320), los(300, 53))
paryA <- data.frame(
  forward = c(substr(sA, 101, 120), substr(sA, 401, 420)),
  reverse = c(revcomp(substr(sA, 301, 320)), revcomp(substr(sA, 501, 520))),
  tm_f = c(60, 60), tm_r = c(60, 60), produkt_pz = c(220L, 120L), kara = c(1, 2),
  stringsAsFactors = FALSE)
aA <- list(gen = "A", transkrypt = "tA", seq = sA, pary = paryA)
aB <- list(gen = "B", transkrypt = "tB", seq = sB,
           pary = data.frame(forward = substr(sB, 301, 320), reverse = revcomp(substr(sB, 501, 520)),
                             tm_f = 60, tm_r = 60, produkt_pz = 220L, kara = 1,
                             stringsAsFactors = FALSE))
pz <- zbuduj_panel(list(aA, aB), rozrzut = 2)
stopifnot(nrow(pz$wybrane) == 2, pz$zmienione == 1, nrow(pz$krzyzowe) == 0,
          pz$wybrane$forward[pz$wybrane$gen == "A"] == substr(sA, 401, 420))
# gdy czystej pary nie ma, bierze jedyną dostępną i zgłasza przyłączanie
aA1 <- aA; aA1$pary <- paryA[1, , drop = FALSE]
pz2 <- zbuduj_panel(list(aA1, aB), rozrzut = 2)
stopifnot(nrow(pz2$wybrane) == 2, pz2$zmienione == 0, nrow(pz2$krzyzowe) >= 1,
          pz2$krzyzowe$gen[1] == "A", pz2$krzyzowe$cel[1] == "B")

# --- 4d. czysta para wygrywa z brakiem sklejeń ---------------------------------------
# cDNA ze wszystkimi transkryptami trafia do każdej studzienki, a startery dwóch genów
# spotkają się dopiero w jednej probówce, więc przyłączanie do cudzego genu waży więcej.
sC <- los(600, 61)
sD <- paste0(los(40, 62), substr(sC, 101, 320), los(300, 63))
fC <- substr(sC, 401, 420)                                  # odcinek wyłącznie genu C
gC <- list(gen = "C", transkrypt = "tC", seq = sC,
           pary = data.frame(forward = fC, reverse = revcomp(substr(sC, 501, 520)),
                             tm_f = 60, tm_r = 60, produkt_pz = 120L, kara = 1,
                             stringsAsFactors = FALSE))
paryD <- data.frame(
  # lepsza, bez sklejeń z C, ale daje produkt na transkrypcie C (wspólny odcinek)
  forward = c(substr(sD, 41, 60), revcomp(fC)),
  # gorsza: czysta wobec C, za to jej forward to dokładne odwrotne dopełnienie startera C
  reverse = c(revcomp(substr(sD, 241, 260)), revcomp(substr(sD, 501, 520))),
  tm_f = c(60, 60), tm_r = c(60, 60), produkt_pz = c(220L, 300L), kara = c(1, 2),
  stringsAsFactors = FALSE)
gD <- list(gen = "D", transkrypt = "tD", seq = sD, pary = paryD)
pp <- zbuduj_panel(list(gC, gD), rozrzut = 2)
stopifnot(nrow(pp$wybrane) == 2, nrow(pp$krzyzowe) == 0,            # czystość ważniejsza
          pp$wybrane$forward[pp$wybrane$gen == "D"] == revcomp(fC),
          nrow(pp$kolizje) >= 1, pp$zmienione == 1)                 # sklejenie zgłoszone, nie ukryte
cat("Silnik panelu OK\n")

# --- 5. makieta NCBI: trzy geny z eksonami -------------------------------------------
# dl_eksonow = NULL daje rekord bez adnotacji eksonów, jak rekordy przewidywane (XM_)
rekord_gb <- function(nazwa, gen, seq, dl_eksonow, geneid) {
  n <- nchar(seq)
  od <- cumsum(c(1, head(dl_eksonow, -1))); do <- cumsum(dl_eksonow)
  kw <- function(...) paste0(strrep(" ", 21), c(...))
  cecha <- function(typ, lok, ...) c(sprintf("     %-16s%s", typ, lok), kw(...))
  linie_seq <- vapply(seq(1, n, by = 60), function(s) {
    bloki <- substring(tolower(substr(seq, s, min(n, s + 59))), seq(1, 60, by = 10), seq(10, 60, by = 10))
    sprintf("%9d %s", s, paste(bloki[nzchar(bloki)], collapse = " "))
  }, "")
  c(sprintf("LOCUS       %-16s%7d bp    mRNA    linear   PRI 05-NOV-2026", nazwa, n),
    sprintf("DEFINITION  Homo sapiens %s (%s), mRNA.", gen, gen),
    sprintf("ACCESSION   %s", sub("\\.[0-9]+$", "", nazwa)),
    sprintf("VERSION     %s", nazwa),
    "FEATURES             Location/Qualifiers",
    cecha("gene", sprintf("1..%d", n), sprintf("/gene=\"%s\"", gen),
          sprintf("/db_xref=\"GeneID:%s\"", geneid)),
    if (length(dl_eksonow)) unlist(lapply(seq_along(od), function(i)
      cecha("exon", sprintf("%d..%d", od[i], do[i]), sprintf("/gene=\"%s\"", gen)))),
    cecha("CDS", sprintf("21..%d", n - 30), sprintf("/gene=\"%s\"", gen)),
    "ORIGIN      ", linie_seq, "//")
}
geny_t <- data.frame(gen = c("GENA", "GENB", "GENC"), acc = c("NM_900001.1", "NM_900002.1", "NM_900003.1"),
                     geneid = c("9001", "9002", "9003"), uid = c("201", "202", "203"),
                     stringsAsFactors = FALSE)
seq_t <- vapply(1:3, function(i) los(600, 7000 + i), "")
rek_t <- lapply(1:3, function(i) rekord_gb(geny_t$acc[i], geny_t$gen[i], seq_t[i], c(150, 100, 150, 200), geny_t$geneid[i]))

# GENC dostaje dodatkowo dwa rekordy przewidywane, które NCBI zwraca PRZED zatwierdzonym
przewidywane <- data.frame(uid = c("303", "304"), acc = c("XM_900031.1", "XM_900032.1"),
                           stringsAsFactors = FALSE)
rek_xm <- lapply(1:2, function(i)
  rekord_gb(przewidywane$acc[i], "GENC", los(600, 7100 + i), NULL, "9003"))

widziane_url <- character(0)
makieta <- function(url) {
  widziane_url <<- c(widziane_url, url)
  if (grepl("esummary", url) && grepl("db=nuccore", url)) {
    id <- strsplit(sub("^.*[?&]id=", "", url), ",")[[1]]
    acc <- c(setNames(sub("\\.[0-9]+$", "", geny_t$acc), geny_t$uid),
             setNames(sub("\\.[0-9]+$", "", przewidywane$acc), przewidywane$uid))
    return(c("<eSummaryResult>", sprintf(
      "<DocSum><Id>%s</Id><Item Name=\"Caption\" Type=\"String\">%s</Item></DocSum>",
      id, acc[id]), "</eSummaryResult>"))
  }
  if (grepl("esearch", url)) {
    i <- which(vapply(geny_t$gen, function(g) grepl(paste0(g, "%5Bsym%5D|", g, "\\[sym\\]"), url), TRUE))
    return(if (length(i)) sprintf("<eSearchResult><IdList><Id>%s</Id></IdList></eSearchResult>", geny_t$geneid[i[1]])
           else "<eSearchResult><IdList></IdList></eSearchResult>")
  }
  if (grepl("esummary", url)) {
    i <- match(sub("^.*[?&]id=", "", url), geny_t$geneid)
    return(sprintf(paste0("<eSummaryResult><DocumentSummary><Name>%s</Name><Description>gen testowy</Description>",
                          "<Organism><ScientificName>Homo sapiens</ScientificName></Organism>",
                          "</DocumentSummary></eSummaryResult>"), geny_t$gen[i]))
  }
  if (grepl("elink", url)) {
    gid <- sub("^.*[?&]id=", "", url)
    i <- match(gid, geny_t$geneid)
    uid <- if (gid == "9003") c(przewidywane$uid, geny_t$uid[i]) else geny_t$uid[i]
    return(c("<eLinkResult><LinkSet><LinkSetDb>",
             sprintf("<Link>\n<Id>%s</Id>\n</Link>", uid), "</LinkSetDb></LinkSet></eLinkResult>"))
  }
  id <- strsplit(sub("^.*[?&]id=", "", url), ",")[[1]]
  if (grepl("rettype=fasta", url)) {          # inna ścieżka: baza specyficzności bierze FASTA
    i <- match(id, sub("\\.[0-9]+$", "", geny_t$acc))
    if (anyNA(i)) return("Error: nie ma takiego rekordu")
    return(unlist(lapply(i, function(k) c(sprintf(">%s %s", geny_t$acc[k], geny_t$gen[k]),
                                          seq_t[k])), use.names = FALSE))
  }
  wszystkie <- c(rek_t, rek_xm)
  klucze <- c(geny_t$uid, przewidywane$uid)
  i <- match(id, klucze)
  if (anyNA(i)) i <- match(id, sub("\\.[0-9]+$", "",  c(geny_t$acc, przewidywane$acc)))
  if (anyNA(i)) return("Error: nie ma takiego rekordu")
  unlist(wszystkie[i], use.names = FALSE)
}
pobierz_tekst <- makieta
stopifnot(szukaj_genu("GENB", "9606")$geneid == "9002",
          wczytaj_transkrypt("NM_900003")$gene == "GENC",
          length(parsuj_rekord_gb(rek_t[[1]])$zlacza) == 3,
          nrow(parsuj_rekord_gb(rek_xm[[1]])$exony) == 0)      # rekord przewidywany: bez eksonów

# Przy obcinaniu listy rekordy zatwierdzone muszą iść pierwsze. NCBI dla części genów
# zwraca najpierw XM_ (bez adnotacji eksonów) i tak ginął transkrypt np. YWHAZ.
stopifnot(identical(uporzadkuj_uid(c("303", "304", "203")), c("203", "303", "304")),
          identical(uporzadkuj_uid(c("201", "202")), c("201", "202")))
jeden <- pobierz_izoformy("9003", maks = 1)
stopifnot(length(jeden) == 1, jeden[[1]]$nazwa == "NM_900003.1", length(jeden[[1]]$zlacza) == 3)
wszystkie3 <- pobierz_izoformy("9003", maks = 8)
stopifnot(length(wszystkie3) == 3, wybierz_transkrypt(wszystkie3)$nazwa == "NM_900003.1")

# --- 6. cała zakładka --------------------------------------------------------------
source("app.R", local = TRUE)
pobierz_tekst <- makieta                  # app.R wczytało anotacje.R jeszcze raz

# Jeden ekson to nie brak adnotacji. Rada "wpisz granice ręcznie" byłaby wtedy myląca,
# bo granicy nie ma i nie będzie — trzeba powiedzieć, co zrobić zamiast tego.
tr_jeden <- parsuj_rekord_gb(rekord_gb("NM_900004.1", "GEND", los(600, 71), 600, "9004"))
stopifnot(nrow(tr_jeden$exony) == 1, length(tr_jeden$zlacza) == 0,
          grepl("tylko jeden ekson", brak_granic(tr_jeden)),
          grepl("DNaz", brak_granic(tr_jeden)))
tr_zero <- parsuj_rekord_gb(rek_xm[[1]])
stopifnot(nrow(tr_zero$exony) == 0, grepl("nie ma adnotacji", brak_granic(tr_zero)))

# Pole specyficzności przyjmuje nazwy genów, nie tylko numery accession. To najszybsza droga
# do sprawdzenia paraloga: odpowiedź w sekundy zamiast godzin czekania na BLAST.
b1 <- rozwin_baze("GENB", "9606")
stopifnot(length(b1) == 1, names(b1) == "NM_900002.1", nchar(b1) == 600)
b2 <- rozwin_baze("GENB, NM_900003", "9606")
stopifnot(length(b2) == 2, identical(unname(nchar(b2)), c(600L, 600L)),
          "NM_900002.1" %in% names(b2))
stopifnot(is.null(rozwin_baze(NULL)), is.null(rozwin_baze("   ")), is.null(rozwin_baze(",, ,")))
# sekwencje z bazy naprawdę trafiają do silnika: ten sam transkrypt jako baza daje kolumnę "uboczne"
wspolny <- parsuj_rekord_gb(rek_t[[1]])$seq
para <- zaprojektuj_specyficzne(wspolny, rozwin_baze("GENB", "9606"), ile = 3, produkt = c(70, 400))
stopifnot(nrow(para) > 0, !is.null(para$uboczne))
stopifnot(length(parsuj_rekord_gb(rek_t[[1]])$zlacza) == 3)   # wieloeksonowy bez zmian
domyslne_wej <- list(zakladka = "panel", panel_geny = "GENA\nGENB\nGENC",
  panel_prod_min = 70, panel_prod_max = 400, panel_rozrzut = 2, panel_qpcr = TRUE,
  panel_multipleks = FALSE, panel_roznica = PANEL_MIN_ROZNICA_PZ, organizm = "9606",
  na = 50, mg = 1.5, dntp = 0.6, oligo = 50)
ustaw <- function(session, ...) do.call(session$setInputs, modifyList(domyslne_wej, list(...), keep.null = TRUE))

testServer(server, {
  ustaw(session, panel_start = 1)
  r <- panel_dane()
  stopifnot(is.null(r$blad), nrow(r$wybrane) == 3, r$razem == 3, nrow(r$pominiete) == 0,
            identical(sort(r$wybrane$gen), c("GENA", "GENB", "GENC")),
            all(r$wybrane$transkrypt %in% geny_t$acc),
            all(r$wybrane$produkt_pz >= 70), all(r$wybrane$produkt_pz <= 400),
            max(r$wybrane$ta) - min(r$wybrane$ta) <= 2)
  # qPCR: każda para musi mieć granicę eksonów między starterami
  Z <- c(150L, 250L, 400L)
  for (i in seq_len(nrow(r$wybrane))) {
    x <- r$wybrane[i, ]
    s <- seq_t[match(x$transkrypt, geny_t$acc)]
    poz_f <- regexpr(x$forward, s, fixed = TRUE)
    poz_r <- regexpr(revcomp(x$reverse), s, fixed = TRUE)
    stopifnot(poz_f > 0, poz_r > 0,
              any(Z >= poz_f + nchar(x$forward) - 1L & Z <= poz_r - 1L))
  }
  # trzy niezależne losowe geny nie mają wspólnych odcinków, więc sprawdzenie krzyżowe jest puste,
  # ale musi się wykonać (nie NULL) — sekwencje transkryptów trafiły do silnika
  stopifnot(!is.null(r$krzyzowe), nrow(r$krzyzowe) == 0)
  h <- html(output$panel_wynik)
  stopifnot(grepl("Panel na jeden program", h), grepl("3 z 3 genów", h),
            grepl("GENA", h), grepl("NM_900002.1", h), grepl("Wspólna Ta", h),
            grepl("Żaden starter nie skleja się", h),
            grepl("Żadna para nie daje produktu na transkrypcie", h))

  # gen, którego NCBI nie zna, trafia na listę pominiętych, a panel i tak powstaje
  ustaw(session, panel_start = 2, panel_geny = "GENA\nNIEMATAKIEGO\nGENC")
  r <- panel_dane()
  stopifnot(is.null(r$blad), nrow(r$wybrane) == 2, nrow(r$pominiete) == 1,
            r$pominiete$gen == "NIEMATAKIEGO", grepl("nie zna genu", r$pominiete$powod))
  stopifnot(grepl("Geny poza panelem", html(output$panel_wynik)))

  # bez trybu qPCR panel też działa (i nie wymaga adnotacji eksonów)
  ustaw(session, panel_start = 3, panel_geny = "GENA\nGENB", panel_qpcr = FALSE)
  stopifnot(nrow(panel_dane()$wybrane) == 2)
  # surowa sekwencja bez adnotacji: w trybie qPCR odpada z czytelnym powodem
  ustaw(session, panel_start = 4, panel_geny = paste0("GENA\n", seq_t[2]), panel_qpcr = TRUE)
  r <- panel_dane()
  stopifnot(nrow(r$wybrane) == 1, nrow(r$pominiete) == 1, grepl("adnotacji eksonów", r$pominiete$powod))

  # błędy wejścia
  ustaw(session, panel_start = 5, panel_geny = "   ")
  stopifnot(grepl("co najmniej jeden gen", panel_dane()$blad))
  ustaw(session, panel_start = 6, panel_geny = paste(sprintf("GEN%02d", 1:11), collapse = "\n"))
  stopifnot(grepl("Najwyżej 10", panel_dane()$blad))
  ustaw(session, panel_start = 7, panel_geny = "NIEMATAKIEGO")
  stopifnot(grepl("Dla żadnego", panel_dane()$blad))
  ustaw(session, panel_start = 8, panel_geny = "GENA", panel_prod_min = NA)
  stopifnot(grepl("parametry liczbowe", panel_dane()$blad))

  # wybrany organizm musi trafić do zapytania o gen, inaczej mysi Gapdh dałby ludzki transkrypt
  widziane_url <<- character(0)
  ustaw(session, panel_start = 10, panel_geny = "GENA", organizm = "10090")
  panel_dane()
  stopifnot(any(grepl("txid10090", widziane_url)), !any(grepl("txid9606", widziane_url)))
  widziane_url <<- character(0)
  ustaw(session, panel_start = 11, panel_geny = "GENA", organizm = "")
  panel_dane()
  stopifnot(length(widziane_url) > 0, !any(grepl("txid", widziane_url)))   # bez ograniczenia

  # multipleks: produkty muszą dać się rozróżnić, a sklejenia stają się warunkiem
  ustaw(session, panel_start = 12, panel_geny = "GENA\nGENB\nGENC",
        panel_multipleks = TRUE, panel_roznica = 40)
  r <- panel_dane()
  stopifnot(is.null(r$blad), isTRUE(r$multipleks))
  if (!is.null(r$wybrane) && nrow(r$wybrane) > 1) {
    d <- r$wybrane$produkt_pz
    stopifnot(all(outer(d, d, function(a, b) a == b | rozroznialne(a, b, 40))))
    stopifnot(nrow(r$kolizje) == 0)                 # w jednej probówce to warunek, nie preferencja
    stopifnot(grepl("Multipleks", html(output$panel_wynik)),
              grepl("<svg", html(output$panel_wynik)))
  }
  # ten sam zestaw bez multipleksu nie gubi genów
  ustaw(session, panel_start = 13, panel_multipleks = FALSE)
  stopifnot(nrow(panel_dane()$wybrane) == 3)

  # CSV do zamówienia: dwa wiersze na gen
  ustaw(session, panel_start = 9, panel_geny = "GENA\nGENB", panel_qpcr = TRUE)
  plik <- tempfile(fileext = ".csv")
  output$panel_csv
  w <- panel_dane()$wybrane
  stopifnot(nrow(w) == 2)
  cat("Testy zakładki panelu OK\n")
})
cat("Testy panelu OK\n")
