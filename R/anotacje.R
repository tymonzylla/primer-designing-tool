# Adnotacje NCBI (v0.5): rekordy GenBank, granice eksonów, izoformy genu. Tylko base R.
# Wymaga wcześniej wczytanego R/primer_design.R.

NCBI_URL <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
RE_ACCESSION <- "^[A-Za-z]{1,2}_?[0-9]{5,}(\\.[0-9]+)?$"
# Całe chromosomy i genomy to setki MB, a aplikacja przyjmuje najwyżej 20 000 pz
RE_GENOMOWE <- "^(NC|NT|NW|NZ|NG|AC)_"

# Jedyne miejsce w tym pliku, które łączy się z internetem (testy podmieniają tę funkcję).
# NCBI pozwala na 3 zapytania na sekundę bez klucza API, stąd krótka przerwa.
# NCBI bywa chwilowo przeciążone albo przycina przy serii zapytań (panel pyta o każdy gen osobno),
# więc jedno potknięcie nie powinno od razu wywracać całej operacji.
pobierz_tekst <- function(url) {
  Sys.sleep(0.35)
  tryCatch(readLines(url, warn = FALSE), error = function(e) {
    Sys.sleep(1.5)
    readLines(url, warn = FALSE)
  })
}

url_gb <- function(id)
  paste0(NCBI_URL, "efetch.fcgi?db=nuccore&rettype=gb&retmode=text&tool=primer-designing-tool&id=",
         paste(id, collapse = ","))

url_szukaj_genu <- function(symbol, taxid)
  paste0(NCBI_URL, "esearch.fcgi?db=gene&retmax=5&tool=primer-designing-tool&term=",
         utils::URLencode(paste0(symbol, "[sym]", if (nzchar(taxid)) paste0(" AND txid", taxid, "[orgn]") else ""),
                          reserved = TRUE))

url_opis_genu <- function(geneid)
  paste0(NCBI_URL, "esummary.fcgi?db=gene&tool=primer-designing-tool&id=", geneid)

url_opisy_nuccore <- function(uid)
  paste0(NCBI_URL, "esummary.fcgi?db=nuccore&tool=primer-designing-tool&id=",
         paste(uid, collapse = ","))

url_izoformy <- function(geneid)
  paste0(NCBI_URL, "elink.fcgi?dbfrom=gene&db=nuccore&linkname=gene_nuccore_refseqrna",
         "&tool=primer-designing-tool&id=", geneid)

# --- Parser GenBank ----------------------------------------------------------------

# Lokalizacja cechy, np. "1..78", "join(1..78,200..310)", "complement(5..90)", "<1..>50".
# Zwraca przedziały posortowane rosnąco (od, do) i nić; NULL dla odwołań do innych rekordów.
parsuj_lokalizacje <- function(txt) {
  txt <- gsub("\\s+", "", txt)
  if (!nzchar(txt) || grepl(":", txt, fixed = TRUE)) return(NULL)
  nic <- if (grepl("^complement\\(", txt)) "-" else "+"
  kawalki <- strsplit(gsub("complement\\(|join\\(|order\\(|\\)|<|>", "", txt), ",")[[1]]
  ab <- strsplit(kawalki, "\\.\\.|\\^")
  od <- suppressWarnings(vapply(ab, function(v) as.integer(v[1]), 0L))
  do <- suppressWarnings(vapply(ab, function(v) as.integer(v[length(v)]), 0L))
  if (!length(od) || anyNA(od) || anyNA(do)) return(NULL)
  o <- order(od)
  list(od = od[o], do = do[o], nic = nic)
}

# Jeden rekord GenBank (wektor linii) -> lista z sekwencją, genem, eksonami i granicami eksonów
parsuj_rekord_gb <- function(linie) {
  linie <- sub("\r$", "", linie)
  i_cechy <- which(startsWith(linie, "FEATURES"))[1]
  i_orig <- which(startsWith(linie, "ORIGIN"))[1]
  if (is.na(i_orig)) stop(tlumacz("blad_genbank_bez_sekwencji"))
  seq <- czysc_sekwencje(linie[(i_orig + 1):length(linie)][!startsWith(linie[(i_orig + 1):length(linie)], "//")])

  pole <- function(klucz) {
    j <- which(startsWith(linie, klucz))[1]
    if (is.na(j)) "" else trimws(sub(klucz, "", linie[j], fixed = TRUE))
  }
  j <- which(startsWith(linie, "DEFINITION"))[1]
  opis <- ""
  if (!is.na(j)) {
    k <- j + 1L
    while (k <= length(linie) && startsWith(linie[k], "            ")) k <- k + 1L
    opis <- trimws(gsub("\\s+", " ", paste(sub("^DEFINITION", "", linie[j:(k - 1L)]), collapse = " ")))
  }
  nazwa <- sub("\\s.*", "", pole("VERSION"))
  if (!nzchar(nazwa)) nazwa <- sub("\\s.*", "", pole("ACCESSION"))
  # MANE Select: wspólny transkrypt referencyjny NCBI i Ensembl. Dla genu kodującego białko
  # jest dokładnie jeden i to jego domyślnie wybieramy, żeby ten sam gen nie dostawał raz
  # jednej, raz innej izoformy. NCBI zapisuje to w KEYWORDS.
  mane <- any(grepl("MANE Select", linie[startsWith(linie, "KEYWORDS")], fixed = TRUE))

  # Cechy: nowa cecha zaczyna się 5 spacjami i nazwą typu, kontynuacje mają 21 spacji
  cechy <- list()
  if (!is.na(i_cechy) && i_cechy < i_orig - 1L) {
    bl <- linie[(i_cechy + 1L):(i_orig - 1L)]
    start <- which(grepl("^ {5}[^ ]", bl))
    kon <- c(start[-1] - 1L, length(bl))
    for (k in seq_along(start)) {
      b <- bl[start[k]:kon[k]]
      dalej <- trimws(b[-1])
      qs <- grepl("^/", dalej)
      i_q <- which(qs)
      przed <- if (length(i_q)) seq_len(i_q[1] - 1L) else seq_along(dalej)
      lok <- paste0(trimws(sub("^ {5}\\S+\\s*", "", b[1])), paste(dalej[przed], collapse = ""))
      q <- list()
      if (length(i_q)) {
        gr <- cumsum(qs)                      # numer kwalifikatora, do którego należy linia (0 = jeszcze lokalizacja)
        for (m in seq_along(i_q)) {
          t <- paste(dalej[gr == m], collapse = " ")
          klucz <- sub("^/([^=]+).*", "\\1", t)
          wart <- if (grepl("=", t, fixed = TRUE)) sub("^/[^=]+=", "", t) else "TRUE"
          q[[klucz]] <- c(q[[klucz]], gsub("^\"|\"$", "", wart))
        }
      }
      cechy[[length(cechy) + 1L]] <- list(typ = sub("^ {5}(\\S+).*", "\\1", b[1]), lok = lok, q = q)
    }
  }
  typy <- vapply(cechy, function(f) f$typ, "")
  pierwsza <- function(typ, klucz) {
    for (f in cechy[typy == typ]) if (!is.null(f$q[[klucz]])) return(f$q[[klucz]][1])
    NA_character_
  }
  xref <- unlist(lapply(cechy[typy == "gene"], function(f) f$q[["db_xref"]]))
  gid <- xref[grepl("^GeneID:", xref)]
  geneid <- if (length(gid)) sub("^GeneID:", "", gid[1]) else NA_character_

  exony <- data.frame(od = integer(0), do = integer(0))
  for (f in cechy[typy == "exon"]) {
    l <- parsuj_lokalizacje(f$lok)
    if (!is.null(l)) exony <- rbind(exony, data.frame(od = l$od, do = l$do))
  }
  exony <- unique(exony[order(exony$od), , drop = FALSE]); rownames(exony) <- NULL

  # Granica eksonów = ostatnia zasada eksonu, po której zaczyna się następny (w współrzędnych transkryptu)
  zlacza <- integer(0)
  if (nrow(exony) > 1) {
    sasiad <- exony$od[-1] == exony$do[-nrow(exony)] + 1L
    zlacza <- exony$do[-nrow(exony)][sasiad]
    zlacza <- zlacza[zlacza >= 1L & zlacza < nchar(seq)]
  }
  cds <- NULL
  for (f in cechy[typy == "CDS"]) {
    l <- parsuj_lokalizacje(f$lok)
    if (!is.null(l)) { cds <- c(od = min(l$od), do = max(l$do)); break }
  }
  gen <- pierwsza("gene", "gene"); if (is.na(gen)) gen <- pierwsza("CDS", "gene")
  list(nazwa = nazwa, opis = opis, gene = gen, geneid = geneid, seq = seq,
       exony = exony, zlacza = zlacza, cds = cds, mane = mane)
}

# Plik z wieloma rekordami (rozdzielonymi linią "//") -> lista rekordów; pomija odpowiedzi bez rekordu
parsuj_gb <- function(linie) {
  koniec <- which(startsWith(linie, "//"))
  if (!length(koniec) || max(koniec) < length(linie)) koniec <- c(koniec, length(linie))
  pocz <- c(1L, koniec[-length(koniec)] + 1L)
  rek <- Map(function(a, b) linie[a:b], pocz, koniec)
  rek <- Filter(function(r) any(startsWith(r, "LOCUS")), rek)
  lapply(rek, parsuj_rekord_gb)
}

# --- Pobieranie z NCBI ---------------------------------------------------------------

# Czy wejście wygląda na nazwę (symbol) genu, a nie na sekwencję ani accession.
# Sekwencja to same litery ACGTU, więc symbol rozpoznajemy po innym znaku albo po tym, że jest krótki
# (kilkanaście zasad i tak nie nadaje się na matrycę).
wyglada_na_gen <- function(x) {
  x <- trimws(x)
  grepl("^[A-Za-z][A-Za-z0-9._-]{0,19}$", x) && !grepl(RE_ACCESSION, x) &&
    (grepl("[^ACGTUacgtu]", x) || nchar(x) < 10)
}

# Symbol genu -> GeneID. Najpierw szukamy w podanym organizmie, a gdy nic nie ma, bez ograniczenia.
szukaj_genu <- function(symbol, taxid = "9606") {
  id <- character(0); uzyty_taxid <- taxid
  for (tx in unique(c(taxid, ""))) {
    xml <- paste(pobierz_tekst(url_szukaj_genu(symbol, tx)), collapse = "\n")
    id <- gsub("[^0-9]", "", regmatches(xml, gregexpr("<Id>[0-9]+</Id>", xml))[[1]])
    if (length(id)) { uzyty_taxid <- tx; break }
  }
  if (!length(id)) return(NULL)
  opis <- paste(pobierz_tekst(url_opis_genu(id[1])), collapse = "\n")
  wyciag <- function(tag) {
    m <- regmatches(opis, regexpr(paste0("<", tag, ">[^<]*"), opis))
    if (length(m)) sub(paste0("<", tag, ">"), "", m[1]) else NA_character_
  }
  list(geneid = id[1], nazwa = wyciag("Name"), opis = wyciag("Description"),
       organizm = wyciag("ScientificName"), taxid = uzyty_taxid, ile = length(id))
}

# Spośród transkryptów genu wybiera ten, od którego warto zacząć: najchętniej wariant 1 z NM_
wybierz_transkrypt <- function(rek) {
  if (!length(rek)) return(NULL)
  # Najpierw MANE Select - jeden ustalony transkrypt referencyjny na gen. Bez tego o wyborze
  # decydowało, ile izoform akurat pobraliśmy, więc ten sam gen dostawał w zakładce "Projektuj"
  # inny transkrypt niż w "Panelu wielu genów" (TP53: NM_001276760 kontra NM_001407264).
  mane <- vapply(rek, function(x) isTRUE(x$mane), TRUE)
  if (any(mane)) return(rek[[which(mane)[1]]])
  mrna <- vapply(rek, function(x) startsWith(x$nazwa, "NM_"), TRUE)
  kand <- if (any(mrna)) rek[mrna] else rek
  wariant1 <- vapply(kand, function(x) grepl("transcript variant 1[,.]", x$opis), TRUE)
  if (any(wariant1)) kand[[which(wariant1)[1]]] else kand[[1]]
}

# Accession -> rekord GenBank z adnotacjami; sekwencja lub plik -> transkrypt bez adnotacji
wczytaj_transkrypt <- function(wejscie) {
  if (!file.exists(wejscie) && grepl(RE_ACCESSION, wejscie)) {
    if (grepl(RE_GENOMOWE, toupper(wejscie)))
      stop(tlumacz("blad_genom"))
    rek <- parsuj_gb(pobierz_tekst(url_gb(toupper(wejscie))))
    if (!length(rek)) stop(tlumacz("blad_brak_rekordu", wejscie))
    return(rek[[1]])
  }
  list(nazwa = NA_character_, opis = "", gene = NA_character_, geneid = NA_character_,
       seq = wczytaj_sekwencje(wejscie), exony = data.frame(od = integer(0), do = integer(0)),
       zlacza = integer(0), cds = NULL)
}

# Same nazwy rekordów po UID. esummary jest lekkie, więc da się o nie zapytać,
# zanim ściągniemy pełne rekordy GenBank.
nazwy_uid <- function(uid) {
  xml <- paste(pobierz_tekst(url_opisy_nuccore(uid)), collapse = "\n")
  kawalki <- strsplit(xml, "<DocSum>", fixed = TRUE)[[1]][-1]
  if (!length(kawalki)) return(setNames(character(0), character(0)))
  pole <- function(k, wzor) {
    m <- regmatches(k, regexpr(wzor, k))
    if (!length(m)) "" else sub(wzor, "\\1", m)
  }
  id <- vapply(kawalki, pole, "", "<Id>([0-9]+)</Id>", USE.NAMES = FALSE)
  setNames(vapply(kawalki, pole, "", "Name=\"Caption\"[^>]*>([^<]*)<", USE.NAMES = FALSE), id)
}

# Rekordy zatwierdzone (NM_, potem NR_) na początek listy. Rekordy przewidywane (XM_, XR_)
# nie mają adnotacji eksonów, a NCBI potrafi je zwrócić jako pierwsze — przy obcinaniu listy
# wypychały wtedy te właściwe (tak ginął np. transkrypt YWHAZ).
uporzadkuj_uid <- function(uid) {
  nazwy <- tryCatch(nazwy_uid(uid), error = function(e) NULL)
  if (is.null(nazwy) || !length(nazwy)) return(uid)
  n <- unname(nazwy[uid])
  ranga <- ifelse(is.na(n) | !nzchar(n), 3L,
            ifelse(startsWith(n, "NM_"), 0L, ifelse(startsWith(n, "NR_"), 1L, 2L)))
  # W obrębie rangi: rosnąco po numerze accession. Transkrypt referencyjny genu dostawał numer
  # jako pierwszy, więc ma najniższy (TP53: NM_000546 przed NM_001126112). Dzięki temu rekord
  # MANE trafia do pobieranej części listy nawet wtedy, gdy pobieramy tylko kilka izoform.
  numer <- suppressWarnings(as.numeric(sub("^[A-Z]+_?", "", sub("\\..*$", "", n))))
  numer[is.na(numer)] <- Inf
  uid[order(ranga, numer, seq_along(uid))]
}

# Wszystkie transkrypty RefSeq danego genu (po GeneID), najwyżej `maks` sztuk
pobierz_izoformy <- function(geneid, maks = 25) {
  xml <- paste(pobierz_tekst(url_izoformy(geneid)), collapse = "\n")
  uid <- unique(gsub("[^0-9]", "", regmatches(xml, gregexpr("<Link>\\s*<Id>[0-9]+</Id>", xml))[[1]]))
  if (!length(uid)) return(list())
  # Porządkujemy zawsze, nie tylko przy przycinaniu listy. Wcześniej kolejność zależała od tego,
  # ile izoform pobieramy, a to właśnie różniło wynik między zakładkami.
  uid <- uporzadkuj_uid(uid)
  parsuj_gb(pobierz_tekst(url_gb(head(uid, maks))))
}

# Nazwany wektor sekwencji: matryca na początku, potem pozostałe izoformy bez powtórzeń
sekwencje_izoform <- function(tr, inne) {
  wszystkie <- c(list(tr), inne)
  nazwy <- vapply(wszystkie, function(x) if (is.na(x$nazwa)) "matryca" else x$nazwa, "")
  s <- setNames(vapply(wszystkie, function(x) x$seq, ""), nazwy)
  s[!duplicated(nazwy)]
}

# Nagłówki składamy przez setNames, a nie jako nazwy argumentów: nazwa argumentu staje się
# symbolem w kodowaniu systemu, więc polskie litery psują się przy języku bez UTF-8 (patrz UWAGA w app.R).
tabela_izoform <- function(tr, inne) {
  wszystkie <- c(list(tr), inne)
  wszystkie <- wszystkie[!duplicated(vapply(wszystkie, function(x) x$nazwa, ""))]
  d <- data.frame(
    transkrypt = vapply(wszystkie, function(x) x$nazwa, ""),
    opis = vapply(wszystkie, function(x) sub("^[A-Z][a-z]+ [a-z]+ ", "", x$opis), ""),
    dlugosc = vapply(wszystkie, function(x) nchar(x$seq), 0L),
    eksony = vapply(wszystkie, function(x) if (nrow(x$exony)) nrow(x$exony) else NA_integer_, 0L),
    stringsAsFactors = FALSE)
  setNames(d, c(tlumacz("ui_kol_transkrypt"), tlumacz("ui_kol_opis"),
                tlumacz("ui_dlugosc_pz"), tlumacz("ui_kol_eksony")))
}
