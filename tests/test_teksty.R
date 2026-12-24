# Uruchom z głównego folderu:  Rscript tests/test_teksty.R
# Pilnuje słownika: obie wersje językowe muszą istnieć i mieć zgodne wstawki,
# bo rozjazd (%d w jednej, %s w drugiej) daje błąd albo bzdurę na ekranie.
if (!isTRUE(l10n_info()[["UTF-8"]]))
  for (loc in c("C.UTF-8", "en_US.UTF-8", "pl_PL.UTF-8"))
    if (nzchar(suppressWarnings(Sys.setlocale("LC_ALL", loc)))) break
source("R/teksty.R")

stopifnot(length(TEKSTY) > 200, !is.null(names(TEKSTY)), all(nzchar(names(TEKSTY))),
          !anyDuplicated(names(TEKSTY)))

# --- 1. obie wersje istnieją i nie są puste -----------------------------------------
for (k in names(TEKSTY)) {
  w <- TEKSTY[[k]]
  if (!is.list(w) || !all(c("pl", "en") %in% names(w)))
    stop("Klucz ", k, " nie ma obu wersji językowych.")
  if (!nzchar(w$pl) || !nzchar(w$en)) stop("Klucz ", k, " ma pustą wersję.")
}

# --- 2. zgodne wstawki sprintf --------------------------------------------------------
wstawki <- function(s) regmatches(s, gregexpr("%[-0-9.]*[a-zA-Z]", s))[[1]]
for (k in names(TEKSTY)) {
  a <- wstawki(TEKSTY[[k]]$pl); b <- wstawki(TEKSTY[[k]]$en)
  if (!identical(a, b))
    stop("Klucz ", k, ": wstawki się różnią (pl: ", paste(a, collapse = " "),
         " | en: ", paste(b, collapse = " "), ")")
}

# --- 3. polskie znaki nie zostały w wersji angielskiej -----------------------------------
# (dopuszczamy je tylko tam, gdzie angielski celowo jest taki sam, np. nazwy łacińskie)
podejrzane <- names(TEKSTY)[vapply(TEKSTY, function(w)
  grepl("[ąćęłńśźżĄĆĘŁŃŚŹŻ]", w$en), TRUE)]
if (length(podejrzane)) stop("Polskie znaki w wersji angielskiej: ", paste(podejrzane, collapse = ", "))

# --- 4. przełączanie języka ---------------------------------------------------------------
jezyk_ustaw("pl"); stopifnot(jezyk() == "pl", tlumacz("ui_tytul") == "Projektant starterów")
jezyk_ustaw("en"); stopifnot(jezyk() == "en", tlumacz("ui_tytul") == "Primer designer")
jezyk_ustaw("klingon"); stopifnot(jezyk() == "pl")          # nieznany język to polski
jezyk_ustaw(NULL); stopifnot(jezyk() == "pl")
jezyk_ustaw(character(0)); stopifnot(jezyk() == "pl")
jezyk_ustaw("en")
stopifnot(tlumacz("ui_wybrana_para", 3) == "Selected pair: 3")
jezyk_ustaw("pl")
stopifnot(tlumacz("ui_wybrana_para", 3) == "Wybrana para: 3")
stopifnot(inherits(try(tlumacz("klucza_nie_ma"), silent = TRUE), "try-error"))

# --- 5. wszystkie klucze używane w kodzie istnieją w słowniku ------------------------------
pliki <- c("app.R", list.files("R", full.names = TRUE))
uzyte <- unique(unlist(lapply(pliki, function(f) {
  linie <- readLines(f, warn = FALSE, encoding = "UTF-8")
  linie <- linie[!grepl("^\\s*#", linie)]            # przykłady w komentarzach to nie użycia
  s <- paste(linie, collapse = "\n")
  regmatches(s, gregexpr('tlumacz\\("[a-zA-Z0-9_]+"', s))[[1]]
})))
uzyte <- sub('^tlumacz\\("', "", sub('"$', "", uzyte))
brakujace <- setdiff(uzyte, names(TEKSTY))
if (length(brakujace)) stop("Kod używa kluczy, których nie ma w słowniku: ",
                            paste(brakujace, collapse = ", "))
stopifnot(length(uzyte) > 150)

# --- 6. każdy klucz jest gdzieś używany ----------------------------------------------------
# Szukamy nazwy klucza jako napisu w kodzie, bo część trafia do tlumacz() okrężnie
# (przez wektor nazw albo wyrażenie warunkowe), czego prosty wzorzec by nie złapał.
kod <- paste(unlist(lapply(pliki, function(f) {
  linie <- readLines(f, warn = FALSE, encoding = "UTF-8")
  linie[!grepl("^\\s*#", linie)]
})), collapse = "\n")
nieuzyte <- names(TEKSTY)[!vapply(names(TEKSTY),
  function(k) grepl(paste0('"', k, '"'), kod, fixed = TRUE), TRUE)]
if (length(nieuzyte)) stop("Klucze w słowniku, z których nikt nie korzysta: ",
                           paste(nieuzyte, collapse = ", "))
# --- 7. w wersji angielskiej nic polskiego nie wycieka do WYJŚCIA ---------------------------
# Punkty 5 i 6 pilnują samego słownika, ale nie łapią tekstu wpisanego wprost w kod, który
# generuje HTML albo SVG. Tak właśnie przeszło "337 pz" i podpis żelu w wersji angielskiej:
# oba siedziały w sprintf w R/narzedzia.R, więc żaden test słownika nie mógł ich zobaczyć.
source("R/primer_design.R"); source("R/specificity.R"); source("R/narzedzia.R")
jezyk_ustaw("en")
set.seed(3)
szab <- paste(sample(c("A", "C", "G", "T"), 600, TRUE), collapse = "")
w <- zaprojektuj_startery(szab, ile = 1, produkt = c(100, 300))
w <- dodaj_ogony(w, zbuduj_ogon("BamHI", "AAA"), zbuduj_ogon("EcoRI", "AAA"))
wyjscie <- c(
  zel_svg(337), zel_svg(9000),
  zel_panelu_svg(c(400, 250), c("GAPDH", "ACTB")),
  widok_sekwencji(szab, w[1, ], enzymy = "BamHI"),
  paste(rysuj_dimer("GCGCGCGCGC", "GCGCGCGCGC", 0), collapse = "\n"),
  paste(rysuj_spinke("GGGGCAAAATGCCCC", najlepsza_spinka("GGGGCAAAATGCCCC")), collapse = "\n"),
  dodaj_izoformy(w, c(pelna = szab, obca = paste(rev(strsplit(szab, "")[[1]]), collapse = "")))$izo_opis)
razem <- paste(wyjscie, collapse = "\n")
# polskie znaki diakrytyczne
diakr <- regmatches(razem, gregexpr("[\u0105\u0107\u0119\u0142\u0144\u00f3\u015b\u017a\u017c\u0104\u0106\u0118\u0141\u0143\u00d3\u015a\u0179\u017b]", razem))[[1]]
if (length(diakr)) stop("Polskie znaki w wyjściu wersji angielskiej: ", paste(unique(diakr), collapse = ""))
# polskie słowa, które najłatwiej zostawić w sprintf
for (slowo in c("\\bpz\\b", "\\bzel\\b", "\\bpara\\b", "\\bstarter\\b", "\\bdlugosc\\b"))
  if (grepl(slowo, razem, ignore.case = TRUE))
    stop("Polskie słowo w wyjściu wersji angielskiej: ", slowo)
# a w wersji polskiej te same rysunki mają być po polsku
jezyk_ustaw("pl")
stopifnot(grepl("337 pz", zel_svg(337), fixed = TRUE),
          grepl("Wirtualny", zel_svg(337), fixed = TRUE))
jezyk_ustaw("en")
stopifnot(grepl("337 bp", zel_svg(337), fixed = TRUE))
jezyk_ustaw("pl")

# --- 8. eksport CSV -------------------------------------------------------------------------
jezyk_ustaw("pl")
pl_plik <- tempfile(fileext = ".csv"); zapisz_csv(w, pl_plik)
bajty <- readBin(pl_plik, "raw", 3)
stopifnot(identical(as.integer(bajty), c(239L, 187L, 191L)))      # BOM dla Excela
linia <- readLines(pl_plik, warn = FALSE, encoding = "UTF-8")[1]
stopifnot(grepl(";", linia, fixed = TRUE), !grepl("forward_pelny", linia, fixed = TRUE),
          grepl("Produkt (pz)", linia, fixed = TRUE))
jezyk_ustaw("en")
en_plik <- tempfile(fileext = ".csv"); zapisz_csv(w, en_plik)
stopifnot(!identical(as.integer(readBin(en_plik, "raw", 3)), c(239L, 187L, 191L)))
linia_en <- readLines(en_plik, warn = FALSE, encoding = "UTF-8")[1]
stopifnot(grepl("Product (bp)", linia_en, fixed = TRUE), !grepl(";", linia_en, fixed = TRUE))
unlink(c(pl_plik, en_plik))
jezyk_ustaw("pl")

cat("Testy słownika OK (", length(TEKSTY), "kluczy )\n")
