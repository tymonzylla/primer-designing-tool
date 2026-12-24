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
cat("Testy słownika OK (", length(TEKSTY), "kluczy )\n")
