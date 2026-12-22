# Silnik do projektowania starterów PCR (tylko base R).

czysc_sekwencje <- function(x) {
  x <- x[!grepl("^\\s*>", x)]                        # usuń nagłówki FASTA
  s <- toupper(gsub("[^A-Za-z]", "", paste(x, collapse = "")))
  s <- chartr("U", "T", s)
  if (!nzchar(s)) stop("Pusta sekwencja.")
  if (grepl("[^ACGTRYSWKMBDHVN]", s)) stop("Sekwencja zawiera niedozwolone znaki.")
  s
}

# Przyjmuje: ścieżkę do FASTA, numer accession (np. NM_002046) albo samą sekwencję
wczytaj_sekwencje <- function(wejscie) {
  if (file.exists(wejscie)) {
    linie <- readLines(wejscie, warn = FALSE)
  } else if (grepl("^[A-Z]{1,2}_?[0-9]{5,}(\\.[0-9]+)?$", wejscie)) {
    url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                  "?db=nuccore&rettype=fasta&retmode=text&id=", wejscie)
    linie <- readLines(url, warn = FALSE)
  } else {
    linie <- strsplit(wejscie, "\n")[[1]]
  }
  if (sum(grepl("^>", linie)) > 1) stop("Podaj tylko jedną sekwencję.")
  czysc_sekwencje(linie)
}

revcomp <- function(s) {
  chartr("ACGT", "TGCA", vapply(lapply(strsplit(s, ""), rev), paste, "", collapse = ""))
}

# Parametry nearest-neighbor (SantaLucia 1998): entalpia i entropia par sąsiednich zasad
NN <- data.frame(
  para = c("AA","TT","AT","TA","CA","TG","GT","AC","CT","AG","GA","TC","CG","GC","GG","CC"),
  dH = c(-7.9,-7.9,-7.2,-7.2,-8.5,-8.5,-8.4,-8.4,-7.8,-7.8,-8.2,-8.2,-10.6,-9.8,-8.0,-8.0),
  dS = c(-22.2,-22.2,-20.4,-21.3,-22.7,-22.7,-22.4,-22.4,-21.0,-21.0,-22.2,-22.2,-27.2,-24.4,-19.9,-19.9)
)

# Temperatura topnienia z poprawką na sole (stężenia: Na, Mg, dNTP w mM, starter w nM)
tm_nn <- function(primer, na = 50, mg = 1.5, dntp = 0.6, oligo = 50) {
  n <- nchar(primer)
  z <- strsplit(primer, "")[[1]]
  i <- match(paste0(z[-n], z[-1]), NN$para)
  konce <- z[c(1, n)] %in% c("G", "C")
  dH <- sum(NN$dH[i]) + sum(ifelse(konce, 0.1, 2.3))
  dS <- sum(NN$dS[i]) + sum(ifelse(konce, -2.8, 4.1))
  ct <- oligo * 1e-9 / 4
  if (primer == revcomp(primer)) { dS <- dS - 1.4; ct <- oligo * 1e-9 }
  sole <- (na + 120 * sqrt(max(mg - dntp, 0))) / 1000
  dS <- dS + 0.368 * (n - 1) * log(sole)
  dH * 1000 / (dS + 1.987 * log(ct)) - 273.15
}

gc_procent <- function(p) 100 * sum(strsplit(p, "")[[1]] %in% c("G", "C")) / nchar(p)

# Najdłuższy ciąg komplementarnych zasad między a i b (uproszczony test dimerów).
# koniec3 = TRUE: liczy tylko ciągi obejmujące koniec 3' startera a lub b.
max_komplementarnosc <- function(a, b, koniec3 = FALSE) {
  x <- strsplit(a, "")[[1]]
  y <- strsplit(revcomp(b), "")[[1]]
  m <- outer(x, y, "==")
  dl <- matrix(0L, length(x), length(y))
  naj <- 0L
  for (i in seq_along(x)) for (j in seq_along(y)) if (m[i, j]) {
    dl[i, j] <- 1L + if (i > 1 && j > 1) dl[i - 1, j - 1] else 0L
    # koniec 3' a = ostatni wiersz; koniec 3' b = pierwsza kolumna revcomp(b)
    liczy <- !koniec3 || i == length(x) || j - dl[i, j] + 1L == 1L
    if (liczy) naj <- max(naj, dl[i, j])
  }
  naj
}

# Czy starter może utworzyć spinkę: trzon >= `trzon` pz, pętla >= 3 nt
ma_hairpin <- function(p, trzon = 4, petla = 3) {
  n <- nchar(p)
  if (n < 2 * trzon + petla) return(FALSE)
  for (i in 1:(n - 2 * trzon - petla + 1)) {
    ogon <- substr(p, i + trzon + petla, n)
    if (grepl(revcomp(substr(p, i, i + trzon - 1)), ogon, fixed = TRUE)) return(TRUE)
  }
  FALSE
}

domyslne <- function() list(
  produkt = c(70, 1000), ile = 10,
  tm_min = 57, tm_opt = 60, tm_max = 63, tm_roznica = 3,
  dl_min = 18, dl_opt = 20, dl_max = 25,
  gc_min = 40, gc_max = 60,
  zakres_f = NULL, zakres_r = NULL,      # c(od, do) na nici plus
  wlasny_f = NULL, wlasny_r = NULL,      # własne startery 5'->3'
  preferuj_3 = FALSE,
  na = 50, mg = 1.5, dntp = 0.6, oligo = 50   # warunki reakcji: mM, mM, mM, nM
)

ocen_startery <- function(seqs, start, koniec, p) {
  d <- data.frame(seq = seqs, start = start, koniec = koniec)
  d <- d[!grepl("[^ACGT]", d$seq), ]
  if (!nrow(d)) return(d)
  d$gc <- vapply(d$seq, gc_procent, 0, USE.NAMES = FALSE)
  d$tm <- vapply(d$seq, tm_nn, 0, na = p$na, mg = p$mg, dntp = p$dntp, oligo = p$oligo,
                 USE.NAMES = FALSE)
  d
}

kara <- function(d, p) {
  clamp <- ifelse(grepl("[GC]$", d$seq), 0, 1)
  abs(d$tm - p$tm_opt) + 0.5 * abs(nchar(d$seq) - p$dl_opt) + clamp
}

kandydaci <- function(szablon, strona, p) {
  n <- nchar(szablon)
  wlasny <- if (strona == "F") p$wlasny_f else p$wlasny_r
  zakres <- if (strona == "F") p$zakres_f else p$zakres_r

  if (!is.null(wlasny)) {
    w <- czysc_sekwencje(wlasny)
    cel <- if (strona == "F") w else revcomp(w)
    poz <- gregexpr(cel, szablon, fixed = TRUE)[[1]]
    if (poz[1] == -1) stop("Własny starter ", strona, " nie pasuje do szablonu.")
    d <- ocen_startery(rep(w, length(poz)), as.integer(poz), as.integer(poz) + nchar(w) - 1L, p)
    d$kara <- kara(d, p)
    return(d)
  }

  od <- if (is.null(zakres)) 1 else max(1, zakres[1])
  do <- if (is.null(zakres)) n else min(n, zakres[2])
  s <- unlist(lapply(p$dl_min:p$dl_max, function(L) if (do - L + 1 >= od) od:(do - L + 1)))
  k <- unlist(lapply(p$dl_min:p$dl_max, function(L) if (do - L + 1 >= od) (od:(do - L + 1)) + L - 1))
  if (!length(s)) stop("Zakres startera ", strona, " jest za krótki.")
  seqs <- substring(szablon, s, k)
  if (strona == "R") seqs <- revcomp(seqs)

  # Najpierw tanie filtry (GC, powtórzenia, koniec 3'), potem droższe (Tm)
  gc <- 100 * (nchar(seqs) - nchar(gsub("[GC]", "", seqs))) / nchar(seqs)
  ost5 <- substring(seqs, nchar(seqs) - 4)
  ok <- gc >= p$gc_min & gc <= p$gc_max &
    !grepl("A{5}|C{5}|G{5}|T{5}", seqs) &
    nchar(gsub("[^GC]", "", ost5)) <= 3
  d <- ocen_startery(seqs[ok], s[ok], k[ok], p)
  if (!nrow(d)) return(d)
  d <- d[d$tm >= p$tm_min & d$tm <= p$tm_max, ]
  d$kara <- kara(d, p)
  d
}

starter_ok <- function(s) {
  !ma_hairpin(s) && max_komplementarnosc(s, s) < 8 && max_komplementarnosc(s, s, TRUE) < 4
}

zaprojektuj_startery <- function(wejscie, ...) {
  p <- modifyList(domyslne(), list(...), keep.null = TRUE)
  zle <- setdiff(names(p), names(domyslne()))
  if (length(zle)) stop("Nieznany parametr: ", paste(zle, collapse = ", "))
  szablon <- wczytaj_sekwencje(wejscie)

  f <- kandydaci(szablon, "F", p)
  r <- kandydaci(szablon, "R", p)
  if (!nrow(f) || !nrow(r)) { message("Brak starterów spełniających kryteria."); return(data.frame()) }

  # Wszystkie pary o poprawnej długości produktu i zbliżonych Tm
  r <- r[order(r$koniec), ]
  pary <- lapply(seq_len(nrow(f)), function(i) {
    a <- findInterval(f$start[i] + p$produkt[1] - 2, r$koniec) + 1
    b <- findInterval(f$start[i] + p$produkt[2] - 1, r$koniec)
    if (a > b) return(NULL)
    j <- a:b
    j <- j[r$start[j] > f$koniec[i] & abs(r$tm[j] - f$tm[i]) <= p$tm_roznica]
    if (!length(j)) return(NULL)
    wynik <- f$kara[i] + r$kara[j] + abs(r$tm[j] - f$tm[i])
    if (p$preferuj_3) wynik <- wynik + 5 * (nchar(szablon) - r$koniec[j]) / nchar(szablon)
    naj <- head(order(wynik), 50)
    cbind(i = i, j = j[naj], wynik = wynik[naj])
  })
  pary <- do.call(rbind, pary)
  if (is.null(pary)) { message("Brak par spełniających kryteria."); return(data.frame()) }
  pary <- pary[order(pary[, "wynik"]), , drop = FALSE]

  # Od najlepszej pary: sprawdź struktury drugorzędowe i pomiń prawie identyczne pary
  cache <- new.env()
  dobry <- function(s, wlasny) {
    if (!is.null(wlasny)) return(TRUE)
    if (is.null(cache[[s]])) cache[[s]] <- starter_ok(s)
    cache[[s]]
  }
  wybrane <- list(); fs <- rs <- integer(0)
  for (w in seq_len(nrow(pary))) {
    x <- f[pary[w, "i"], ]; y <- r[pary[w, "j"], ]
    if (any(abs(fs - x$start) < 10 & abs(rs - y$koniec) < 10)) next
    if (!dobry(x$seq, p$wlasny_f) || !dobry(y$seq, p$wlasny_r)) next
    if (max_komplementarnosc(x$seq, y$seq, TRUE) >= 4 || max_komplementarnosc(x$seq, y$seq) >= 8) next
    fs <- c(fs, x$start); rs <- c(rs, y$koniec)
    wybrane[[length(wybrane) + 1]] <- data.frame(
      forward = x$seq, reverse = y$seq,
      tm_f = round(x$tm, 1), tm_r = round(y$tm, 1),
      gc_f = round(x$gc, 1), gc_r = round(y$gc, 1),
      start_f = x$start, koniec_r = y$koniec,
      produkt_pz = y$koniec - x$start + 1,
      kara = round(unname(pary[w, "wynik"]), 2))
    if (length(wybrane) >= p$ile) break
  }
  if (!length(wybrane)) { message("Wszystkie pary odpadły na dimerach/spinkach."); return(data.frame()) }
  do.call(rbind, wybrane)
}
