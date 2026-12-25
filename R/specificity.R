# Uproszczony test specyficzności: szuka niechcianych produktów w podanej bazie sekwencji.

# Baza: plik FASTA (może mieć wiele sekwencji), accession po przecinku albo gotowy,
# nazwany wektor sekwencji — aplikacja sama zamienia nazwy genów na transkrypty.
wczytaj_baze <- function(wejscie) {
  if (!is.null(names(wejscie)))
    return(vapply(wejscie, czysc_sekwencje, "", USE.NAMES = TRUE))
  if (file.exists(wejscie)) {
    linie <- readLines(wejscie, warn = FALSE)
  } else {
    url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                  "?db=nuccore&rettype=fasta&retmode=text&id=", gsub(" ", "", wejscie))
    # przez wspólną funkcję, żeby obowiązywał odstęp między zapytaniami do NCBI
    # i jedna ponowna próba; bez aplikacji (sam skrypt) zostaje zwykłe readLines
    linie <- if (exists("pobierz_tekst", mode = "function")) pobierz_tekst(url)
             else readLines(url, warn = FALSE)
  }
  linie <- linie[nzchar(trimws(linie))]
  if (!length(linie) || !startsWith(linie[1], ">")) stop(tlumacz("blad_baza_fasta"))
  grupa <- cumsum(startsWith(linie, ">"))
  baza <- vapply(split(linie, grupa), czysc_sekwencje, "")
  names(baza) <- sub("^>\\s*(\\S+).*", "\\1", linie[startsWith(linie, ">")])
  baza
}

# Miejsca, w których starter może się przyłączyć (na obu niciach).
# Warunek: <= max_mm niedopasowań łącznie i <= max_mm3 w ostatnich 5 zasadach od końca 3'.
miejsca <- function(starter, sekwencja, max_mm = 3, max_mm3 = 1) {
  s <- utf8ToInt(sekwencja)
  L <- nchar(starter)
  ile <- length(s) - L + 1
  if (ile < 1) return(data.frame(poz = integer(0), nic = character(0)))
  szukaj <- function(wzor, koniec3) {
    w <- utf8ToInt(wzor)
    mm <- mm3 <- integer(ile)
    for (k in seq_len(L)) {
      rozne <- s[k:(k + ile - 1)] != w[k]
      mm <- mm + rozne
      if (k %in% koniec3) mm3 <- mm3 + rozne
    }
    which(mm <= max_mm & mm3 <= max_mm3)
  }
  plus <- szukaj(starter, (L - 4):L)     # koniec 3' po prawej
  minus <- szukaj(revcomp(starter), 1:5) # na drugiej nici koniec 3' po lewej
  data.frame(poz = c(plus, minus), nic = rep(c("+", "-"), c(length(plus), length(minus))))
}

# Wszystkie niechciane produkty jednej pary (także F+F i R+R)
produkty_uboczne <- function(forward, reverse, zamierzony, baza, max_produkt = 4000) {
  wynik <- list()
  for (nazwa in names(baza)) {
    sek <- baza[[nazwa]]
    startery <- c(F = forward, R = reverse)
    m <- do.call(rbind, lapply(names(startery), function(x) {
      d <- miejsca(startery[[x]], sek)
      d$starter <- rep(x, nrow(d))
      d$dl <- rep(nchar(startery[[x]]), nrow(d))
      d
    }))
    lewe <- m[m$nic == "+", ]; prawe <- m[m$nic == "-", ]
    for (i in seq_len(nrow(lewe))) {
      konce <- prawe$poz + prawe$dl - 1
      dl <- konce - lewe$poz[i] + 1
      for (j in which(prawe$poz >= lewe$poz[i] + lewe$dl[i] & dl <= max_produkt)) {
        # Produkt o sekwencji identycznej z zamierzonym też jest produktem ubocznym — i to
        # najgroźniejszym, bo nie da się go odróżnić ani na żelu, ani po Tm topnienia.
        # Do wersji 1.0 był tu `next`: paralog różniący się jedną zasadą był zgłaszany,
        # a identyczny przechodził jako czysty, czyli dokładnie odwrotnie niż ryzyko.
        wynik[[length(wynik) + 1]] <- data.frame(
          sekwencja = nazwa, startery = paste0(lewe$starter[i], "+", prawe$starter[j]),
          produkt_pz = dl[j],
          identyczny = nzchar(zamierzony) && substr(sek, lewe$poz[i], konce[j]) == zamierzony)
      }
    }
  }
  do.call(rbind, wynik)
}

# Projektuje pary i ustawia te bez produktów ubocznych na początku listy
zaprojektuj_specyficzne <- function(wejscie, baza, ile = 10, ...) {
  szablon <- wczytaj_sekwencje(wejscie)
  baza <- wczytaj_baze(baza)
  pary <- zaprojektuj_startery(szablon, ile = ile * 3, ...)
  if (!nrow(pary)) return(pary)
  uboczne <- lapply(seq_len(nrow(pary)), function(i) {
    produkty_uboczne(pary$forward[i], pary$reverse[i],
                     substr(szablon, pary$start_f[i], pary$koniec_r[i]), baza)
  })
  pary$uboczne <- vapply(uboczne, function(u) if (is.null(u)) 0L else nrow(u), 0L)
  pary$gdzie <- vapply(uboczne, function(u) {
    if (is.null(u)) return("-")
    opis <- paste0(u$sekwencja, " (", u$produkt_pz, " pz",
                   ifelse(u$identyczny, paste0(", ", tlumacz("ui_produkt_identyczny")), ""), ")")
    paste(unique(opis), collapse = "; ")
  }, "")
  pary <- head(pary[order(pary$uboczne > 0, pary$kara), ], ile)
  rownames(pary) <- NULL
  pary
}
