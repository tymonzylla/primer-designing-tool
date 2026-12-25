# Narzędzia v0.4/v0.5: ogony 5', enzymy restrykcyjne, widok sekwencji, wirtualny żel, analiza własnych starterów.
# Wymaga wcześniej wczytanego R/primer_design.R i R/specificity.R.

# Popularne enzymy (wszystkie miejsca są palindromami, więc wystarczy szukać na jednej nici)
ENZYMY <- c(
  BamHI = "GGATCC", BglII = "AGATCT", ClaI = "ATCGAT", EcoRI = "GAATTC", EcoRV = "GATATC",
  HindIII = "AAGCTT", KpnI = "GGTACC", NcoI = "CCATGG", NdeI = "CATATG", NheI = "GCTAGC",
  NotI = "GCGGCCGC", PstI = "CTGCAG", SacI = "GAGCTC", SalI = "GTCGAC", SmaI = "CCCGGG",
  SpeI = "ACTAGT", XbaI = "TCTAGA", XhoI = "CTCGAG"
)

# Pozycje (początki) wszystkich wystąpień motywu w sekwencji
pozycje_miejsca <- function(seq, motyw) {
  p <- gregexpr(motyw, seq, fixed = TRUE)[[1]]
  if (p[1] == -1) integer(0) else as.integer(p)
}

# Ogon 5' = dodatkowe zasady ("klamra") + miejsce enzymu. Zwraca napis ACGT (może być pusty).
zbuduj_ogon <- function(enzym = "", klamra = "") {
  k <- toupper(gsub("[^A-Za-z]", "", klamra))
  if (grepl("[^ACGT]", k)) stop(tlumacz("blad_ogon_znaki"))
  # Nieznana nazwa enzymu nie może przejść po cichu: użytkownik dostałby startery bez miejsca
  # cięcia i nie miałby jak tego zauważyć. Z listy wyboru taka nazwa nie przyjdzie, ale
  # funkcja musi być uczciwa także wtedy, gdy ktoś wywoła ją wprost.
  if (length(enzym) == 1 && nzchar(enzym) && !enzym %in% names(ENZYMY))
    stop(tlumacz("blad_nieznany_enzym", enzym))
  miejsce <- if (length(enzym) == 1 && enzym %in% names(ENZYMY)) ENZYMY[[enzym]] else ""
  paste0(k, miejsce)
}

# Ile razy każdy enzym tnie w danej sekwencji (nazwany wektor liczb)
ciecia_enzymow <- function(seq, enzymy = names(ENZYMY)) {
  vapply(enzymy, function(e) length(pozycje_miejsca(seq, ENZYMY[[e]])), 0L)
}

# Dokleja do tabeli par pełne startery (z ogonami), długość całego produktu, Tm i orientacyjne Ta.
dodaj_ogony <- function(w, ogon_f = "", ogon_r = "", p = domyslne()) {
  tm_pelny <- function(s) vapply(s, tm_nn, 0, na = p$na, mg = p$mg, dntp = p$dntp,
                                 oligo = p$oligo, USE.NAMES = FALSE)
  w$ogon_f <- rep(ogon_f, nrow(w)); w$ogon_r <- rep(ogon_r, nrow(w))
  w$forward_pelny <- paste0(ogon_f, w$forward)
  w$reverse_pelny <- paste0(ogon_r, w$reverse)
  w$produkt_calk <- w$produkt_pz + nchar(ogon_f) + nchar(ogon_r)
  w$tm_f_pelny <- round(tm_pelny(w$forward_pelny), 1)
  w$tm_r_pelny <- round(tm_pelny(w$reverse_pelny), 1)
  w$ta <- ta_dolne(w$tm_f, w$tm_r)

  # Ogon 5' nie przyłącza się do matrycy, więc nie wchodzi do oceny samego przyłączania —
  # i dlatego silnik dobiera startery po ich części matrycowej. Ale w probówce ogon jest
  # i może się sklejać. Wszystkie miejsca restrykcyjne z naszej listy to palindromy (taka
  # jest natura enzymów typu II), więc ten sam enzym na obu starterach TWORZY dimer z samej
  # definicji: dla NotI wychodzi -13,5 kcal/mol, czyli daleko za progiem odrzucenia.
  # Liczymy więc strukturę całych starterów osobno i mówimy o niej użytkownikowi.
  if (nzchar(ogon_f) || nzchar(ogon_r)) {
    w$dimer_pelny_dg <- mapply(function(a, b) dg_dimer(a, b, FALSE, p$na, p$mg, p$dntp),
                               w$forward_pelny, w$reverse_pelny, USE.NAMES = FALSE)
    w$dimer3_pelny_dg <- mapply(function(a, b) dg_dimer(a, b, TRUE, p$na, p$mg, p$dntp),
                                w$forward_pelny, w$reverse_pelny, USE.NAMES = FALSE)
    w$spinka_pelny_dg <- pmin(
      vapply(w$forward_pelny, dg_spinka, 0, na = p$na, mg = p$mg, dntp = p$dntp, USE.NAMES = FALSE),
      vapply(w$reverse_pelny, dg_spinka, 0, na = p$na, mg = p$mg, dntp = p$dntp, USE.NAMES = FALSE))
  }
  w
}

# Czy ogony psują parę, która bez nich była dobra? Zwraca NULL, gdy nie ma czego zgłaszać.
ogony_psuja <- function(wiersz, p = domyslne()) {
  if (is.null(wiersz$dimer_pelny_dg)) return(NULL)
  powody <- c(
    if (wiersz$dimer_pelny_dg <= p$dg_dimer_max) tlumacz("ogon_dimer", wiersz$dimer_pelny_dg),
    if (wiersz$dimer3_pelny_dg <= p$dg_dimer3_max) tlumacz("ogon_dimer3", wiersz$dimer3_pelny_dg),
    if (wiersz$spinka_pelny_dg <= p$dg_spinka_max) tlumacz("ogon_spinka", wiersz$spinka_pelny_dg))
  if (length(powody)) powody else NULL
}

# Sekwencja produktu z ogonami, 5'->3' po nici plus
sekwencja_produktu <- function(szablon, wiersz) {
  paste0(wiersz$ogon_f, substr(szablon, wiersz$start_f, wiersz$koniec_r), revcomp(wiersz$ogon_r))
}

# HTML widoku sekwencji: fragment matrycy z kontekstem, starter F, starter R i wybrane miejsca enzymów.
# Kody klas: k0 kontekst, k1 produkt, k2 forward, k3 reverse, k4 miejsce enzymu.
# Granice eksonów (pozycja ostatniej zasady eksonu): pierwsza zasada następnego eksonu dostaje klasę "zl" (kreska z lewej).
widok_sekwencji <- function(szablon, wiersz, enzymy = character(0), kontekst = 60, szer = 60,
                            zlacza = integer(0)) {
  n <- nchar(szablon)
  od <- max(1L, wiersz$start_f - kontekst)
  do <- min(n, wiersz$koniec_r + kontekst)
  kod <- integer(n)
  kod[wiersz$start_f:wiersz$koniec_r] <- 1L
  for (e in intersect(enzymy, names(ENZYMY))) {
    for (p0 in pozycje_miejsca(szablon, ENZYMY[[e]]))
      kod[p0:(p0 + nchar(ENZYMY[[e]]) - 1L)] <- 4L
  }
  kod[wiersz$start_f:(wiersz$start_f + nchar(wiersz$forward) - 1L)] <- 2L
  kod[(wiersz$koniec_r - nchar(wiersz$reverse) + 1L):wiersz$koniec_r] <- 3L
  zl <- zlacza[zlacza >= 1 & zlacza < n]
  kod[zl + 1L] <- kod[zl + 1L] + 10L           # +10 = znacznik granicy eksonów

  znaki <- strsplit(substr(szablon, od, do), "")[[1]]
  k <- kod[od:do]
  idx <- seq_along(znaki)
  grupy <- split(idx, (idx - 1L) %/% szer)
  wiersze <- vapply(grupy, function(i) {
    r <- rle(k[i])
    koniec <- cumsum(r$lengths); pocz <- koniec - r$lengths + 1L
    spany <- vapply(seq_along(r$values), function(m)
      sprintf("<span class='k%d%s'>%s</span>", r$values[m] %% 10L, if (r$values[m] >= 10L) " zl" else "",
              paste(znaki[i[pocz[m]:koniec[m]]], collapse = "")), "")
    sprintf("<div class='wiersz'><span class='nr'>%d</span>%s</div>", od + i[1] - 1L, paste(spany, collapse = ""))
  }, "")
  paste0("<div class='widok-seq'>", paste(wiersze, collapse = ""), "</div>")
}

# SVG wirtualnego żelu: drabina i prążek produktu (skala logarytmiczna)
zel_svg <- function(bp, drabina = c(100, 200, 300, 500, 750, 1000, 1500, 2000, 3000, 5000)) {
  gora <- log10(5000); dol <- log10(100)
  y <- function(x) 18 + (gora - log10(pmin(pmax(x, 100), 5000))) / (gora - dol) * 164
  prazki <- sprintf("<rect x='44' y='%.1f' width='48' height='2.5' fill='#cfd9df'/><text x='38' y='%.1f' font-size='9' text-anchor='end' fill='#9fb3c1'>%d</text>",
                    y(drabina) - 1, y(drabina) + 3, as.integer(drabina))
  uwaga <- if (bp > 5000) sprintf("<text x='145' y='196' font-size='9' text-anchor='middle' fill='#9fb3c1'>%s</text>",
                                  sub("^>", "&gt;", tlumacz("ui_zel_powyzej"))) else ""
  sprintf(paste0("<svg viewBox='0 0 190 200' role='img' aria-label='%s'>",
                 "<rect width='190' height='200' rx='6' fill='#12263a'/>%s",
                 "<rect x='118' y='14' width='54' height='6' rx='2' fill='#0b2030'/>",
                 "<rect x='118' y='%.1f' width='54' height='3.5' fill='#ffffff'/>",
                 "<text x='145' y='%.1f' font-size='10' text-anchor='middle' fill='#ffffff'>%s</text>%s</svg>"),
          tlumacz("ui_zel_opis"), paste(prazki, collapse = ""), y(bp) - 1.5,
          min(y(bp) + 15, 192), tlumacz("ui_jedn_pz", as.integer(bp)), uwaga)
}

# Żel całego panelu: drabina i JEDNA ścieżka ze wszystkimi produktami. W multipleksie
# wszystko leci w jednej probówce, więc i na żelu jest to jedna ścieżka — dzięki temu od razu
# widać, czy prążki dadzą się od siebie odróżnić.
zel_panelu_svg <- function(bp, etykiety,
                           drabina = c(100, 200, 300, 500, 750, 1000, 1500, 2000, 3000, 5000)) {
  gora <- log10(5000); dol <- log10(100)
  y <- function(x) 18 + (gora - log10(pmin(pmax(x, 100), 5000))) / (gora - dol) * 164
  k <- order(-bp); bp <- bp[k]; etykiety <- etykiety[k]
  yy <- y(bp)
  # Prążki zostają tam, gdzie wypadają; rozsuwamy tylko podpisy, żeby dały się przeczytać.
  et <- yy
  if (length(et) > 1) for (i in 2:length(et)) if (et[i] - et[i - 1] < 11) et[i] <- et[i - 1] + 11
  et <- pmin(et, 192)
  wzorzec <- sprintf(paste0("<rect x='44' y='%.1f' width='44' height='2.5' fill='#cfd9df'/>",
                            "<text x='38' y='%.1f' font-size='9' text-anchor='end' fill='#9fb3c1'>%d</text>"),
                     y(drabina) - 1, y(drabina) + 3, as.integer(drabina))
  prazki <- sprintf("<rect x='112' y='%.1f' width='50' height='3.5' fill='#ffffff'/>", yy - 1.75)
  podpisy <- sprintf("<text x='168' y='%.1f' font-size='9.5' fill='#dbe7ee'>%s — %d</text>",
                     et + 3, etykiety, as.integer(bp))
  sprintf(paste0("<svg viewBox='0 0 300 200' role='img' aria-label='%s'>",
                 "<rect width='300' height='200' rx='6' fill='#12263a'/>%s",
                 "<rect x='112' y='14' width='50' height='6' rx='2' fill='#0b2030'/>%s%s</svg>"),
          tlumacz("ui_zel_panelu_opis"), paste(wzorzec, collapse = ""),
          paste(prazki, collapse = ""), paste(podpisy, collapse = ""))
}

# --- Analiza własnych starterów -------------------------------------------------

czysc_starter <- function(x, nazwa) {
  s <- toupper(gsub("[^A-Za-z]", "", x))
  s <- chartr("U", "T", s)
  if (nchar(s) < 10) stop(tlumacz("blad_starter_krotki", nazwa))
  if (nchar(s) > 80) stop(tlumacz("blad_starter_dlugi", nazwa))
  if (grepl("[^ACGT]", s)) stop(tlumacz("blad_starter_znaki", nazwa))
  s
}

analiza_startera <- function(s, p = domyslne()) {
  list(seq = s, dl = nchar(s), gc = gc_procent(s), dg3 = dg_koniec3(s),
       tm = tm_nn(s, na = p$na, mg = p$mg, dntp = p$dntp, oligo = p$oligo),
       spinka_dg = dg_spinka(s, na = p$na, mg = p$mg, dntp = p$dntp),
       dimer_dg = dg_dimer(s, s, FALSE, p$na, p$mg, p$dntp),
       dimer3_dg = dg_dimer(s, s, TRUE, p$na, p$mg, p$dntp),
       seria = najdluzsza_seria(s), dinukl = powtorzenie_dinukleotydowe(s),
       gc3 = gc_koniec3(s), klamra = grepl("[GC]$", s))
}

# Jeden werdykt zamiast samych liczb: "ok", "uwaga" albo "odrzuc".
# "odrzuc" to warunki, przy których starter po prostu nie powinien iść do syntezy;
# "uwaga" to odstępstwa od zalecanych zakresów, z którymi reakcja zwykle jeszcze działa.
werdykt_startera <- function(a, p = domyslne()) {
  odrzuc <- c(
    if (a$spinka_dg <= p$dg_spinka_max) tlumacz("werd_spinka"),
    if (a$dimer_dg <= p$dg_dimer_max) tlumacz("werd_self"),
    if (a$dimer3_dg <= p$dg_dimer3_max) tlumacz("werd_self3"),
    if (a$seria >= 5) tlumacz("werd_seria", a$seria),
    if (a$gc < 30 || a$gc > 70) tlumacz("werd_gc_skrajne", a$gc),
    if (a$dl < 15 || a$dl > 35) tlumacz("werd_dlugosc_skrajna", a$dl))
  uwagi <- c(
    if (a$gc >= 30 && a$gc < 40 || a$gc > 60 && a$gc <= 70) tlumacz("werd_gc", a$gc),
    if (a$dl >= 15 && a$dl < 18 || a$dl > 25 && a$dl <= 35) tlumacz("werd_dlugosc", a$dl),
    if (a$tm < 55 || a$tm > 65) tlumacz("werd_tm", a$tm),
    if (!a$klamra) tlumacz("werd_klamra"),
    if (a$gc3 >= 4) tlumacz("werd_gc3", a$gc3),
    if (a$dinukl >= 4) tlumacz("werd_dinukl", a$dinukl),
    if (!is.na(a$dg3) && a$dg3 <= -9) tlumacz("werd_dg3", a$dg3))
  if (length(odrzuc)) list(stan = "odrzuc", powody = odrzuc)
  else if (length(uwagi)) list(stan = "uwaga", powody = uwagi)
  else list(stan = "ok", powody = character(0))
}

# Gdzie starter może się przyłączyć w matrycy (do 3 niedopasowań, maks. 1 w ostatnich 5 zasadach od 3')
dopasowania <- function(starter, szablon, max_mm = 3) {
  m <- miejsca(starter, szablon, max_mm = max_mm, max_mm3 = 1)
  if (!nrow(m)) return(data.frame(poz = integer(0), nic = character(0), niedop = integer(0)))
  L <- nchar(starter)
  cel <- ifelse(m$nic == "+", starter, revcomp(starter))
  frag <- substring(szablon, m$poz, m$poz + L - 1L)
  nd <- vapply(seq_along(frag), function(i) sum(strsplit(frag[i], "")[[1]] != strsplit(cel[i], "")[[1]]), 0L)
  d <- data.frame(poz = m$poz, nic = m$nic, niedop = nd, stringsAsFactors = FALSE)
  d[order(d$niedop, d$poz), ]
}

# Produkty, które daje para: forward na nici plus + reverse na nici minus
produkty_pary <- function(df_f, df_r, lf, lr, max_produkt = 4000) {
  a <- df_f[df_f$nic == "+", ]; b <- df_r[df_r$nic == "-", ]
  if (!nrow(a) || !nrow(b)) return(data.frame())
  g <- expand.grid(i = seq_len(nrow(a)), j = seq_len(nrow(b)))
  od <- a$poz[g$i]; do <- b$poz[g$j] + lr - 1L
  ok <- b$poz[g$j] >= od + lf & (do - od + 1L) <= max_produkt
  if (!any(ok)) return(data.frame())
  g <- g[ok, ]
  d <- data.frame(od = a$poz[g$i], do = b$poz[g$j] + lr - 1L, produkt_pz = b$poz[g$j] + lr - a$poz[g$i],
                  niedop_f = a$niedop[g$i], niedop_r = b$niedop[g$j])
  d <- d[order(d$niedop_f + d$niedop_r, d$produkt_pz), ]
  head(d, 10)
}

# --- Rysowanie dimerów i spinek (v0.8) -------------------------------------------
# Pokazujemy, GDZIE startery się ze sobą sklejają, a nie tylko że się sklejają.

komplementarne <- function(x, y) {
  (x == "A" & y == "T") | (x == "T" & y == "A") | (x == "G" & y == "C") | (x == "C" & y == "G")
}

# Najlepsze ułożenie dwóch starterów względem siebie.
# Górna nić: a zapisany 5'->3'. Dolna: b zapisany 3'->5' (czyli odwrócony), bo nici są antyrównoległe.
# Wybieramy ułożenie o najdłuższym ciągu sparowanych zasad; przy remisie to z większą liczbą par.
najlepszy_dimer <- function(a, b, tylko_koniec3 = FALSE, p = domyslne())
  najstabilniejszy_rejestr(a, b, tylko_koniec3, p$na, p$mg, p$dntp)

# Trzy linie tekstu: górny starter, mostki, dolny starter
rysuj_dimer <- function(a, b, przesuniecie) {
  x <- strsplit(a, "")[[1]]
  y <- rev(strsplit(b, "")[[1]])
  na <- length(x); nb <- length(y)
  od <- min(1, 1 + przesuniecie); do <- max(na, nb + przesuniecie)
  poz <- od:do
  znak <- function(wek, przes) vapply(poz, function(k) {
    i <- k - przes
    if (i >= 1 && i <= length(wek)) wek[i] else " "
  }, "")
  gora <- znak(x, 0)
  dol <- znak(y, przesuniecie)
  most <- ifelse(gora != " " & dol != " " & komplementarne(gora, dol), "|", " ")
  c(paste0("5'-", paste(gora, collapse = ""), "-3'"),
    paste0("   ", paste(most, collapse = ""), "   "),
    paste0("3'-", paste(dol, collapse = ""), "-5'"))
}

# Spinka: starter sklejający się sam ze sobą.
# Trzon to lewe ramię z[i..i+L-1] sparowane z prawym ramieniem z[koniec-L+1..koniec],
# czytanym od końca; pomiędzy nimi pętla o długości >= petla. Zwraca NULL, gdy nie ma trzonu >= trzon.
najlepsza_spinka <- function(p, trzon = 2, petla = 3, par = domyslne())
  najstabilniejsza_spinka(p, trzon, petla, par$na, par$mg, par$dntp)

# Rysunek spinki: oba ramiona trzonu naprzeciw siebie, pętla z prawej strony
rysuj_spinke <- function(p, s) {
  z <- strsplit(p, "")[[1]]; n <- length(z)
  lewa <- z[s$lewy:(s$lewy + s$dlugosc - 1L)]
  prawa <- z[(s$prawy + s$dlugosc - 1L):s$prawy]        # od końca: staje naprzeciw lewego ramienia
  przed <- paste(z[seq_len(s$lewy - 1L)], collapse = "")
  po_idx <- seq_len(n)[seq_len(n) > s$prawy + s$dlugosc - 1L]
  po <- paste(z[po_idx], collapse = "")
  petla <- paste(z[(s$lewy + s$dlugosc):(s$prawy - 1L)], collapse = "")
  szer <- max(nchar(przed), nchar(po))
  c(paste0("5'-", strrep(" ", szer - nchar(przed)), przed, paste(lewa, collapse = ""), "\\"),
    paste0("   ", strrep(" ", szer), strrep("|", s$dlugosc), " ", petla),
    paste0("3'-", strrep(" ", szer - nchar(po)), rev_txt(po), paste(prawa, collapse = ""), "/"))
}

rev_txt <- function(x) paste(rev(strsplit(x, "")[[1]]), collapse = "")

# --- Eksport CSV ------------------------------------------------------------------------
# Nagłówki zrozumiałe dla człowieka zamiast wewnętrznych nazw kolumn, i format, który otwiera
# się w polskim Excelu: BOM (inaczej Excel czyta UTF-8 jako Windows-1250 i psuje ogonki),
# średnik jako separator i przecinek dziesiętny. W wersji angielskiej zostaje przecinek i kropka.
CSV_KOLUMNY <- c(
  forward = "csv_forward", reverse = "csv_reverse", produkt_pz = "csv_produkt",
  tm_f = "csv_tm_f", tm_r = "csv_tm_r", gc_f = "csv_gc_f", gc_r = "csv_gc_r",
  ta = "csv_ta", start_f = "csv_start_f", koniec_r = "csv_koniec_r",
  kara = "csv_ocena", dimer_dg = "csv_dimer_dg", zlacza_miedzy = "csv_zlacza",
  n_w_produkcie = "csv_n_w_produkcie",
  uboczne = "csv_uboczne", gdzie = "csv_gdzie",
  ogon_f = "csv_ogon_f", ogon_r = "csv_ogon_r",
  forward_pelny = "csv_forward_pelny", reverse_pelny = "csv_reverse_pelny",
  produkt_calk = "csv_produkt_calk", tm_f_pelny = "csv_tm_f_pelny",
  tm_r_pelny = "csv_tm_r_pelny",
  izo_razem = "csv_izo_razem", izo_ile = "csv_izo_ile", izo_opis = "csv_izo_opis")

naglowki_csv <- function(d) {
  znane <- intersect(names(CSV_KOLUMNY), names(d))
  d <- d[, c(znane, setdiff(names(d), znane)), drop = FALSE]   # znane kolumny w ustalonej kolejności
  names(d)[seq_along(znane)] <- vapply(CSV_KOLUMNY[znane], tlumacz, "", USE.NAMES = FALSE)
  d
}

# format: "auto" idzie za językiem interfejsu, "pl" wymusza format pod polskiego Excela
# (średnik, przecinek dziesiętny, BOM), "std" przecinek i kropkę - czyli to, co czyta
# angielski Excel, R, Python i każde inne narzędzie.
zapisz_csv <- function(d, plik, naglowki = TRUE, format = "auto") {
  if (naglowki) d <- naglowki_csv(d)
  pl <- switch(format, pl = TRUE, std = FALSE, jezyk() == "pl")
  tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp), add = TRUE)
  utils::write.table(d, tmp, sep = if (pl) ";" else ",", dec = if (pl) "," else ".",
                     row.names = FALSE, qmethod = "double", fileEncoding = "UTF-8")
  tekst <- paste0(paste(readLines(tmp, warn = FALSE, encoding = "UTF-8"), collapse = "\r\n"), "\r\n")
  con <- file(plik, open = "wb")
  on.exit(close(con), add = TRUE)
  writeBin(c(if (pl) as.raw(c(0xEF, 0xBB, 0xBF)), charToRaw(enc2utf8(tekst))), con)
  invisible(plik)
}
