# Silnik do projektowania starterów PCR (tylko base R).

# Teksty w obu językach; moduł działa też uruchomiony samodzielnie w testach.
if (!exists("tlumacz")) source("R/teksty.R")

czysc_sekwencje <- function(x) {
  x <- x[!grepl("^\\s*>", x)]                        # usuń nagłówki FASTA
  s <- toupper(gsub("[^A-Za-z]", "", paste(x, collapse = "")))
  s <- chartr("U", "T", s)
  if (!nzchar(s)) stop(tlumacz("blad_pusta_sekwencja"))
  if (grepl("[^ACGTRYSWKMBDHVN]", s)) {
    zle <- sort(unique(strsplit(gsub("[ACGTRYSWKMBDHVN]", "", s), "")[[1]]))
    # Litery, które występują tylko w białkach - wtedy wiadomo, co się stało, i można
    # to powiedzieć wprost zamiast zostawiać "niedozwolone znaki" bez wskazówki.
    bialkowe <- c("E", "F", "I", "L", "P", "Q", "X", "Z")
    stop(if (all(zle %in% bialkowe))
      tlumacz("blad_bialko", paste(zle, collapse = ", "))
    else tlumacz("blad_znaki_sekwencji", paste(utils::head(zle, 8), collapse = ", ")))
  }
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
  if (sum(grepl("^>", linie)) > 1) stop(tlumacz("blad_jedna_sekwencja"))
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

# Stabilność końca 3' startera: suma energii swobodnej par sąsiednich zasad w ostatnich `ile` zasadach.
# Im bardziej ujemna, tym mocniej koniec 3' trzyma się matrycy — także w miejscach przypadkowych,
# więc zbyt stabilny koniec sprzyja niespecyficznemu przyłączaniu. Primer3 pilnuje tego samego.
# dG(37 °C) = dH - T*dS, dH w kcal/mol, dS w cal/(mol*K). Bez poprawek na końce i sole:
# interesuje nas porównanie starterów między sobą, a nie bezwzględna wartość.
dg_koniec3 <- function(primer, ile = 5) {
  n <- nchar(primer)
  if (n < 2) return(NA_real_)
  ogon <- substr(primer, max(1, n - ile + 1), n)
  z <- strsplit(ogon, "")[[1]]
  m <- length(z)
  if (m < 2) return(NA_real_)
  i <- match(paste0(z[-m], z[-1]), NN$para)
  if (anyNA(i)) return(NA_real_)
  sum(NN$dH[i] - 310.15 * NN$dS[i] / 1000)
}

gc_procent <- function(p) 100 * sum(strsplit(p, "")[[1]] %in% c("G", "C")) / nchar(p)

# Temperatura przyłączania do pokazania użytkownikowi.
#
# Mieszka tu, a nie w R/pcr.R, bo wywodzi się wprost z Tm i potrzebuje jej dodaj_ogony()
# z R/narzedzia.R, które ładuje się przed R/pcr.R.
#
# Dla Taq reguła kciuka to "niższe Tm − 5 °C". Dla polimeraz korygujących NEB podaje
# "Tm + 3 °C", ale wobec SWOJEGO kalkulatora Tm, a nie naszego — a to inny model, więc
# przeniesienie tej reguły jako jednej liczby byłoby zgadywaniem. Podajemy wtedy zakres
# między jedną a drugą regułą. To nie jest unik: dla polimerazy korygującej i tak robi się
# gradient, a to jest dokładnie ten zakres, który warto przejechać.
# Powyżej temperatury wydłużania przyłączanie traci sens, więc obie granice ograniczamy
# do 72 °C. Bez tego para o Tm 85 °C dostawała Ta 80 °C, a zakres wychodził odwrócony
# ("80,0-63,0"), bo górną granicę ograniczaliśmy, a dolnej nie.
TA_MAKS <- 72
# Poniżej tej temperatury przyłączanie przestaje mieć sens: startery siadają wszędzie.
# Para z bardzo niskim Tm dawała Ta rzędu -4 °C, czyli liczbę bez znaczenia fizycznego.
TA_MIN <- 30

ta_dolne <- function(tm_f, tm_r) round(pmin(pmin(tm_f, tm_r) - 5, TA_MAKS), 1)
ta_gorne <- function(tm_f, tm_r) round(pmin(pmin(tm_f, tm_r) + 3, TA_MAKS), 1)

ta_tekst <- function(tm_f, tm_r, polimeraza = "taq") {
  dol <- ta_dolne(tm_f, tm_r)
  # Przy tak niskim Tm żadna Ta nie uratuje reakcji, więc nie podajemy liczby, która
  # wyglądałaby na wskazówkę. Werdykt startera i tak mówi, co jest nie tak.
  if (any(!is.na(dol) & dol < TA_MIN)) return(ifelse(is.na(dol) | dol >= TA_MIN,
    sprintf("%.1f", dol), "\u2014"))
  if (identical(polimeraza, "taq")) return(sprintf("%.1f", dol))
  gora <- ta_gorne(tm_f, tm_r)
  # Przy bardzo wysokim Tm obie granice siadają na 72 °C i zakres przestaje być zakresem
  ifelse(is.na(dol) | is.na(gora) | dol >= gora, sprintf("%.1f", dol),
         sprintf("%.1f\u2013%.1f", dol, gora))
}


# Dimery i spinki ocenia moduł R/termodynamika.R, licząc dG°(37 °C) metodą nearest-neighbor.
# Stały tu wcześniej dwie funkcje liczące długość ciągu komplementarnych zasad
# (max_komplementarnosc i ma_hairpin). Zostały usunięte, a nie zakomentowane: dwa kryteria
# oceny w jednym repozytorium to proszenie się o to, żeby ktoś sięgnął po nieaktualne.

domyslne <- function() list(
  produkt = c(70, 1000), ile = 10,
  tm_min = 57, tm_opt = 60, tm_max = 63, tm_roznica = 3,
  dl_min = 18, dl_opt = 20, dl_max = 25,
  gc_min = 40, gc_max = 60,
  zakres_f = NULL, zakres_r = NULL,      # c(od, do) na nici plus
  wlasny_f = NULL, wlasny_r = NULL,      # własne startery 5'->3'
  preferuj_3 = FALSE,
  na = 50, mg = 1.5, dntp = 0.6, oligo = 50,  # warunki reakcji: mM, mM, mM, nM
  # Progi struktur drugorzędowych, dG°(37 °C) w kcal/mol. Startera lub pary poniżej progu
  # nie bierzemy. -9 dla dimerów podaje IDT jako granicę, od której dimer bywa kłopotliwy;
  # dla dimerów obejmujących koniec 3' trzymamy ostrzejszy próg, bo tylko te polimeraza
  # wydłuża i zamienia w produkt uboczny. Próg spinki jest nasz roboczy.
  dg_dimer_max = -9, dg_dimer3_max = -5, dg_spinka_max = -3,
  # Gdy znamy granice eksonów, para bez granicy w produkcie powieli także DNA genomowe.
  # Przy równej reszcie jest więc gorsza. Kara jest mała celowo: ma rozstrzygać remisy
  # (a te zdarzają się często, bo oceny wielu par wychodzą identyczne), a nie wywracać
  # ranking do góry nogami, bo przy klonowaniu z plazmidu granice nie mają znaczenia.
  kara_bez_zlacza = 0.3,
  # Waga struktur drugorzędowych w ocenie pary. Same progi tylko odrzucają, a wśród par,
  # które przeszły, bywa duża różnica: dimer tuż przy progu jest realnie gorszy niż jego brak.
  # Bez tego członu oceny wielu par wychodziły identyczne (dla GAPDH prawie wszystkie 0,1-0,2)
  # i ranking nie różnicował. Liczby dG mamy już policzone przy odrzucaniu, więc to nic nie kosztuje.
  waga_struktur = 1,
  # v0.5: granice eksonów = pozycje ostatniej zasady każdego eksonu (oprócz ostatniego)
  zlacza = NULL, exon_tryb = "brak",           # "brak", "miedzy" (granica między starterami), "na_zlaczu" (starter obejmuje granicę)
  zl_min5 = 7, zl_min3 = 4,                    # ile zasad startera po stronie 5' i 3' granicy (jak w Primer-BLAST)
  izoformy = NULL, izo_tryb = "brak"           # nazwany wektor sekwencji izoform; "wszystkie" = para musi dawać produkt w każdej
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
    if (poz[1] == -1) stop(tlumacz("blad_wlasny_nie_pasuje", strona))
    d <- ocen_startery(rep(w, length(poz)), as.integer(poz), as.integer(poz) + nchar(w) - 1L, p)
    d$kara <- kara(d, p)
    return(d)
  }

  od <- if (is.null(zakres)) 1 else max(1, zakres[1])
  do <- if (is.null(zakres)) n else min(n, zakres[2])
  s <- unlist(lapply(p$dl_min:p$dl_max, function(L) if (do - L + 1 >= od) od:(do - L + 1)))
  k <- unlist(lapply(p$dl_min:p$dl_max, function(L) if (do - L + 1 >= od) (od:(do - L + 1)) + L - 1))
  if (!length(s)) stop(tlumacz("blad_zakres_za_krotki", strona))
  seqs <- substring(szablon, s, k)
  if (strona == "R") seqs <- revcomp(seqs)

  # Najpierw tanie filtry (GC, powtórzenia, koniec 3'), potem droższe (Tm).
  # Po drodze liczymy, ilu kandydatów odpada na którym warunku — to później tłumaczy brak wyników.
  gc <- 100 * (nchar(seqs) - nchar(gsub("[GC]", "", seqs))) / nchar(seqs)
  ost5 <- substring(seqs, nchar(seqs) - 4)
  f_gc <- gc >= p$gc_min & gc <= p$gc_max
  f_powt <- !grepl("A{5}|C{5}|G{5}|T{5}", seqs)
  f_koniec <- nchar(gsub("[^GC]", "", ost5)) <= 3
  etapy <- c(wszystkie = length(seqs), po_gc = sum(f_gc), po_powtorzeniach = sum(f_gc & f_powt),
             po_koncu_3 = sum(f_gc & f_powt & f_koniec))
  ok <- f_gc & f_powt & f_koniec
  d <- ocen_startery(seqs[ok], s[ok], k[ok], p)
  if (nrow(d)) {
    d <- d[d$tm >= p$tm_min & d$tm <= p$tm_max, ]
    if (nrow(d)) d$kara <- kara(d, p)
  }
  attr(d, "etapy") <- c(etapy, po_tm = nrow(d))
  d
}

# Czy starter sam w sobie przejdzie: spinka i dimer z samym sobą muszą być na tyle niestabilne,
# żeby w temperaturze reakcji się nie trzymały. Do wersji 1.0 liczyliśmy tu długość ciągu
# komplementarnych zasad, co stawiało znak równości między GGGG a AAAA; teraz liczy się energia.
starter_ok <- function(s, p = domyslne()) {
  dg_spinka(s, na = p$na, mg = p$mg, dntp = p$dntp) > p$dg_spinka_max &&
    dg_dimer(s, s, FALSE, p$na, p$mg, p$dntp) > p$dg_dimer_max &&
    dg_dimer(s, s, TRUE, p$na, p$mg, p$dntp) > p$dg_dimer3_max
}

# Najdłuższa seria tej samej zasady (AAAA -> 4)
najdluzsza_seria <- function(s) max(rle(strsplit(s, "")[[1]])$lengths)

# Najdłuższe powtórzenie dwunukleotydu, w liczbie powtórzeń (ATATAT -> 3)
powtorzenie_dinukleotydowe <- function(s) {
  z <- strsplit(s, "")[[1]]; n <- length(z)
  if (n < 4L) return(0L)
  naj <- 0L
  for (i in seq_len(n - 3L)) {
    if (z[i] == z[i + 1L]) next                 # to byłaby seria, nie powtórzenie
    k <- 1L
    while (i + 2L * k + 1L <= n && z[i + 2L * k] == z[i] && z[i + 2L * k + 1L] == z[i + 1L])
      k <- k + 1L
    if (k > naj) naj <- k
  }
  if (naj < 2L) 0L else as.integer(naj)   # jedno wystąpienie to jeszcze nie powtórzenie
}

# Ile G i C w ostatnich `ile` zasadach od końca 3' (klamra GC; za dużo sprzyja niespecyficzności)
gc_koniec3 <- function(s, ile = 5) {
  ogon <- substr(s, max(1, nchar(s) - ile + 1), nchar(s))
  nchar(gsub("[^GC]", "", ogon))
}

# --- v0.5: granice eksonów i izoformy ---------------------------------------------

# Czy w przedziale [od, do] leży jakaś granica eksonów? (Z posortowane; od i do to wektory tej samej długości)
# Granica z oznacza miejsce między zasadą z a z+1.
zlacze_w <- function(Z, od, do) {
  if (!length(Z)) return(rep(FALSE, length(od)))
  k <- Z[findInterval(od - 1L, Z) + 1L]       # najmniejsza granica >= od (NA, gdy takiej nie ma)
  !is.na(k) & k <= do
}

# Rozmiar produktu pary w każdej izoformie (dokładne dopasowanie obu starterów, R musi leżeć za F).
# NA oznacza brak produktu w tej izoformie.
produkty_w_izoformach <- function(forward, reverse, izoformy, max_produkt = 5000) {
  cel_r <- revcomp(reverse)
  wynik <- vapply(izoformy, function(s) {
    a <- as.integer(gregexpr(forward, s, fixed = TRUE)[[1]])
    b <- as.integer(gregexpr(cel_r, s, fixed = TRUE)[[1]])
    if (a[1] == -1L || b[1] == -1L) return(NA_integer_)
    dl <- outer(a, b, function(x, y) y + nchar(reverse) - x)
    ok <- outer(a, b, function(x, y) y >= x + nchar(forward)) & dl <= max_produkt
    if (any(ok)) as.integer(min(dl[ok])) else NA_integer_
  }, 0L, USE.NAMES = FALSE)
  setNames(wynik, names(izoformy))
}

# Dokleja do tabeli par: w ilu izoformach para daje produkt oraz rozmiary produktów
dodaj_izoformy <- function(w, izoformy) {
  pr <- lapply(seq_len(nrow(w)), function(i) produkty_w_izoformach(w$forward[i], w$reverse[i], izoformy))
  w$izo_razem <- length(izoformy)
  w$izo_ile <- vapply(pr, function(v) sum(!is.na(v)), 0L)
  # Izoformy bez produktu idą na początek: to jest ta informacja, dla której się tu patrzy.
  # Teksty ze słownika, bo wcześniej "brak produktu" i "pz" były wpisane wprost i zostawały
  # po polsku także w wersji angielskiej.
  w$izo_opis <- vapply(pr, function(v) {
    k <- order(!is.na(v), names(v))
    opis <- vapply(k, function(i)
      if (is.na(v[i])) tlumacz("ui_izo_bez_produktu") else tlumacz("ui_jedn_pz", v[i]), "")
    paste(sprintf("%s: %s", names(v)[k], opis), collapse = "; ")
  }, "")
  w
}

przygotuj_izoformy <- function(izoformy) {
  if (is.null(izoformy)) return(NULL)
  if (is.null(names(izoformy))) names(izoformy) <- paste0("izoforma", seq_along(izoformy))
  setNames(vapply(izoformy, czysc_sekwencje, "", USE.NAMES = FALSE), names(izoformy))
}

zaprojektuj_startery <- function(wejscie, ...) {
  p <- modifyList(domyslne(), list(...), keep.null = TRUE)
  zle <- setdiff(names(p), names(domyslne()))
  if (length(zle)) stop(tlumacz("blad_nieznany_parametr", paste(zle, collapse = ", ")))
  szablon <- wczytaj_sekwencje(wejscie)

  # Odwrócone zakresy trzeba złapać wprost. Bez tego dl_min = 30 i dl_max = 15 nie dawały
  # błędu, tylko po cichu inny wynik: w R zapis 30:15 liczy w dół, więc silnik projektował
  # startery dowolnej długości od 15 do 30 i ignorował to, o co prosił użytkownik.
  for (z in list(c("dl_min", "dl_max", "zakr_dlugosc"), c("tm_min", "tm_max", "zakr_tm"),
                 c("gc_min", "gc_max", "zakr_gc")))
    if (p[[z[1]]] > p[[z[2]]]) stop(tlumacz("blad_zakres_odwrocony", tlumacz(z[3])))
  if (length(p$produkt) == 2 && p$produkt[1] > p$produkt[2])
    stop(tlumacz("blad_zakres_odwrocony", tlumacz("zakr_produkt")))

  if (!p$exon_tryb %in% c("brak", "miedzy", "na_zlaczu")) stop(tlumacz("blad_tryb_eksonow", p$exon_tryb))
  if (!p$izo_tryb %in% c("brak", "wszystkie")) stop(tlumacz("blad_tryb_izoform", p$izo_tryb))
  Z <- sort(unique(as.integer(p$zlacza)))
  if (any(Z < 1L | Z >= nchar(szablon))) stop(tlumacz("blad_granica_zakres", nchar(szablon) - 1L))
  if (p$exon_tryb != "brak" && !length(Z))
    stop(tlumacz("blad_brak_granic"))
  izo <- przygotuj_izoformy(p$izoformy)
  tryb_izo <- p$izo_tryb == "wszystkie"
  if (tryb_izo && length(izo) < 1) stop(tlumacz("blad_brak_izoform"))

  f <- kandydaci(szablon, "F", p)
  r <- kandydaci(szablon, "R", p)
  diag <- list(F = attr(f, "etapy"), R = attr(r, "etapy"),
               par_po_dlugosci = 0L, par_po_tm = 0L, par_po_eksonach = 0L,
               par_po_pojedynczych = 0L, par_po_izoformach = if (identical(p$izo_tryb, "wszystkie")) 0L else NA_integer_,
               par_po_strukturach = 0L, tryb_izo = identical(p$izo_tryb, "wszystkie"))
  pusto <- function(tekst) { message(tekst); d <- data.frame(); attr(d, "diagnostyka") <- diag; d }
  if (!nrow(f) || !nrow(r)) return(pusto(tlumacz("brak_pojedynczych",
    paste(c(if (!nrow(f)) tlumacz("slowo_forward"), if (!nrow(r)) tlumacz("slowo_reverse")), collapse = tlumacz("slowo_i")))))

  # Tryb "wszystkie izoformy": starter musi występować (dokładnie) w każdej izoformie.
  # Wynik sprawdzenia pamiętamy dla każdej sekwencji, bo te same startery wracają w wielu parach.
  cache_izo <- new.env()
  w_izo <- function(s, strona) {
    klucz <- paste0(strona, s)
    if (is.null(cache_izo[[klucz]])) {
      cel <- if (strona == "F") s else revcomp(s)
      cache_izo[[klucz]] <- all(vapply(izo, function(z) grepl(cel, z, fixed = TRUE), TRUE, USE.NAMES = FALSE))
    }
    cache_izo[[klucz]]
  }
  if (tryb_izo) {
    f <- f[vapply(f$seq, w_izo, TRUE, "F", USE.NAMES = FALSE), ]
    r <- r[vapply(r$seq, w_izo, TRUE, "R", USE.NAMES = FALSE), ]
    diag$F_w_izoformach <- nrow(f); diag$R_w_izoformach <- nrow(r)
    if (!nrow(f) || !nrow(r))
      return(pusto(tlumacz("brak_wspolnego_odcinka")))
  }

  # Wszystkie pary o poprawnej długości produktu i zbliżonych Tm
  r <- r[order(r$koniec), ]
  # Starter "na złączu": granica leży wewnątrz startera, z >= zl_min5 zasadami po stronie 5' i >= zl_min3 po stronie 3'
  f$zl <- zlacze_w(Z, f$start + p$zl_min5 - 1L, f$koniec - p$zl_min3)
  r$zl <- zlacze_w(Z, r$start + p$zl_min3 - 1L, r$koniec - p$zl_min5)
  licz <- new.env(); licz$dlugosc <- 0L; licz$tm <- 0L; licz$eksony <- 0L
  spelnia_eksony <- function(i, j) switch(p$exon_tryb,
    miedzy = zlacze_w(Z, rep(f$koniec[i], length(j)), r$start[j] - 1L),
    na_zlaczu = f$zl[i] | r$zl[j],
    rep(TRUE, length(j)))
  pary <- lapply(seq_len(nrow(f)), function(i) {
    a <- findInterval(f$start[i] + p$produkt[1] - 2, r$koniec) + 1
    b <- findInterval(f$start[i] + p$produkt[2] - 1, r$koniec)
    if (a > b) return(NULL)
    j <- a:b
    licz$dlugosc <- licz$dlugosc + length(j)
    j <- j[r$start[j] > f$koniec[i] & abs(r$tm[j] - f$tm[i]) <= p$tm_roznica]
    licz$tm <- licz$tm + length(j)
    if (!length(j)) return(NULL)
    j <- j[spelnia_eksony(i, j)]
    licz$eksony <- licz$eksony + length(j)
    if (!length(j)) return(NULL)
    wynik <- f$kara[i] + r$kara[j] + abs(r$tm[j] - f$tm[i])
    if (p$preferuj_3) wynik <- wynik + 5 * (nchar(szablon) - r$koniec[j]) / nchar(szablon)
    if (length(Z) && p$kara_bez_zlacza > 0)
      wynik <- wynik + p$kara_bez_zlacza *
        !zlacze_w(Z, rep(f$start[i], length(j)), r$koniec[j] - 1L)
    naj <- head(order(wynik), 50)
    cbind(i = i, j = j[naj], wynik = wynik[naj])
  })
  pary <- do.call(rbind, pary)
  diag$par_po_dlugosci <- licz$dlugosc; diag$par_po_tm <- licz$tm; diag$par_po_eksonach <- licz$eksony
  if (is.null(pary)) return(pusto(
    if (licz$dlugosc == 0) tlumacz("brak_dlugosc")
    else if (licz$tm == 0) tlumacz("brak_roznica_tm")
    else tlumacz("brak_eksony")))
  pary <- pary[order(pary[, "wynik"]), , drop = FALSE]

  # Od najlepszej pary: sprawdź struktury drugorzędowe i pomiń prawie identyczne pary
  cache <- new.env()
  # Pamiętamy nie samo "przechodzi / nie przechodzi", ale też energie - wchodzą potem do oceny.
  struktury <- function(s) {
    if (is.null(cache[[s]])) cache[[s]] <- list(
      spinka = dg_spinka(s, na = p$na, mg = p$mg, dntp = p$dntp),
      self = dg_dimer(s, s, FALSE, p$na, p$mg, p$dntp),
      self3 = dg_dimer(s, s, TRUE, p$na, p$mg, p$dntp))
    cache[[s]]
  }
  dobry <- function(s, wlasny) {
    if (!is.null(wlasny)) return(TRUE)
    z <- struktury(s)
    z$spinka > p$dg_spinka_max && z$self > p$dg_dimer_max && z$self3 > p$dg_dimer3_max
  }
  # Jak blisko progu odrzucenia jest najgorsza ze struktur: 0 gdy żadnej nie ma, 1 na progu.
  blisko_progu <- function(...) max(0, ..., na.rm = TRUE)
  wybrane <- list(); fs <- rs <- integer(0)
  for (w in seq_len(nrow(pary))) {
    x <- f[pary[w, "i"], ]; y <- r[pary[w, "j"], ]
    if (any(abs(fs - x$start) < 10 & abs(rs - y$koniec) < 10)) next
    if (!dobry(x$seq, p$wlasny_f) || !dobry(y$seq, p$wlasny_r)) next
    diag$par_po_pojedynczych <- diag$par_po_pojedynczych + 1L
    if (tryb_izo) {
      if (anyNA(produkty_w_izoformach(x$seq, y$seq, izo))) next   # musi dać produkt w każdej izoformie
      diag$par_po_izoformach <- diag$par_po_izoformach + 1L
    }
    dg3 <- dg_dimer(x$seq, y$seq, TRUE, p$na, p$mg, p$dntp)
    dgfr <- dg_dimer(x$seq, y$seq, FALSE, p$na, p$mg, p$dntp)
    if (dg3 <= p$dg_dimer3_max || dgfr <= p$dg_dimer_max) next
    sf <- struktury(x$seq); sr <- struktury(y$seq)
    kara_str <- p$waga_struktur * blisko_progu(
      dgfr / p$dg_dimer_max, dg3 / p$dg_dimer3_max,
      sf$self / p$dg_dimer_max, sr$self / p$dg_dimer_max,
      sf$self3 / p$dg_dimer3_max, sr$self3 / p$dg_dimer3_max,
      sf$spinka / p$dg_spinka_max, sr$spinka / p$dg_spinka_max)
    fs <- c(fs, x$start); rs <- c(rs, y$koniec)
    wybrane[[length(wybrane) + 1]] <- data.frame(
      forward = x$seq, reverse = y$seq,
      tm_f = round(x$tm, 1), tm_r = round(y$tm, 1),
      gc_f = round(x$gc, 1), gc_r = round(y$gc, 1),
      start_f = x$start, koniec_r = y$koniec,
      produkt_pz = y$koniec - x$start + 1,
      dimer_dg = round(min(dgfr, dg3, sf$self, sr$self, sf$spinka, sr$spinka), 2),
      kara = round(unname(pary[w, "wynik"]) + kara_str, 2))
    if (length(wybrane) >= p$ile) break
  }
  diag$par_po_strukturach <- length(wybrane)
  if (!length(wybrane)) return(pusto(
    if (tryb_izo && isTRUE(diag$par_po_izoformach == 0)) tlumacz("brak_izoformy")
    else tlumacz("brak_struktury")))
  w <- do.call(rbind, wybrane)
  # Ocena zyskała człon struktur dopiero tutaj (wcześniej nie znaliśmy energii), więc
  # porządkujemy na nowo - inaczej kolumna "Ocena" nie zgadzałaby się z kolejnością wierszy.
  w <- w[order(w$kara), , drop = FALSE]
  rownames(w) <- NULL
  # Litery N to zasady nieznane. Starter ich nie zawiera (filtr długości/GC je odrzuca),
  # ale produkt może przez taki blok przechodzić - a wtedy jego długość jest pewna, lecz
  # sekwencja w środku nie, więc i specyficzność jest niesprawdzalna na tym odcinku.
  if (grepl("N", szablon, fixed = TRUE)) {
    poz_n <- which(strsplit(szablon, "")[[1]] == "N")
    w$n_w_produkcie <- vapply(seq_len(nrow(w)),
      function(i) sum(poz_n >= w$start_f[i] & poz_n <= w$koniec_r[i]), 0L)
  }
  # Ile granic eksonów leży w produkcie. Zero znaczy, że para powieli także DNA genomowe.
  # Liczymy to w silniku, a nie w interfejsie, żeby panel wielu genów też mógł to pokazać.
  if (length(Z))
    w$zlacza_miedzy <- vapply(seq_len(nrow(w)),
      function(i) sum(Z >= w$start_f[i] & Z < w$koniec_r[i]), 0L)
  if (!is.null(izo)) w <- dodaj_izoformy(w, izo)
  attr(w, "diagnostyka") <- diag
  w
}

# Moduł termodynamiki korzysta z tablicy NN zdefiniowanej wyżej, więc ładujemy go dopiero tutaj.
if (!exists("dg_dimer", mode = "function")) source("R/termodynamika.R")
