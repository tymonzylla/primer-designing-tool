# Termodynamika struktur drugorzędowych: dimery starterów i spinki.
#
# Po co to jest. Do wersji 1.0 aplikacja oceniała dimery licząc najdłuższy ciąg
# komplementarnych zasad. To traktuje GGGG i AAAA jako to samo zagrożenie, a w rzeczywistości
# blok GGGG/CCCC jest o kilka kcal/mol stabilniejszy niż AAAA/TTTT i tylko on realnie psuje PCR.
# Tutaj liczymy energię swobodną Gibbsa dG°(37 °C) tej samej metodą nearest-neighbor, z której
# korzysta już tm_nn(): parametry SantaLucia 1998 / Allawi i SantaLucia 1997.
#
# Co jest modelowane: ciągłe helisy komplementarnych zasad w każdym możliwym ułożeniu dwóch
# oligonukleotydów, człony inicjacji helisy, poprawka na sól na entropii, pojedyncze
# niedopasowania wewnętrzne i niesparowane zasady na końcach helisy (człony uśrednione),
# pętle spinek (tablica inicjacji pętli, SantaLucia i Hicks 2004).
#
# Czego NIE ma: pełnych tablic niedopasowań (Allawi i SantaLucia 1997-1998, Peyret 1999),
# wybrzuszeń (bulge), pętli wewnętrznych dłuższych niż kilka zasad i stakingu koaksjalnego.
# Zamiast nich wchodzą stałe człony skalibrowane na silniku termodynamicznym Primer3
# (tests/test_termo_struktury.R mierzy, ile na tym tracimy).

if (!exists("NN")) source("R/primer_design.R")

# dG°37 pojedynczego kroku nearest-neighbor, wyliczone z tych samych dH i dS co Tm.
NN_DG <- setNames(NN$dH - 310.15 * NN$dS / 1000, NN$para)

# Człony inicjacji helisy (SantaLucia 1998, parametry ujednolicone)
TERMO <- list(
  init_gc_dH = 0.1,  init_gc_dS = -2.8,
  init_at_dH = 2.3,  init_at_dS = 4.1,
  # Stałe uśrednione (kcal/mol). Patrz nagłówek: zastępują tablice, których nie mamy.
  petla_p0 = 1.00, petla_p1 = 1.30,  # kara za lukę miedzy helisami: p0 + p1*ln(dlugosc luki)
  niedop_koncowe = -1.10,       # koniec helisy, gdzie obie nici maja dalej zasady
  koniec_zwisajacy = -0.45,     # koniec helisy, gdzie tylko jedna nic ma dalej zasady
  petla_koncowe_niedop = -2.5   # staking pierwszej i ostatniej zasady pętli (pętle >= 4 nt)
)

# Inicjacja pętli spinki, dG°37 w kcal/mol (SantaLucia i Hicks 2004, DNA).
# Dla długości spoza tablicy: ekstrapolacja logarytmiczna, jak w modelu źródłowym.
PETLA_DG <- c(`3` = 3.5, `4` = 3.5, `5` = 3.3, `6` = 4.0, `7` = 4.2, `8` = 4.3,
              `9` = 4.5, `10` = 4.6, `12` = 5.0, `14` = 5.1, `16` = 5.3,
              `18` = 5.5, `20` = 5.7, `25` = 6.1, `30` = 6.3)

petla_dg <- function(n) {
  if (n < 3) return(Inf)                       # pętla krótsza niż 3 nt się nie domyka
  dost <- as.integer(names(PETLA_DG))
  if (n %in% dost) return(unname(PETLA_DG[as.character(n)]))
  if (n > max(dost)) return(unname(PETLA_DG[as.character(max(dost))]) +
                              2.44 * 1.987 * 310.15 / 1000 * log(n / max(dost)))
  i <- findInterval(n, dost)                   # interpolacja liniowa wewnątrz tablicy
  x1 <- dost[i]; x2 <- dost[i + 1]
  unname(PETLA_DG[as.character(x1)] + (PETLA_DG[as.character(x2)] - PETLA_DG[as.character(x1)]) *
           (n - x1) / (x2 - x1))
}

stezenie_soli <- function(na = 50, mg = 1.5, dntp = 0.6)
  (na + 120 * sqrt(max(mg - dntp, 0))) / 1000

# dG z sum dH (kcal/mol) i dS (cal/mol/K) + poprawka na sól dla helisy o n parach zasad
.dg_z_termo <- function(dH, dS, n_par, sole) {
  if (n_par > 1) dS <- dS + 0.368 * (n_par - 1) * log(sole)
  dH - 310.15 * dS / 1000
}

.init_dH <- function(z) ifelse(z %in% c("G", "C"), TERMO$init_gc_dH, TERMO$init_at_dH)
.init_dS <- function(z) ifelse(z %in% c("G", "C"), TERMO$init_gc_dS, TERMO$init_at_dS)

# Wielkie litery i T zamiast U. Interfejs podaje już sekwencje oczyszczone, ale te funkcje
# są publiczne i README pokazuje wywoływanie ich wprost z konsoli R — a wtedy "acgt" cicho
# dawało dG = 0 (żadna para nie pasowała), czyli odpowiedź wyglądającą jak "brak struktury".
.znormalizuj <- function(s) chartr("U", "T", toupper(s))

.pary_komplementarne <- function(x, y)
  (x == "A" & y == "T") | (x == "T" & y == "A") | (x == "G" & y == "C") | (x == "C" & y == "G")

# Energia jednego ułożenia (rejestru) dwóch starterów.
# x: a zapisany 5'->3'. y: b zapisany 3'->5'. par: wektor logiczny po pozycjach x.
# Zwraca dG w kcal/mol (0, gdy nie ma helisy >= 2 pz).
# Kara za luke miedzy dwiema helisami tej samej struktury (petla wewnetrzna, g niesparowanych
# pozycji). Rosnie wolniej niz liniowo, jak tablice petli wewnetrznych: dwie oddzielne luki
# po jednej zasadzie koszt uja wiecej niz jedna luka dwuzasadowa.
.kara_petli <- function(g) TERMO$petla_p0 + TERMO$petla_p1 * log(g)

# Koniec helisy: obie nici maja dalej zasady (niedopasowanie koncowe, stabilizuje mocno),
# jedna ma (koniec zwisajacy, stabilizuje slabo), zadna nie ma (koniec tepy, zero).
.koniec_dg <- function(ma_x, ma_y)
  if (ma_x && ma_y) TERMO$niedop_koncowe else if (ma_x || ma_y) TERMO$koniec_zwisajacy else 0

# Energia jednego ulozenia (rejestru) dwoch starterow.
# x: a zapisany 5'->3'. y: b zapisany 3'->5'. par: wektor logiczny po pozycjach x.
# Dupleks moze sie zawiazac na dowolnym ciagu sasiednich helis, nie musi obejmowac wszystkich
# w rejestrze - sprawdzamy wiec kazdy taki ciag i bierzemy najstabilniejszy.
# wymagane: pozycje w x, z ktorych co najmniej jedna musi byc sparowana i objeta struktura
# (sluzy do wariantu "koniec 3' musi byc w dupleksie"). NULL = bez warunku.
# Zwraca dG w kcal/mol (0, gdy nie ma helisy >= 2 pz).
.dg_rejestru <- function(x, y, par, i_od, i_do, d, sole, wymagane = NULL) {
  idx <- i_od:i_do
  p <- par[idx]
  if (sum(p) < 2L) return(0)
  r <- rle(p)
  kon <- cumsum(r$lengths); poc <- kon - r$lengths + 1L
  h <- which(r$values & r$lengths >= 2L)
  if (!length(h)) return(0)
  h_od <- idx[poc[h]]; h_do <- idx[kon[h]]
  nh <- length(h)

  st_dH <- st_dS <- numeric(nh); npar <- integer(nh)
  for (k in seq_len(nh)) {
    poz <- h_od[k]:h_do[k]
    m <- match(paste0(x[poz[-length(poz)]], x[poz[-1]]), NN$para)
    st_dH[k] <- sum(NN$dH[m]); st_dS[k] <- sum(NN$dS[m]); npar[k] <- length(poz)
  }
  nx <- length(x); ny <- length(y)
  najl <- 0
  for (a in seq_len(nh)) for (b in a:nh) {
    z_od <- h_od[a]; z_do <- h_do[b]
    if (!is.null(wymagane) &&
        !any(wymagane >= z_od & wymagane <= z_do & par[pmin(pmax(wymagane, 1L), nx)])) next
    dH <- sum(st_dH[a:b]) + .init_dH(x[z_od]) + .init_dH(x[z_do])
    dS <- sum(st_dS[a:b]) + .init_dS(x[z_od]) + .init_dS(x[z_do])
    dg <- .dg_z_termo(dH, dS, sum(npar[a:b]), sole)
    if (b > a) for (k in (a + 1L):b) dg <- dg + .kara_petli(h_od[k] - h_do[k - 1L] - 1L)
    dg <- dg + .koniec_dg(z_od > 1L, (z_od - d) > 1L) +
               .koniec_dg(z_do < nx, (z_do - d) < ny)
    if (dg < najl) najl <- dg
  }
  najl
}

# Najbardziej stabilny dimer dwóch starterów. dG°37 w kcal/mol; 0 = brak stabilnej struktury.
# tylko_koniec3 = TRUE: liczą się tylko ułożenia, w których sparowana jest ostatnia zasada
# (koniec 3') któregoś startera - takie dimery polimeraza wydłuża i to one niszczą reakcję.
# Najstabilniejsze ułożenie wraz z jego geometrią: przesunięcie, długość najdłuższego ciągu
# par i liczba par. Potrzebne rysunkom, żeby pokazywały TĘ strukturę, którą wyceniliśmy.
# Bez tego rysunek wybierał ułożenie z najdłuższym ciągiem zasad, a liczba obok pochodziła
# z ułożenia o najniższej energii - i w czterech przypadkach na dziesięć były to inne układy.
najstabilniejszy_rejestr <- function(a, b, tylko_koniec3 = FALSE,
                                     na = 50, mg = 1.5, dntp = 0.6) {
  a <- .znormalizuj(a); b <- .znormalizuj(b)
  x <- strsplit(a, "")[[1]]
  y <- rev(strsplit(b, "")[[1]])
  nx <- length(x); ny <- length(y)
  sole <- stezenie_soli(na, mg, dntp)
  najl <- list(dg = 0, przesuniecie = 0L, ciag = 0L, pary = 0L)
  for (d in (-(ny - 1)):(nx - 1)) {
    i_od <- max(1L, 1L + d); i_do <- min(nx, ny + d)
    if (i_do - i_od + 1L < 2L) next
    idx <- i_od:i_do
    par <- rep(FALSE, nx)
    par[idx] <- .pary_komplementarne(x[idx], y[idx - d])
    if (sum(par) < 2) next
    wym <- if (tylko_koniec3) c(nx, 1L + d) else NULL
    g <- .dg_rejestru(x, y, par, i_od, i_do, d, sole, wym)
    if (g < najl$dg) {
      r <- rle(par[idx])
      najl <- list(dg = g, przesuniecie = d,
                   ciag = if (any(r$values)) max(r$lengths[r$values]) else 0L,
                   pary = sum(par))
    }
  }
  najl$ciag <- as.integer(najl$ciag); najl$pary <- as.integer(najl$pary)
  najl
}

dg_dimer <- function(a, b, tylko_koniec3 = FALSE, na = 50, mg = 1.5, dntp = 0.6) {
  a <- .znormalizuj(a); b <- .znormalizuj(b)
  x <- strsplit(a, "")[[1]]
  y <- rev(strsplit(b, "")[[1]])
  nx <- length(x); ny <- length(y)
  sole <- stezenie_soli(na, mg, dntp)
  najl <- 0
  for (d in (-(ny - 1)):(nx - 1)) {
    i_od <- max(1L, 1L + d); i_do <- min(nx, ny + d)
    if (i_do - i_od + 1L < 2L) next
    idx <- i_od:i_do
    par <- rep(FALSE, nx)
    par[idx] <- .pary_komplementarne(x[idx], y[idx - d])
    if (sum(par) < 2) next
    wym <- if (tylko_koniec3) c(nx, 1L + d) else NULL
    g <- .dg_rejestru(x, y, par, i_od, i_do, d, sole, wym)
    if (g < najl) najl <- g
  }
  najl
}

# Najbardziej stabilna spinka startera. dG°37 w kcal/mol; 0 = brak spinki.
# Najstabilniejsza spinka wraz z jej geometrią, w formacie, jakiego oczekuje rysunek.
# NULL, gdy żadnej nie ma. Do wersji 1.0 rysunek szukał najdłuższego trzonu (min. 4 pz),
# a ocena najniższej energii - więc rysunek i liczba mogły mówić o dwóch różnych spinkach.
najstabilniejsza_spinka <- function(s, min_trzon = 2, min_petla = 3,
                                    na = 50, mg = 1.5, dntp = 0.6) {
  g <- dg_spinka(s, min_trzon, min_petla, na, mg, dntp, geometria = TRUE)
  if (is.null(g) || g$dg >= 0) NULL else g
}

dg_spinka <- function(s, min_trzon = 2, min_petla = 3, na = 50, mg = 1.5, dntp = 0.6,
                      geometria = FALSE) {
  z <- strsplit(.znormalizuj(s), "")[[1]]; n <- length(z)
  sole <- stezenie_soli(na, mg, dntp)
  najl <- 0; najl_g <- NULL
  if (n < 2 * min_trzon + min_petla) return(if (geometria) NULL else 0)
  for (i in 1:(n - min_petla - 1L)) {
    for (j in (i + min_petla + 1L):n) {
      if (!.pary_komplementarne(z[i], z[j])) next
      L <- 0L
      while (i + L <= n && j - L >= 1 && .pary_komplementarne(z[i + L], z[j - L]) &&
             (j - L) - (i + L) - 1L >= min_petla) L <- L + 1L
      if (L < min_trzon) next
      kroki <- paste0(z[i:(i + L - 2L)], z[(i + 1L):(i + L - 1L)])
      m <- match(kroki, NN$para)
      dH <- sum(NN$dH[m]) + .init_dH(z[i])
      dS <- sum(NN$dS[m]) + .init_dS(z[i])
      dg <- .dg_z_termo(dH, dS, L, sole)
      petla <- (j - L) - (i + L) + 1L
      dg <- dg + petla_dg(petla) +
        if (petla >= 4) TERMO$petla_koncowe_niedop else .init_dH(z[i + L - 1L]) -
          310.15 * .init_dS(z[i + L - 1L]) / 1000
      if (dg < najl) {
        najl <- dg
        najl_g <- list(dg = dg, dlugosc = L, lewy = i, prawy = j - L + 1L, petla = petla)
      }
    }
  }
  if (geometria) najl_g else najl
}
