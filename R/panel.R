# Panel wielu genów (v1.0). Projektuje po jednej parze na gen tak, żeby cały zestaw dał się
# puścić w jednym programie: wspólna temperatura przyłączania, startery nieprzyłączające się
# do transkryptów pozostałych genów z listy i w miarę możliwości niesklejające się ze sobą.
# To jest sens całej zakładki — pojedyncza para zaprojektowana osobno może być świetna,
# a mimo to nie pasować do reszty płytki. Żadne narzędzie online tego nie robi, bo wszystkie
# patrzą na jedną parę naraz i nie wiedzą, co jeszcze leży w tej samej próbce.
# Tylko base R; wymaga wcześniej wczytanego R/primer_design.R i R/specificity.R.

if (!exists("tlumacz")) source("R/teksty.R")

PANEL_MAKS_GENOW <- 10L
# Najmniejsza różnica długości produktów w multipleksie: dolna granica w pz...
PANEL_MIN_ROZNICA_PZ <- 40L
# ...oraz udział długości dłuższego produktu. Żel rozdziela w skali logarytmicznej, więc sama
# liczba pz nie wystarcza: 120 i 160 pz rozejdą się ładnie, a 2000 i 2040 pz nigdy.
PANEL_MIN_ROZNICA_UDZIAL <- 0.15

# Czy dwa prążki da się rozdzielić na żelu agarozowym
rozroznialne <- function(a, b, min_pz = PANEL_MIN_ROZNICA_PZ, udzial = PANEL_MIN_ROZNICA_UDZIAL)
  abs(a - b) >= pmax(min_pz, udzial * pmax(a, b))

# Lista genów z pola tekstowego: po jednym w wierszu albo po przecinku
parsuj_liste_genow <- function(x) {
  czesci <- trimws(strsplit(paste(x, collapse = "\n"), "[,;\n\r\t]+")[[1]])
  czesci <- czesci[nzchar(czesci)]
  unique(czesci)
}

# Ta pary liczymy tą samą regułą co w dodaj_ogony, żeby obie zakładki podawały tę samą liczbę
ta_pary <- function(tm_f, tm_r) round(pmin(tm_f, tm_r) - 5, 1)

# Energia najstabilniejszego dimeru dwóch starterów i to samo z wymogiem, by dimer obejmował
# koniec 3'. Progi są te same co dla pary F+R w silniku (patrz domyslne()).
sklejenie <- function(a, b, p = domyslne()) list(
  dg = dg_dimer(a, b, FALSE, p$na, p$mg, p$dntp),
  dg3 = dg_dimer(a, b, TRUE, p$na, p$mg, p$dntp))

zle_sklejenie <- function(s, p = domyslne()) s$dg <= p$dg_dimer_max || s$dg3 <= p$dg_dimer3_max

# Liczenie sklejeń jest drogie, a te same startery wracają wielokrotnie, więc pamiętamy wyniki.
pamiec_sklejen <- function() {
  e <- new.env(parent = emptyenv())
  function(a, b) {
    klucz <- if (a <= b) paste0(a, "|", b) else paste0(b, "|", a)
    if (is.null(e[[klucz]])) e[[klucz]] <- sklejenie(a, b)
    e[[klucz]]
  }
}

# Wszystkie sklejenia między starterami różnych genów, od najgorszego.
# Sklejenia wewnątrz jednej pary (F z własnym R) pomijamy: tym zajmuje się już silnik.
kolizje_panelu <- function(wybrane, licz = pamiec_sklejen()) {
  n <- nrow(wybrane)
  pusta <- data.frame(gen_a = character(0), starter_a = character(0), gen_b = character(0),
                      starter_b = character(0), dg = numeric(0), dg3 = numeric(0),
                      stringsAsFactors = FALSE)
  if (n < 2) return(pusta)
  gen <- rep(wybrane$gen, each = 2)
  rola <- rep(c("F", "R"), times = n)
  seqs <- as.vector(rbind(wybrane$forward, wybrane$reverse))
  w <- list()
  for (i in seq_len(length(seqs) - 1L)) for (j in (i + 1L):length(seqs)) {
    if (gen[i] == gen[j]) next
    s <- licz(seqs[i], seqs[j])
    if (!zle_sklejenie(s)) next
    w[[length(w) + 1L]] <- data.frame(gen_a = gen[i], starter_a = rola[i],
                                      gen_b = gen[j], starter_b = rola[j],
                                      dg = s$dg, dg3 = s$dg3, stringsAsFactors = FALSE)
  }
  if (!length(w)) return(pusta)
  d <- do.call(rbind, w)
  d[order(d$dg3, d$dg), , drop = FALSE]        # najbardziej ujemne, czyli najgorsze, na górze
}

# Czy para jednego genu daje produkt na transkrypcie innego genu z panelu.
# To nie jest teoria: w jednej probówce z cDNA leżą wszystkie te transkrypty naraz, a starter
# nie wie, do którego genu "należy". Sprawdzamy od razu, bo te sekwencje i tak już pobraliśmy.
# sekwencje: nazwany wektor gen -> sekwencja transkryptu.
krzyzowe_produkty <- function(wybrane, sekwencje) {
  pusta <- data.frame(gen = character(0), cel = character(0), startery = character(0),
                      produkt_pz = integer(0), stringsAsFactors = FALSE)
  if (is.null(wybrane) || nrow(wybrane) < 2 || length(sekwencje) < 2) return(pusta)
  w <- list()
  for (i in seq_len(nrow(wybrane))) {
    inne <- sekwencje[names(sekwencje) != wybrane$gen[i]]
    if (!length(inne)) next
    # pusty "zamierzony": na cudzym transkrypcie każdy produkt jest niechciany
    u <- produkty_uboczne(wybrane$forward[i], wybrane$reverse[i], "", inne)
    if (is.null(u) || !nrow(u)) next
    w[[length(w) + 1L]] <- data.frame(gen = wybrane$gen[i], cel = u$sekwencja,
                                      startery = u$startery, produkt_pz = u$produkt_pz,
                                      stringsAsFactors = FALSE)
  }
  if (!length(w)) return(pusta)
  d <- unique(do.call(rbind, w))
  d[order(d$produkt_pz), , drop = FALSE]
}

# Wybiera po jednej parze na gen: najpierw wspólną Ta, potem pary, które się ze sobą nie sklejają.
#
# geny: lista rekordów list(gen =, transkrypt =, pary = data.frame(forward, reverse, tm_f, tm_r,
#       produkt_pz, kara, [zlacza_miedzy])).
# rozrzut: maksymalna dopuszczalna różnica Ta w całym panelu (°C).
# multipleks: wszystkie pary trafiają do JEDNEJ probówki. Wtedy to, co przy jednej parze na
#   studzienkę jest tylko preferencją, staje się warunkiem: startery naprawdę się spotykają,
#   a produkty muszą dać się rozróżnić na żelu. Gen, którego nie da się pogodzić z resztą,
#   wypada z probówki — lepiej puścić go osobno niż zepsuć całą reakcję.
# min_roznica: o tyle pz muszą różnić się długości produktów w multipleksie.
zbuduj_panel <- function(geny, rozrzut = 2, multipleks = FALSE,
                         min_roznica = PANEL_MIN_ROZNICA_PZ) {
  if (!length(geny)) stop(tlumacz("panel_blad_brak_genow"))
  if (!is.numeric(rozrzut) || is.na(rozrzut) || rozrzut < 0) stop(tlumacz("panel_blad_rozrzut"))
  tol <- rozrzut / 2
  for (i in seq_along(geny)) geny[[i]]$pary$ta <- ta_pary(geny[[i]]$pary$tm_f, geny[[i]]$pary$tm_r)
  wszystkie_ta <- sort(unique(unlist(lapply(geny, function(g) g$pary$ta))))
  if (!length(wszystkie_ta)) stop(tlumacz("panel_blad_brak_par"))

  # 1. Wspólna Ta: ta, przy której mieści się najwięcej genów; przy remisie ta z najmniejszymi
  # odchyleniami. Sprawdzamy tylko Ta występujące w danych, bo optimum zawsze leży w takim punkcie.
  ocena <- vapply(wszystkie_ta, function(c0) {
    d <- vapply(geny, function(g) {
      v <- abs(g$pary$ta - c0)
      if (any(v <= tol)) min(v) else NA_real_
    }, 0)
    c(pokryte = sum(!is.na(d)), suma = sum(d, na.rm = TRUE))
  }, c(pokryte = 0, suma = 0))
  naj <- which(ocena["pokryte", ] == max(ocena["pokryte", ]))
  c0 <- wszystkie_ta[naj[which.min(ocena["suma", naj])]]

  # 2. Pary mieszczące się w tolerancji, od najbliższej wspólnej Ta
  mozliwe <- lapply(geny, function(g) {
    d <- g$pary[abs(g$pary$ta - c0) <= tol, , drop = FALSE]
    d[order(abs(d$ta - c0), d$kara), , drop = FALSE]
  })
  ma_opcje <- vapply(mozliwe, nrow, 0L) > 0L

  pominiete <- if (any(!ma_opcje)) data.frame(
    gen = vapply(geny[!ma_opcje], function(g) g$gen, ""),
    powod = vapply(geny[!ma_opcje], function(g)
      tlumacz("panel_powod_ta", min(g$pary$ta), max(g$pary$ta)), ""),
    stringsAsFactors = FALSE) else
    data.frame(gen = character(0), powod = character(0), stringsAsFactors = FALSE)

  geny <- geny[ma_opcje]; mozliwe <- mozliwe[ma_opcje]
  if (!length(geny)) return(list(ta = c0, rozrzut = 0, wybrane = NULL, pominiete = pominiete,
                                 kolizje = NULL, zmienione = 0L, krzyzowe = NULL,
                                 multipleks = multipleks))

  sekw <- vapply(geny, function(g) if (is.null(g$seq)) "" else g$seq, "")
  names(sekw) <- vapply(geny, function(g) g$gen, "")
  znamy_sekwencje <- length(sekw) > 1 && all(nzchar(sekw))

  # 3. Które pary nie przyłączają się do transkryptów pozostałych genów panelu. To nie zależy
  # od kolejności wyboru, więc liczymy raz dla wszystkich kandydatów (dla kilku genów ułamek sekundy).
  czyste <- lapply(seq_along(geny), function(k) {
    if (!znamy_sekwencje) return(rep(TRUE, nrow(mozliwe[[k]])))
    inne <- sekw[names(sekw) != geny[[k]]$gen]
    vapply(seq_len(nrow(mozliwe[[k]])), function(m) {
      u <- produkty_uboczne(mozliwe[[k]]$forward[m], mozliwe[[k]]$reverse[m], "", inne)
      is.null(u) || !nrow(u)
    }, TRUE)
  })

  # 4. Wybór pary na gen.
  # Przyłączanie do cudzego transkryptu waży więcej niż sklejenie z cudzym starterem: cDNA
  # z wszystkimi transkryptami trafia do każdej studzienki, a startery dwóch różnych genów
  # spotkają się tylko wtedy, gdy ktoś wrzuci obie pary do jednej probówki. Stąd kolejność:
  # czysta i bez sklejeń -> czysta -> bez sklejeń -> najlepsza mimo wszystko (i tak to pokażemy).
  # Geny o najmniejszym wyborze idą pierwsze, żeby nie zostały na końcu bez wolnej opcji.
  licz <- pamiec_sklejen()
  bazowa <- order(vapply(mozliwe, nrow, 0L))

  przejscie <- function(kolejnosc) {
  uzyte <- character(0); dlugosci <- integer(0)
  wiersze <- vector("list", length(geny)); zmienione <- 0L; odrzucone <- list()
  for (k in kolejnosc) {
    kand <- mozliwe[[k]]
    ok_sklejenia <- function(m) !length(uzyte) || !any(vapply(uzyte, function(u)
      zle_sklejenie(licz(u, kand$forward[m])) || zle_sklejenie(licz(u, kand$reverse[m])), TRUE))
    ok_dlugosc <- function(m) !length(dlugosci) ||
      all(rozroznialne(dlugosci, kand$produkt_pz[m], min_roznica))
    bez_sklejen <- function(ktore) { for (m in ktore) if (ok_sklejenia(m)) return(m); NA_integer_ }

    if (multipleks) {
      wybor <- NA_integer_
      for (m in which(czyste[[k]])) if (ok_sklejenia(m) && ok_dlugosc(m)) { wybor <- m; break }
      if (is.na(wybor)) {
        # powód odrzucenia bierzemy z pierwszego warunku, którego nie spełnia żaden kandydat
        powod <- if (!any(czyste[[k]])) tlumacz("panel_powod_krzyzowe")
          else if (is.na(bez_sklejen(which(czyste[[k]])))) tlumacz("panel_powod_sklejenia")
          else tlumacz("panel_powod_dlugosc", min_roznica)
        odrzucone[[length(odrzucone) + 1L]] <-
          data.frame(gen = geny[[k]]$gen, powod = powod, stringsAsFactors = FALSE)
        next
      }
    } else {
      wybor <- bez_sklejen(which(czyste[[k]]))
      if (is.na(wybor)) wybor <- which(czyste[[k]])[1]
      if (is.na(wybor)) wybor <- bez_sklejen(seq_len(nrow(kand)))
      if (is.na(wybor)) wybor <- 1L
    }
    if (wybor > 1L) zmienione <- zmienione + 1L
    dlugosci <- c(dlugosci, kand$produkt_pz[wybor])
    x <- kand[wybor, , drop = FALSE]
    uzyte <- c(uzyte, x$forward, x$reverse)
    wiersze[[k]] <- data.frame(gen = geny[[k]]$gen, transkrypt = geny[[k]]$transkrypt,
                               forward = x$forward, reverse = x$reverse,
                               tm_f = x$tm_f, tm_r = x$tm_r, ta = x$ta,
                               produkt_pz = x$produkt_pz,
                               zlacza_miedzy = if (is.null(x$zlacza_miedzy)) NA_integer_ else x$zlacza_miedzy,
                               stringsAsFactors = FALSE)
  }
  list(wiersze = wiersze, odrzucone = odrzucone, zmienione = zmienione,
       ile = sum(!vapply(wiersze, is.null, TRUE)))
  }

  # W multipleksie kolejność ma znaczenie: gen wzięty wcześniej zajmuje startery i długości,
  # więc późniejszy może nie mieć już wolnej opcji. Próbujemy obrotów kolejności i bierzemy
  # przejście, które mieści najwięcej genów. Wyniki sklejeń są zapamiętane, więc kolejne
  # przejścia są prawie darmowe, a obroty (zamiast losowania) dają zawsze ten sam wynik.
  # Przy jednej parze na studzienkę nic nie wypada, więc jedno przejście wystarczy.
  naj <- przejscie(bazowa)
  if (multipleks && length(geny) > 1 && naj$ile < length(geny)) {
    for (i in seq_len(length(geny) - 1L)) {
      inny <- przejscie(c(bazowa[-seq_len(i)], bazowa[seq_len(i)]))
      if (inny$ile > naj$ile || (inny$ile == naj$ile && inny$zmienione < naj$zmienione)) naj <- inny
      if (naj$ile == length(geny)) break
    }
  }
  wiersze <- naj$wiersze; odrzucone <- naj$odrzucone; zmienione <- naj$zmienione
  pominiete <- rbind(pominiete, do.call(rbind, odrzucone))
  wybrane <- do.call(rbind, wiersze)
  if (is.null(wybrane)) return(list(ta = c0, rozrzut = 0, wybrane = NULL, pominiete = pominiete,
                                    kolizje = NULL, zmienione = zmienione, krzyzowe = NULL,
                                    multipleks = multipleks))
  list(ta = c0, rozrzut = round(max(wybrane$ta) - min(wybrane$ta), 1), wybrane = wybrane,
       pominiete = pominiete, kolizje = kolizje_panelu(wybrane, licz), zmienione = zmienione,
       # to, co zostało mimo omijania: gdy żadna para genu nie była czysta
       krzyzowe = if (znamy_sekwencje) krzyzowe_produkty(wybrane, sekw) else NULL,
       multipleks = multipleks)
}
