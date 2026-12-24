# Panel wielu genów (v1.0). Projektuje po jednej parze na gen tak, żeby cały zestaw dał się
# puścić w jednym programie: wspólna temperatura przyłączania, startery nieprzyłączające się
# do transkryptów pozostałych genów z listy i w miarę możliwości niesklejające się ze sobą.
# To jest sens całej zakładki — pojedyncza para zaprojektowana osobno może być świetna,
# a mimo to nie pasować do reszty płytki. Żadne narzędzie online tego nie robi, bo wszystkie
# patrzą na jedną parę naraz i nie wiedzą, co jeszcze leży w tej samej próbce.
# Tylko base R; wymaga wcześniej wczytanego R/primer_design.R i R/specificity.R.

if (!exists("tlumacz")) source("R/teksty.R")

PANEL_MAKS_GENOW <- 10L

# Lista genów z pola tekstowego: po jednym w wierszu albo po przecinku
parsuj_liste_genow <- function(x) {
  czesci <- trimws(strsplit(paste(x, collapse = "\n"), "[,;\n\r\t]+")[[1]])
  czesci <- czesci[nzchar(czesci)]
  unique(czesci)
}

# Ta pary liczymy tą samą regułą co w dodaj_ogony, żeby obie zakładki podawały tę samą liczbę
ta_pary <- function(tm_f, tm_r) round(pmin(tm_f, tm_r) - 5, 1)

# Najdłuższy ciąg komplementarnych zasad między dwoma starterami i to samo z wymogiem,
# by ciąg obejmował koniec 3'. Progi są te same co dla pary F+R w silniku.
sklejenie <- function(a, b) list(ciag = max_komplementarnosc(a, b),
                                 koniec3 = max_komplementarnosc(a, b, TRUE))

zle_sklejenie <- function(s) s$ciag >= 8 || s$koniec3 >= 4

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
                      starter_b = character(0), ciag = integer(0), koniec3 = integer(0),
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
                                      ciag = s$ciag, koniec3 = s$koniec3, stringsAsFactors = FALSE)
  }
  if (!length(w)) return(pusta)
  d <- do.call(rbind, w)
  d[order(-d$koniec3, -d$ciag), , drop = FALSE]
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
zbuduj_panel <- function(geny, rozrzut = 2) {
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
  if (!length(geny)) return(list(ta = c0, rozrzut = 0, wybrane = NULL,
                                 pominiete = pominiete, kolizje = NULL, zmienione = 0L))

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
  kolejnosc <- order(vapply(mozliwe, nrow, 0L))
  uzyte <- character(0); wiersze <- vector("list", length(geny)); zmienione <- 0L
  for (k in kolejnosc) {
    kand <- mozliwe[[k]]
    bez_sklejen <- function(ktore) {
      for (m in ktore) {
        if (!length(uzyte)) return(m)
        if (!any(vapply(uzyte, function(u)
              zle_sklejenie(licz(u, kand$forward[m])) || zle_sklejenie(licz(u, kand$reverse[m])), TRUE)))
          return(m)
      }
      NA_integer_
    }
    wybor <- bez_sklejen(which(czyste[[k]]))
    if (is.na(wybor)) wybor <- which(czyste[[k]])[1]
    if (is.na(wybor)) wybor <- bez_sklejen(seq_len(nrow(kand)))
    if (is.na(wybor)) wybor <- 1L
    if (wybor > 1L) zmienione <- zmienione + 1L
    x <- kand[wybor, , drop = FALSE]
    uzyte <- c(uzyte, x$forward, x$reverse)
    wiersze[[k]] <- data.frame(gen = geny[[k]]$gen, transkrypt = geny[[k]]$transkrypt,
                               forward = x$forward, reverse = x$reverse,
                               tm_f = x$tm_f, tm_r = x$tm_r, ta = x$ta,
                               produkt_pz = x$produkt_pz,
                               zlacza_miedzy = if (is.null(x$zlacza_miedzy)) NA_integer_ else x$zlacza_miedzy,
                               stringsAsFactors = FALSE)
  }
  wybrane <- do.call(rbind, wiersze)
  list(ta = c0, rozrzut = round(max(wybrane$ta) - min(wybrane$ta), 1), wybrane = wybrane,
       pominiete = pominiete, kolizje = kolizje_panelu(wybrane, licz), zmienione = zmienione,
       # to, co zostało mimo omijania: gdy żadna para genu nie była czysta
       krzyzowe = if (znamy_sekwencje) krzyzowe_produkty(wybrane, sekw) else NULL)
}
