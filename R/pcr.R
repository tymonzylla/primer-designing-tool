# Kalkulator mieszaniny reakcyjnej i programu cykli (v0.7). Tylko base R.
#
# WAŻNE: to są wyliczenia z podanych stężeń, a nie protokół producenta polimerazy.
# Czasy, temperatury i stężenia zawsze sprawdź w instrukcji swojego zestawu.
#
# Dwa sposoby liczenia objętości składnika:
#   "stezenie" — ze stężenia końcowego:      V = C_koncowe * V_reakcji / C_wyjsciowe
#   "ilosc"    — z ilości na reakcję:        V = ilosc / C_wyjsciowe   (np. 50 ng matrycy przy 25 ng/µl)

isTRUE_wek <- function(x) !is.na(x) & x

# Typowy skład reakcji 25 µl na polimerazie typu Taq
domyslne_skladniki <- function() data.frame(
  nazwa      = c("Bufor", "dNTP (każdy)", "Starter F", "Starter R", "MgCl\u2082",
                 "Polimeraza", "Matryca DNA"),
  tryb       = c("stezenie", "stezenie", "stezenie", "stezenie", "stezenie", "ilosc", "ilosc"),
  wyjsciowe  = c(10, 10, 10, 10, 25, 5, 25),
  jedn_wyj   = c("\u00d7", "mM", "\u00b5M", "\u00b5M", "mM", "U/\u00b5l", "ng/\u00b5l"),
  koncowe    = c(1, 0.2, 0.4, 0.4, 0, 1.25, 50),
  jedn_konc  = c("\u00d7", "mM", "\u00b5M", "\u00b5M", "mM", "U", "ng"),
  # matrycę zwykle dodaje się osobno do każdej probówki, nie do wspólnej mieszaniny
  osobno     = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE),
  stringsAsFactors = FALSE)

# Objętości na jedną reakcję i na całą mieszaninę.
# zapas_proc: nadmiar na straty przy pipetowaniu (zwykle 5–10%).
mieszanina <- function(skladniki = domyslne_skladniki(), v_reakcji = 25, n_reakcji = 1,
                       zapas_proc = 10) {
  if (!is.data.frame(skladniki) || !nrow(skladniki)) stop("Podaj składniki mieszaniny.")
  if (!all(c("nazwa", "tryb", "wyjsciowe", "koncowe") %in% names(skladniki)))
    stop("Tabela składników musi mieć kolumny: nazwa, tryb, wyjsciowe, koncowe.")
  if (!is.finite(v_reakcji) || v_reakcji <= 0) stop("Objętość reakcji musi być dodatnia.")
  if (!is.finite(n_reakcji) || n_reakcji < 1) stop("Liczba reakcji musi wynosić co najmniej 1.")
  if (!is.finite(zapas_proc) || zapas_proc < 0) stop("Zapas nie może być ujemny.")
  if (any(!is.finite(skladniki$wyjsciowe)) || any(!is.finite(skladniki$koncowe)))
    stop("Stężenia muszą być liczbami.")
  if (any(skladniki$wyjsciowe <= 0 & skladniki$koncowe > 0))
    stop("Składnik o stężeniu końcowym większym od zera musi mieć dodatnie stężenie wyjściowe.")
  if (any(skladniki$koncowe < 0)) stop("Stężenia końcowe nie mogą być ujemne.")

  d <- skladniki
  d$objetosc <- ifelse(d$koncowe == 0, 0,
    ifelse(d$tryb == "ilosc", d$koncowe / d$wyjsciowe, d$koncowe * v_reakcji / d$wyjsciowe))
  if (any(d$tryb == "stezenie" & d$koncowe > d$wyjsciowe))
    stop("Stężenie końcowe nie może przekraczać wyjściowego (", 
         paste(d$nazwa[d$tryb == "stezenie" & d$koncowe > d$wyjsciowe], collapse = ", "), ").")

  suma <- sum(d$objetosc)
  woda <- v_reakcji - suma
  mnoznik <- n_reakcji * (1 + zapas_proc / 100)
  wynik <- rbind(
    data.frame(nazwa = d$nazwa, objetosc = d$objetosc, stringsAsFactors = FALSE),
    data.frame(nazwa = "Woda", objetosc = woda, stringsAsFactors = FALSE))
  wynik$na_mieszanine <- wynik$objetosc * mnoznik
  list(tabela = wynik, suma_skladnikow = suma, woda = woda, v_reakcji = v_reakcji,
       mnoznik = mnoznik, n_reakcji = n_reakcji, zapas_proc = zapas_proc,
       za_duzo = woda < -1e-9,
       osobno = if (is.null(d$osobno)) character(0) else d$nazwa[isTRUE_wek(d$osobno)])
}

# Typy polimeraz: temperatura denaturacji i szybkość wydłużania (sekundy na 1000 pz).
# Wartości orientacyjne — producenci podają własne.
POLIMERAZY <- list(
  taq = list(nazwa = "Taq (standardowa)", denat = 95, wst_denat_s = 180, denat_s = 30,
             przyl_s = 30, s_na_kb = 60, koncowe_s = 300),
  korekta = list(nazwa = "Korektorska (typu Phusion/Q5)", denat = 98, wst_denat_s = 30, denat_s = 10,
                 przyl_s = 20, s_na_kb = 30, koncowe_s = 300)
)

sekundy_mmss <- function(s) {
  s <- round(s)
  if (s < 60) return(paste0(s, " s"))
  if (s %% 60 == 0) return(paste0(s %/% 60, " min"))
  sprintf("%d min %d s", s %/% 60, s %% 60)
}

# Program cykli dla danej Ta i długości produktu.
# Czas wydłużania liczony z długości produktu, zaokrąglany w górę do 5 s i nie krótszy niż 15 s.
program_cykli <- function(ta, produkt_pz, polimeraza = "taq", cykli = 35) {
  if (!polimeraza %in% names(POLIMERAZY)) stop("Nieznany typ polimerazy: ", polimeraza)
  if (!is.finite(ta)) stop("Podaj temperaturę przyłączania.")
  if (!is.finite(produkt_pz) || produkt_pz <= 0) stop("Długość produktu musi być dodatnia.")
  if (!is.finite(cykli) || cykli < 1 || cykli > 50) stop("Liczba cykli musi być od 1 do 50.")
  p <- POLIMERAZY[[polimeraza]]
  wydl <- max(15, ceiling(produkt_pz / 1000 * p$s_na_kb / 5) * 5)
  data.frame(
    etap = c("Wstępna denaturacja", "Denaturacja", "Przyłączanie", "Wydłużanie",
             "Końcowe wydłużanie", "Przechowywanie"),
    temperatura = c(p$denat, p$denat, round(ta, 1), 72, 72, 4),
    czas = c(sekundy_mmss(p$wst_denat_s), sekundy_mmss(p$denat_s), sekundy_mmss(p$przyl_s),
             sekundy_mmss(wydl), sekundy_mmss(p$koncowe_s), "\u221e"),
    cykle = c("1\u00d7", rep(paste0(cykli, "\u00d7"), 3), "1\u00d7", "\u2014"),
    stringsAsFactors = FALSE)
}

# Przybliżony czas trwania całego programu w minutach (bez ramp i czasu na pokrywę)
czas_programu_min <- function(produkt_pz, polimeraza = "taq", cykli = 35) {
  p <- POLIMERAZY[[polimeraza]]
  wydl <- max(15, ceiling(produkt_pz / 1000 * p$s_na_kb / 5) * 5)
  (p$wst_denat_s + cykli * (p$denat_s + p$przyl_s + wydl) + p$koncowe_s) / 60
}
