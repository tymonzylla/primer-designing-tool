# Kalkulator mieszaniny reakcyjnej i programu cykli (v0.7). Tylko base R.
#
# WAŻNE: to są wyliczenia z podanych stężeń, a nie protokół producenta polimerazy.
# Czasy, temperatury i stężenia zawsze sprawdź w instrukcji swojego zestawu.
#
# Dwa sposoby liczenia objętości składnika:
#   "stezenie" — ze stężenia końcowego:      V = C_koncowe * V_reakcji / C_wyjsciowe
#   "ilosc"    — z ilości na reakcję:        V = ilosc / C_wyjsciowe   (np. 50 ng matrycy przy 25 ng/µl)

# Teksty w obu językach; moduł działa też uruchomiony samodzielnie w testach.
if (!exists("tlumacz")) source("R/teksty.R")

isTRUE_wek <- function(x) !is.na(x) & x

# Skład mieszaniny zależy od polimerazy, a nie tylko od objętości reakcji. Bufory do polimeraz
# korygujących są zwykle 5×, a do Taq 10×, więc ta sama "1× końcowe" to raz 1/5, a raz 1/10
# objętości. Różnią się też zalecane stężenie starterów i ilość enzymu. Liczby pochodzą
# z protokołów producenta (patrz POLIMERAZY$...$zrodlo) i tam da się je sprawdzić.
#
# mg_docelowe: stężenie Mg2+, jakiego chcesz w reakcji (to samo, którym liczymy Tm). Bufor 1×
# już trochę magnezu zawiera, więc w tabeli pokazujemy tylko DODATEK ponad to, co jest w buforze.
# Dzięki temu wiersz MgCl2 nie jest już zagadkowym zerem: zero znaczy "bufor wystarcza".
domyslne_skladniki <- function(polimeraza = "taq", mg_docelowe = NULL) {
  if (!polimeraza %in% names(POLIMERAZY)) stop(tlumacz("blad_polimeraza", polimeraza))
  p <- POLIMERAZY[[polimeraza]]
  mg_dod <- if (is.null(mg_docelowe) || !is.finite(mg_docelowe)) 0
            else max(0, mg_docelowe - p$mg_w_buforze)
  data.frame(
    nazwa      = vapply(c("skl_bufor", "skl_dntp", "skl_starter_f", "skl_starter_r", "skl_mgcl2",
                          "skl_polimeraza", "skl_matryca"), tlumacz, ""),
    tryb       = c("stezenie", "stezenie", "stezenie", "stezenie", "stezenie", "stezenie", "ilosc"),
    wyjsciowe  = c(p$bufor_x, 10, 10, 10, 25, p$enzym_stez, 25),
    jedn_wyj   = c("×", "mM", "µM", "µM", "mM", "U/µl", "ng/µl"),
    koncowe    = c(1, 0.2, p$starter_uM, p$starter_uM, mg_dod, p$enzym_u_na_ul, 50),
    jedn_konc  = c("×", "mM", "µM", "µM", "mM", "U/µl", "ng"),
    # matrycę zwykle dodaje się osobno do każdej probówki, nie do wspólnej mieszaniny
    osobno     = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE),
    stringsAsFactors = FALSE)
}

# Objętości na jedną reakcję i na całą mieszaninę.
# zapas_proc: nadmiar na straty przy pipetowaniu (zwykle 5–10%).
mieszanina <- function(skladniki = domyslne_skladniki(), v_reakcji = 25, n_reakcji = 1,
                       zapas_proc = 10) {
  if (!is.data.frame(skladniki) || !nrow(skladniki)) stop(tlumacz("blad_brak_skladnikow"))
  if (!all(c("nazwa", "tryb", "wyjsciowe", "koncowe") %in% names(skladniki)))
    stop(tlumacz("blad_kolumny_skladnikow"))
  if (!is.finite(v_reakcji) || v_reakcji <= 0) stop(tlumacz("blad_objetosc_dodatnia"))
  if (!is.finite(n_reakcji) || n_reakcji < 1 || n_reakcji != round(n_reakcji))
    stop(tlumacz("blad_liczba_reakcji"))
  if (!is.finite(zapas_proc) || zapas_proc < 0) stop(tlumacz("blad_zapas_ujemny"))
  if (any(!is.finite(skladniki$wyjsciowe)) || any(!is.finite(skladniki$koncowe)))
    stop(tlumacz("blad_stezenia_liczby"))
  if (any(skladniki$wyjsciowe <= 0 & skladniki$koncowe > 0))
    stop(tlumacz("blad_stezenie_wyjsciowe"))
  if (any(skladniki$koncowe < 0)) stop(tlumacz("blad_stezenia_ujemne"))

  d <- skladniki
  d$objetosc <- ifelse(d$koncowe == 0, 0,
    ifelse(d$tryb == "ilosc", d$koncowe / d$wyjsciowe, d$koncowe * v_reakcji / d$wyjsciowe))
  if (any(d$tryb == "stezenie" & d$koncowe > d$wyjsciowe))
    stop(tlumacz("blad_stezenie_przekracza",
            paste(d$nazwa[d$tryb == "stezenie" & d$koncowe > d$wyjsciowe], collapse = ", ")))

  suma <- sum(d$objetosc)
  woda <- v_reakcji - suma
  mnoznik <- n_reakcji * (1 + zapas_proc / 100)
  wynik <- rbind(
    data.frame(nazwa = d$nazwa, objetosc = d$objetosc, stringsAsFactors = FALSE),
    data.frame(nazwa = tlumacz("skl_woda"), objetosc = woda, stringsAsFactors = FALSE))
  wynik$na_mieszanine <- wynik$objetosc * mnoznik
  # Składniki dodawane osobno (zwykle matryca) nie wchodzą do wspólnej mieszaniny, ale zajmują
  # miejsce w reakcji. Przy stole potrzebna jest właśnie ta liczba: ile mieszaniny wlać do probówki.
  czy_osobno <- if (is.null(d$osobno)) rep(FALSE, nrow(d)) else isTRUE_wek(d$osobno)
  v_osobno <- sum(d$objetosc[czy_osobno])
  na_probowke <- v_reakcji - v_osobno
  list(tabela = wynik, suma_skladnikow = suma, woda = woda, v_reakcji = v_reakcji,
       mnoznik = mnoznik, n_reakcji = n_reakcji, zapas_proc = zapas_proc,
       za_duzo = woda < -1e-9,
       na_probowke = na_probowke, razem_mieszaniny = na_probowke * mnoznik,
       osobno = d$nazwa[czy_osobno], osobno_v = d$objetosc[czy_osobno])
}

# Typy polimeraz: temperatura denaturacji i szybkość wydłużania (sekundy na 1000 pz).
# Wartości orientacyjne — producenci podają własne.
# Wszystkie liczby pochodzą z protokołu producenta podanego w polu `zrodlo`, żeby dało się je
# sprawdzić u źródła. Inne zestawy mają inne wartości — aplikacja o tym mówi pod tabelą.
POLIMERAZY <- list(
  taq = list(nazwa_klucz = "pol_taq", zrodlo = "NEB M0273",
             denat = 95, wst_denat_s = 30, denat_s = 30,
             przyl_s = 30, s_na_kb = 60, wydl_temp = 68,
             koncowe_s = 300, koncowe_temp = 68,
             bufor_x = 10, mg_w_buforze = 1.5, starter_uM = 0.2,
             enzym_stez = 5, enzym_u_na_ul = 0.025),   # 1,25 U na 50 µl
  korekta = list(nazwa_klucz = "pol_korekta", zrodlo = "NEB M0491",
                 denat = 98, wst_denat_s = 30, denat_s = 10,
                 przyl_s = 20, s_na_kb = 30, wydl_temp = 72,
                 koncowe_s = 120, koncowe_temp = 72,
                 bufor_x = 5, mg_w_buforze = 2.0, starter_uM = 0.5,
                 enzym_stez = 2, enzym_u_na_ul = 0.02)  # 1 U na 50 µl
)

# Temperatura przyłączania do pokazania użytkownikowi.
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

ta_dolne <- function(tm_f, tm_r) round(pmin(pmin(tm_f, tm_r) - 5, TA_MAKS), 1)
ta_gorne <- function(tm_f, tm_r) round(pmin(pmin(tm_f, tm_r) + 3, TA_MAKS), 1)

ta_tekst <- function(tm_f, tm_r, polimeraza = "taq") {
  dol <- ta_dolne(tm_f, tm_r)
  if (identical(polimeraza, "taq")) return(sprintf("%.1f", dol))
  gora <- ta_gorne(tm_f, tm_r)
  # Przy bardzo wysokim Tm obie granice siadają na 72 °C i zakres przestaje być zakresem
  ifelse(is.na(dol) | is.na(gora) | dol >= gora, sprintf("%.1f", dol),
         sprintf("%.1f\u2013%.1f", dol, gora))
}

sekundy_mmss <- function(s) {
  s <- round(s)
  if (s < 60) return(tlumacz("jedn_s", s))
  if (s %% 60 == 0) return(tlumacz("jedn_min", s %/% 60))
  tlumacz("jedn_min_s", s %/% 60, s %% 60)
}

# Program cykli dla danej Ta i długości produktu.
# Czas wydłużania liczony z długości produktu, zaokrąglany w górę do 5 s i nie krótszy niż 15 s.
program_cykli <- function(ta, produkt_pz, polimeraza = "taq", cykli = 35) {
  if (!polimeraza %in% names(POLIMERAZY)) stop(tlumacz("blad_polimeraza", polimeraza))
  if (!is.finite(ta)) stop(tlumacz("blad_podaj_ta"))
  if (!is.finite(produkt_pz) || produkt_pz <= 0) stop(tlumacz("blad_produkt_dodatni"))
  if (!is.finite(cykli) || cykli < 1 || cykli > 50) stop(tlumacz("blad_liczba_cykli"))
  p <- POLIMERAZY[[polimeraza]]
  wydl <- max(15, ceiling(produkt_pz / 1000 * p$s_na_kb / 5) * 5)
  data.frame(
    etap = vapply(c("etap_wst_denaturacja", "etap_denaturacja", "etap_przylaczanie",
                    "etap_wydluzanie", "etap_koncowe", "etap_przechowywanie"), tlumacz, ""),
    temperatura = c(p$denat, p$denat, round(ta, 1), p$wydl_temp, p$koncowe_temp, 4),
    czas = c(sekundy_mmss(p$wst_denat_s), sekundy_mmss(p$denat_s), sekundy_mmss(p$przyl_s),
             sekundy_mmss(wydl), sekundy_mmss(p$koncowe_s), "∞"),
    cykle = c("1×", rep(paste0(cykli, "×"), 3), "1×", "—"),
    stringsAsFactors = FALSE)
}

# Przybliżony czas trwania całego programu w minutach (bez ramp i czasu na pokrywę)
czas_programu_min <- function(produkt_pz, polimeraza = "taq", cykli = 35) {
  p <- POLIMERAZY[[polimeraza]]
  wydl <- max(15, ceiling(produkt_pz / 1000 * p$s_na_kb / 5) * 5)
  (p$wst_denat_s + cykli * (p$denat_s + p$przyl_s + wydl) + p$koncowe_s) / 60
}
