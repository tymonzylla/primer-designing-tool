# Uruchom z głównego folderu:  Rscript tests/test_pcr.R
# Kalkulator mieszaniny i programu cykli — czyste wyliczenia, bez internetu.
# Niektóre maszyny mają język bez UTF-8; wymuszamy go, żeby polskie nazwy składników działały
if (!isTRUE(l10n_info()[["UTF-8"]]))
  for (loc in c("C.UTF-8", "en_US.UTF-8", "pl_PL.UTF-8"))
    if (nzchar(suppressWarnings(Sys.setlocale("LC_ALL", loc)))) break
source("R/pcr.R")
blisko <- function(a, b, tol = 1e-9) all(abs(a - b) < tol)

# --- 1. objętości składników ------------------------------------------------------------
m <- mieszanina(v_reakcji = 25, n_reakcji = 1, zapas_proc = 0)
t <- m$tabela
we <- function(n) t$objetosc[t$nazwa == n]
stopifnot(blisko(we("Bufor"), 2.5))                 # 1x z 10x w 25 µl
stopifnot(blisko(we("dNTP (każdy)"), 0.5))          # 0,2 mM z 10 mM
stopifnot(blisko(we("Starter F"), 0.5))             # 0,2 µM z 10 µM (NEB M0273)
stopifnot(blisko(we("Starter R"), 0.5))
stopifnot(blisko(we("MgCl\u2082"), 0))              # dodatek ponad to, co wnosi bufor
stopifnot(blisko(we("Polimeraza"), 0.125))          # 0,025 U/µl przy 5 U/µl = 1,25 U na 50 µl
stopifnot(blisko(we("Matryca DNA"), 2.0))           # 50 ng przy 25 ng/µl
stopifnot(blisko(we("Woda"), 25 - (2.5 + 0.5 + 0.5 + 0.5 + 0.125 + 2)))
stopifnot(blisko(sum(t$objetosc), 25))              # wszystko sumuje się do objętości reakcji

# --- zgodność z tabelami protokołów producenta -------------------------------------------
# Każda liczba poniżej stoi wprost w protokole, którego nazwa jest w POLIMERAZY$...$zrodlo,
# więc ten test sprawdza nie "czy się liczy", tylko "czy wychodzi to, co pisze producent".
# Kolumny protokołu: bufor, dNTP, starter F, starter R, polimeraza.
protokoly <- list(
  list(pol = "taq",     v = 25, oczekiwane = c(2.5, 0.5, 0.5,  0.5,  0.125)),
  list(pol = "taq",     v = 50, oczekiwane = c(5.0, 1.0, 1.0,  1.0,  0.25)),
  list(pol = "korekta", v = 25, oczekiwane = c(5.0, 0.5, 1.25, 1.25, 0.25)),
  list(pol = "korekta", v = 50, oczekiwane = c(10,  1.0, 2.5,  2.5,  0.5)))
for (pr in protokoly) {
  mp <- mieszanina(domyslne_skladniki(pr$pol), v_reakcji = pr$v, n_reakcji = 1)
  wz <- mp$tabela$objetosc[match(c("Bufor", "dNTP (każdy)", "Starter F", "Starter R", "Polimeraza"),
                                 mp$tabela$nazwa)]
  stopifnot(blisko(wz, pr$oczekiwane), blisko(sum(mp$tabela$objetosc), pr$v))
}
# Bufor do polimerazy korygującej jest 5x, do Taq 10x - to była cicha pomyłka do wersji 1.0,
# bo obie dostawały tę samą 1/10 objętości.
stopifnot(POLIMERAZY$taq$bufor_x == 10, POLIMERAZY$korekta$bufor_x == 5)
# MgCl2 to DODATEK ponad magnez z buforu, nie całe stężenie
stopifnot(blisko(domyslne_skladniki("taq", mg_docelowe = 2.5)$koncowe[5], 1.0),
          blisko(domyslne_skladniki("taq", mg_docelowe = 1.5)$koncowe[5], 0),
          blisko(domyslne_skladniki("taq", mg_docelowe = 0.5)$koncowe[5], 0),
          blisko(domyslne_skladniki("korekta", mg_docelowe = 2.5)$koncowe[5], 0.5))
# Nieznana polimeraza nie może przejść po cichu
stopifnot(inherits(try(domyslne_skladniki("wymyslona"), silent = TRUE), "try-error"))
stopifnot(!m$za_duzo, m$osobno == "Matryca DNA")

# --- 2. skalowanie na wiele reakcji i zapas ------------------------------------------------
m2 <- mieszanina(v_reakcji = 50, n_reakcji = 8, zapas_proc = 10)
t2 <- m2$tabela
stopifnot(blisko(m2$mnoznik, 8.8))
stopifnot(blisko(t2$objetosc[t2$nazwa == "Bufor"], 5))            # 1x z 10x w 50 µl
stopifnot(blisko(t2$na_mieszanine[t2$nazwa == "Bufor"], 44))      # 5 µl * 8,8
stopifnot(blisko(sum(t2$objetosc), 50))
stopifnot(blisko(sum(t2$na_mieszanine), 50 * 8.8))
# zapas 0% i 1 reakcja: mieszanina = pojedyncza reakcja
m3 <- mieszanina(n_reakcji = 1, zapas_proc = 0)
stopifnot(blisko(m3$tabela$objetosc, m3$tabela$na_mieszanine))

# --- 3. za mała objętość reakcji -----------------------------------------------------------
s <- domyslne_skladniki()
# przy 5 µl składniki stężeniowe skalują się w dół, więc jeszcze się mieszczą
stopifnot(!mieszanina(s, v_reakcji = 5)$za_duzo)
# przy 2 µl sama polimeraza i matryca (stałe objętości) przekraczają reakcję
m4 <- mieszanina(s, v_reakcji = 2)
stopifnot(m4$za_duzo, m4$woda < 0)

# --- 4. walidacja danych wejściowych -------------------------------------------------------
blad <- function(k) tryCatch({ k; "" }, error = function(e) conditionMessage(e))
stopifnot(grepl("dodatnia", blad(mieszanina(v_reakcji = 0))),
          grepl("co najmniej 1", blad(mieszanina(n_reakcji = 0))),
          grepl("ujemny", blad(mieszanina(zapas_proc = -5))),
          grepl("liczbami", blad(mieszanina(transform(s, koncowe = NA_real_)))),
          grepl("Podaj składniki", blad(mieszanina(s[0, ]))))
zly <- s; zly$koncowe[zly$nazwa == "Bufor"] <- 20           # 20x z 10x jest niemożliwe
stopifnot(grepl("nie może przekraczać wyjściowego", blad(mieszanina(zly))))
zly2 <- s; zly2$wyjsciowe[1] <- 0
stopifnot(grepl("dodatnie stężenie wyjściowe", blad(mieszanina(zly2))))
# własny skład (np. gotowy master mix 2x) też działa
wlasny <- data.frame(nazwa = c("Master mix", "Starter F", "Starter R"),
                     tryb = c("stezenie", "stezenie", "stezenie"),
                     wyjsciowe = c(2, 10, 10), koncowe = c(1, 0.5, 0.5), stringsAsFactors = FALSE)
mw <- mieszanina(wlasny, v_reakcji = 20)
stopifnot(blisko(mw$tabela$objetosc[1], 10), blisko(mw$tabela$objetosc[4], 20 - 10 - 1 - 1))

# --- 5. formatowanie czasu --------------------------------------------------------------------
stopifnot(sekundy_mmss(30) == "30 s", sekundy_mmss(60) == "1 min",
          sekundy_mmss(90) == "1 min 30 s", sekundy_mmss(300) == "5 min")

# --- 6. program cykli ---------------------------------------------------------------------------
p <- program_cykli(ta = 55, produkt_pz = 337, polimeraza = "taq", cykli = 35)
# Temperatura wydłużania idzie z protokołu polimerazy, a nie jest wpisana na sztywno:
# NEB M0273 dla Taq w buforze standardowym podaje 68 °C, NEB M0491 dla Q5 podaje 72 °C.
stopifnot(nrow(p) == 6, p$temperatura[1] == 95, p$temperatura[3] == 55,
          p$temperatura[4] == POLIMERAZY$taq$wydl_temp, p$temperatura[4] == 68,
          p$temperatura[5] == POLIMERAZY$taq$koncowe_temp)
stopifnot(program_cykli(55, 337, "korekta")$temperatura[4] == 72)
stopifnot(p$czas[4] == "25 s")      # 337 pz * 60 s/kb = 20,2 s -> w górę do 25 s
stopifnot(p$cykle[2] == "35\u00d7", p$czas[6] == "\u221e")
# dłuższy produkt = dłuższe wydłużanie
stopifnot(program_cykli(55, 2000, "taq")$czas[4] == "2 min")
# polimeraza korektorska jest szybsza i denaturuje w 98 °C
pk <- program_cykli(55, 2000, "korekta")
stopifnot(pk$temperatura[1] == 98, pk$czas[4] == "1 min", pk$czas[1] == "30 s")
# bardzo krótki produkt nie schodzi poniżej 15 s
stopifnot(program_cykli(60, 80, "taq")$czas[4] == "15 s")
stopifnot(grepl("Nieznany typ", blad(program_cykli(55, 300, "zla"))),
          grepl("dodatnia", blad(program_cykli(55, 0))),
          grepl("od 1 do 50", blad(program_cykli(55, 300, "taq", cykli = 99))),
          grepl("temperaturę", blad(program_cykli(NA, 300))))

# --- 7. czas trwania programu -------------------------------------------------------------------
pt <- POLIMERAZY$taq                 # czasy bierzemy z protokołu, nie wpisujemy ich tu drugi raz
ct <- czas_programu_min(337, "taq", 35)
stopifnot(abs(ct - (pt$wst_denat_s + 35 * (pt$denat_s + pt$przyl_s + 25) + pt$koncowe_s) / 60) < 1e-9, ct > 50, ct < 60)
stopifnot(czas_programu_min(337, "korekta", 35) < ct)     # korektorska szybsza
cat("Testy kalkulatora PCR OK\n")

# --- 8. zakładka w aplikacji ----------------------------------------------------------------
suppressMessages(library(shiny))
source("app.R", local = TRUE)
html <- function(x) paste(as.character(x), collapse = "")
seq_testowa <- paste(readLines("data/przyklad.fasta")[-1], collapse = "")
wej <- list(zakladka = "mieszanina", wejscie = seq_testowa, zastosowanie = "pcr", baza = "",
  enz_f = "", klamra_f = "", enz_r = "", klamra_r = "", enz_pokaz = NULL,
  exon_tryb = "brak", zlacza_reczne = "", izo_tryb = "brak",
  prod_min = 70, prod_max = 1000, tm_min = 57, tm_max = 63, tm_opt = 60, tm_roznica = 3,
  dl_min = 18, dl_max = 25, dl_opt = 20, ile = 5, gc_min = 40, gc_max = 60,
  zakres_f = "", zakres_r = "", wlasny_f = "", wlasny_r = "", preferuj_3 = FALSE,
  na = 50, mg = 1.5, dntp = 0.6, oligo = 50, szablon2 = "", chk_f = "", chk_r = "",
  blast_baza = "refseq_select_rna", organizm = "9606", blast_email = "test@example.com",
  v_reakcji = 25, n_reakcji = 8, zapas = 10, cykli = 35, polimeraza = "taq",
  pcr_z_pary = FALSE, pcr_ta = 55, pcr_produkt = 500, start = 0, sprawdz = 0)
ustaw <- function(session, ...) do.call(session$setInputs, modifyList(wej, list(...), keep.null = TRUE))

testServer(server, {
  # bez zaprojektowanych starterów liczy z ręcznie wpisanych wartości
  ustaw(session)
  k <- kalkulacja()
  stopifnot(is.null(k$blad), !k$z_pary, k$ta == 55, k$produkt == 500)
  stopifnot(abs(k$m$tabela$objetosc[k$m$tabela$nazwa == "Bufor"] - 2.5) < 1e-9)
  h <- html(output$kalkulator)
  stopifnot(grepl("Mieszanina reakcyjna", h), grepl("Program cykli", h),
            grepl("protokół NEB, nie protokół Twojego zestawu", h), grepl("22.00", h),
            grepl("Matryca DNA", h), grepl("reakcję", h))      # polskie znaki nieuszkodzone
  # ile mieszaniny trafia do probówki: to najważniejsza liczba przy stole
  ustaw(session, v_reakcji = 25, n_reakcji = 8, zapas_proc = 10)
  m <- kalkulacja()$m
  stopifnot(abs(m$na_probowke - 23) < 1e-9,                     # 25 µl reakcji minus 2 µl matrycy
            abs(m$razem_mieszaniny - 23 * 8.8) < 1e-9,
            abs(m$na_probowke + sum(m$osobno_v) - m$v_reakcji) < 1e-9)
  h <- html(output$kalkulator)
  stopifnot(grepl("Razem", h), grepl("23.00", h), grepl("202.40", h),
            grepl("Do każdej probówki", h))
  # polimeraza korygująca: ostrzeżenie o innej regule na Ta
  ustaw(session, polimeraza = "korekta")
  stopifnot(grepl("Q5", html(output$kalkulator)))
  ustaw(session, polimeraza = "taq")
  stopifnot(!grepl("Q5", html(output$kalkulator)))

  # pole "weź z wybranej pary" zaznaczone, ale pary jeszcze nie ma: pola do ręcznego wpisania
  # są wtedy ukryte, więc aplikacja musi powiedzieć wprost, skąd wzięła liczby
  ustaw(session, pcr_z_pary = TRUE)
  stopifnot(!kalkulacja()$z_pary,
            grepl("Nie ma jeszcze zaprojektowanej pary", html(output$kalkulator)),
            grepl("Weź Ta i długość produktu", html(output$kalkulator)))
  # zmiana objętości i liczby reakcji przelicza tabelę
  ustaw(session, v_reakcji = 50, n_reakcji = 4, zapas = 0)
  k <- kalkulacja()
  stopifnot(abs(k$m$tabela$objetosc[1] - 5) < 1e-9, abs(k$m$mnoznik - 4) < 1e-9)
  # za mała objętość reakcji daje widoczne ostrzeżenie, nie wywala aplikacji
  ustaw(session, v_reakcji = 2)
  stopifnot(kalkulacja()$m$za_duzo, grepl("więcej niż cała reakcja", html(output$kalkulator)))
  # błędne dane: komunikat zamiast awarii
  ustaw(session, v_reakcji = 25, sk_wyj_1 = 0, sk_kon_1 = 1)
  stopifnot(grepl("dodatnie stężenie wyjściowe", kalkulacja()$blad), grepl("zle", html(output$kalkulator)))
  # po zaprojektowaniu starterów bierze Ta i produkt z wybranej pary
  ustaw(session, sk_wyj_1 = 10, sk_kon_1 = 1, start = 1, zakladka = "projekt")
  r <- wynik(); stopifnot(is.null(r$blad), nrow(r$w) == 5)
  # wybór pary ustawiamy po przełączeniu zakładki: ponowne ustawienie start przeładowuje wyniki i wraca do pary 1
  ustaw(session, start = 1, zakladka = "mieszanina", pcr_z_pary = TRUE)
  session$setInputs(wybor = 3L)
  stopifnot(sel() == 3L)
  k <- kalkulacja()
  stopifnot(k$z_pary, k$para == 3, k$ta == r$w$ta[3], k$produkt == r$w$produkt_calk[3])
  stopifnot(grepl("z wybranej pary 3", html(output$kalkulator)))
  # polimeraza korektorska skraca program
  t_taq <- kalkulacja()$czas
  session$setInputs(polimeraza = "korekta")
  stopifnot(kalkulacja()$czas < t_taq, grepl("98", html(output$kalkulator)))
})
cat("Testy zakładki kalkulatora OK\n")

# --- Ta bez sensu fizycznego nie jest pokazywana -------------------------------------------
# Para ze zlymi starterami pokazywala Ta okolo -4 C. Ponizej TA_MIN zadna temperatura
# przylaczania nie uratuje reakcji, wiec nie podajemy liczby wygladajacej na wskazowke.
stopifnot(TA_MIN < TA_MAKS, TA_MIN >= 20)
stopifnot(ta_tekst(60, 60, "taq") == "55.0", ta_tekst(40, 40, "taq") == "35.0")
for (tm in c(34, 20, 0, -5))
  stopifnot(ta_tekst(tm, tm, "taq") == "\u2014", ta_tekst(tm, tm, "korekta") == "\u2014")
# granica: dokladnie TA_MIN jeszcze sie pokazuje
stopifnot(ta_tekst(TA_MIN + 5, TA_MIN + 5, "taq") == sprintf("%.1f", TA_MIN))
cat("Testy Ta bez sensu fizycznego OK\n")
