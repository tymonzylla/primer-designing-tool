# Uruchom z głównego folderu:  Rscript tests/test_diagnostyka.R
# Sprawdza, że gdy nie ma wyników, silnik mówi PRAWDZIWĄ przyczynę, a nie dowolną.
if (!isTRUE(l10n_info()[["UTF-8"]]))
  for (loc in c("C.UTF-8", "en_US.UTF-8", "pl_PL.UTF-8"))
    if (nzchar(suppressWarnings(Sys.setlocale("LC_ALL", loc)))) break
source("R/primer_design.R")

# Zwraca listę: wynik, komunikat i diagnostykę
uruchom <- function(...) {
  kom <- ""
  w <- withCallingHandlers(zaprojektuj_startery(...),
       message = function(m) { kom <<- trimws(conditionMessage(m)); invokeRestart("muffleMessage") })
  list(w = w, kom = kom, d = attr(w, "diagnostyka"))
}
s <- wczytaj_sekwencje("data/przyklad.fasta")
set.seed(7); los <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")

# --- 1. udane projektowanie też niesie diagnostykę -------------------------------------
ok <- uruchom(s, ile = 3)
stopifnot(nrow(ok$w) == 3, ok$kom == "", !is.null(ok$d))
stopifnot(ok$d$F[["wszystkie"]] > ok$d$F[["po_gc"]], ok$d$F[["po_gc"]] >= ok$d$F[["po_tm"]],
          ok$d$par_po_strukturach == 3, is.na(ok$d$par_po_izoformach), !ok$d$tryb_izo)

# --- 2. każda przyczyna braku wyników wskazuje właściwy etap ------------------------------
gc <- uruchom(s, gc_min = 95, gc_max = 100)
stopifnot(nrow(gc$w) == 0, grepl("Brak pojedynczych starterów", gc$kom),
          gc$d$F[["wszystkie"]] > 0, gc$d$F[["po_gc"]] == 0)

tm <- uruchom(s, tm_min = 90, tm_max = 95)
stopifnot(nrow(tm$w) == 0, tm$d$F[["po_gc"]] > 0, tm$d$F[["po_tm"]] == 0)

dl <- uruchom(s, produkt = c(5000, 6000))
stopifnot(nrow(dl$w) == 0, grepl("długości produktu", dl$kom),
          dl$d$F[["po_tm"]] > 0, dl$d$par_po_dlugosci == 0)

# tm_roznica = 0 wymaga identycznej Tm co do ułamka, więc żadna para nie przechodzi
rtm <- uruchom(s, produkt = c(70, 90), tm_roznica = 0)
stopifnot(nrow(rtm$w) == 0, rtm$d$par_po_dlugosci > 0, rtm$d$par_po_tm == 0,
          grepl("różnica Tm", rtm$kom))

# eksony: granica na pozycji 1 jest nieosiągalna, bo starter F ma co najmniej 18 zasad
eks <- uruchom(s, produkt = c(70, 120), zlacza = 1L, exon_tryb = "miedzy")
stopifnot(nrow(eks$w) == 0, eks$d$par_po_tm > 0, eks$d$par_po_eksonach == 0,
          grepl("granic eksonów", eks$kom))

# izoformy: druga izoforma zupełnie inna, więc żaden starter nie jest wspólny
izo <- uruchom(s, produkt = c(70, 400), izoformy = c(a = s, b = los(800)), izo_tryb = "wszystkie")
stopifnot(nrow(izo$w) == 0, grepl("odcinku wspólnym", izo$kom), izo$d$tryb_izo,
          izo$d$F_w_izoformach == 0, izo$d$R_w_izoformach == 0)

# izoformy: wspólny początek, ale produkt możliwy tylko w jednej — odpada dalej
wspolny <- substr(s, 1, 200)
izo2 <- uruchom(s, produkt = c(70, 150), izoformy = c(a = s, b = paste0(wspolny, los(600))),
                izo_tryb = "wszystkie", ile = 3)
stopifnot(izo2$d$tryb_izo, !is.na(izo2$d$par_po_izoformach))

# --- 3. liczniki są spójne (nie rosną w górę łańcucha) --------------------------------------
d <- ok$d
stopifnot(d$F[["po_tm"]] <= d$F[["po_koncu_3"]], d$F[["po_koncu_3"]] <= d$F[["po_powtorzeniach"]],
          d$F[["po_powtorzeniach"]] <= d$F[["po_gc"]], d$F[["po_gc"]] <= d$F[["wszystkie"]],
          d$par_po_tm <= d$par_po_dlugosci, d$par_po_eksonach <= d$par_po_tm,
          d$par_po_strukturach <= d$par_po_pojedynczych)
stopifnot(all(c("F", "R", "par_po_dlugosci", "par_po_tm", "par_po_eksonach",
                "par_po_pojedynczych", "par_po_strukturach", "tryb_izo") %in% names(d)))
cat("Testy diagnostyki OK\n")
