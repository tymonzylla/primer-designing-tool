# Aplikacja Shiny v0.7. Uruchom z folderu projektu: Rscript -e 'shiny::runApp(".", launch.browser=TRUE)'
# Serwery często mają język bez UTF-8, wtedy polskie znaki wyświetlają się jako <U+017A>. Wymuszamy UTF-8.
# UWAGA: nie używaj polskich liter w NAZWACH argumentów (c("Zażółć" = 1)), bo przy takim języku się psują;
# etykiety zapisuj jako wartości: setNames(c("a", "b"), c("Zażółć", "Gęślą")).
# UWAGA 2: nie mieszaj w jednym napisie polskich liter z zapisem \uXXXX ("reakcję (\u00b5l)").
# R przy takim mieszaniu przelicza napis na kodowanie systemu już na etapie wczytywania pliku
# i polskie litery się psują. Znaki specjalne wpisuj wprost: µ, °, ×, ∞.
if (!isTRUE(l10n_info()[["UTF-8"]])) {
  for (loc in c("C.UTF-8", "en_US.UTF-8", "pl_PL.UTF-8"))
    if (nzchar(suppressWarnings(Sys.setlocale("LC_ALL", loc)))) break
}
library(shiny)
source("R/primer_design.R")
source("R/specificity.R")
source("R/narzedzia.R")
source("R/anotacje.R")
source("R/blast.R")
source("R/pcr.R")

styl <- "
@import url('https://fonts.googleapis.com/css2?family=IBM+Plex+Mono&family=IBM+Plex+Sans:wght@400;600&display=swap');
:root{--tlo:#eef2f4;--biel:#fff;--tusz:#12263a;--szary:#5d6f7e;--f:#0b7a75;--r:#b5367a;--ogon:#c0630a;--linia:#d3dde3}
body{background:var(--tlo);color:var(--tusz);font-family:'IBM Plex Sans',system-ui,sans-serif}
.uklad{display:grid;grid-template-columns:340px minmax(0,1fr);gap:28px;max-width:1300px;margin:auto;padding:24px 8px}
/* Bez min-width:0 elementy siatki nie zwężają się poniżej szerokości swojej zawartości
   i na telefonie rozpychają stronę (panel boczny robił się szerszy niż ekran). */
.uklad>*{min-width:0}
@media(max-width:800px){.uklad{grid-template-columns:1fr;gap:18px;padding:16px 12px}}
h1{font-size:28px;font-weight:600;margin:0 0 16px}
.panel,.mapa,.karta{background:var(--biel);border:1px solid var(--linia);border-radius:8px;padding:18px}
.panel{align-self:start}
textarea,.seq{font-family:'IBM Plex Mono',monospace}
summary{display:list-item;cursor:pointer;margin:8px 0 14px;font-weight:600}
.dwa{display:grid;grid-template-columns:minmax(0,1fr) minmax(0,1fr);gap:0 10px;align-items:end}
.panel .shiny-input-container{width:100%!important}
.dwa label{font-size:13px}
.btn-glowny{width:100%;background:var(--tusz);color:#fff;border:0;padding:12px;font-weight:600;margin-top:6px}
#zakladka .shiny-options-group{display:flex}
#zakladka{border:1px solid var(--linia);border-radius:6px;overflow:hidden;margin-bottom:16px}
#zakladka .radio-inline{flex:1;margin:0!important;padding:0!important;text-align:center;position:relative}
#zakladka input{position:absolute;opacity:0}
#zakladka .radio-inline span{display:block;padding:9px 3px;cursor:pointer;font-weight:600;font-size:13px;
  white-space:nowrap;overflow:hidden;text-overflow:ellipsis}
#zakladka input:checked + span{background:var(--tusz);color:#fff}
.przyklad{padding:0;margin:-8px 0 14px;font-size:13px}
.mapa{margin-bottom:20px}.mapa svg{width:100%;height:auto}
/* Na wąskim ekranie mapka ściśnięta do szerokości telefonu ma nieczytelne podpisy,
   więc zamiast skalować ją w dół, pozwalamy przesuwać ją palcem. */
@media(max-width:700px){
  .mapa-przewijana{overflow-x:auto}
  .mapa-przewijana svg{width:640px;max-width:none}
  .zel svg{width:160px}
  /* palec potrzebuje większego celu niż kursor myszy */
  .kopiuj{padding:9px 14px;font-size:13px;margin:4px 6px 0 0}
  .przyciski{gap:8px}
  h1{font-size:24px}
  .seq{font-size:14px}
}
.wiersz-mapy{cursor:pointer}.wiersz-mapy:hover rect{fill:#eef2f4}
.szczegoly{margin-top:14px;border:2px solid var(--tusz)}
.gora{display:flex;justify-content:space-between;align-items:baseline;margin-bottom:10px}
.gora b{font-size:18px}
.starter{border-left:4px solid var(--f);padding-left:10px;margin:10px 0}
.starter.rev{border-color:var(--r)}
.seq{font-size:15px;word-break:break-all}
.ogon{color:var(--ogon);font-weight:600}
.opis{color:var(--szary);font-size:13px}
.kopiuj{border:1px solid var(--linia);background:none;border-radius:4px;font-size:12px;margin-left:8px;padding:2px 8px}
.ok{color:var(--f)}.zle{color:var(--r)}
.kolumny{display:grid;grid-template-columns:minmax(0,1fr) 190px;gap:18px;margin-bottom:14px}
@media(max-width:700px){.kolumny{grid-template-columns:1fr}}
.zel svg{width:190px;max-width:100%}
.widok-seq{overflow-x:auto;background:#f7fafb;border:1px solid var(--linia);border-radius:6px;padding:10px;font-family:'IBM Plex Mono',monospace;font-size:14px;line-height:1.75}
.wiersz{white-space:nowrap}
.nr{display:inline-block;width:52px;margin-right:12px;text-align:right;color:var(--szary);user-select:none}
.zl{border-left:3px solid var(--ogon)}
.k1{background:#dde8ee}.k2{background:var(--f);color:#fff}.k3{background:var(--r);color:#fff}.k4{background:#f4cf5b}
.legenda{font-size:12px;color:var(--szary);margin:8px 0 12px}
.legenda i{display:inline-block;width:12px;height:12px;border-radius:2px;margin:0 4px 0 12px;vertical-align:-2px}
.legenda i:first-child{margin-left:0}
.przyciski{display:flex;flex-wrap:wrap;gap:10px;margin-top:12px}
.chip{display:inline-block;border:1px solid var(--linia);border-radius:12px;padding:2px 10px;margin:3px 6px 3px 0;font-size:13px}
.chip.ok{border-color:var(--f)}.chip.zle{border-color:var(--r);color:var(--r)}
.tab{border-collapse:collapse;font-size:13px;margin:8px 0}
.tab th,.tab td{border-bottom:1px solid var(--linia);padding:4px 12px 4px 0;text-align:left}
.sprawdz-karta{margin-bottom:14px}
.por-wrap{overflow-x:auto;margin-top:14px}
.por{border-collapse:collapse;width:100%;font-size:13px;background:var(--biel);border:1px solid var(--linia);border-radius:8px}
.por th,.por td{padding:7px 10px;text-align:left;border-bottom:1px solid var(--linia);white-space:nowrap}
.por th{cursor:pointer;user-select:none;color:var(--szary);font-weight:600}
.por th:hover{color:var(--tusz)}
.por tbody tr{cursor:pointer}.por tbody tr:hover{background:#f3f7f9}
.por tbody tr.wybrana{background:#e6eef2;font-weight:600}
.por .seq{font-size:12px}
.ograniczenia{margin-top:18px;font-size:12px;color:var(--szary);line-height:1.5}
.uwaga{margin:6px 0;font-size:14px}
.blast{margin-top:14px;border-top:1px solid var(--linia);padding-top:12px}
.blast-czeka{background:#fff8e8;border:1px solid #f0d9a8;border-radius:6px;padding:10px;font-size:13px;margin-top:8px}
.rid{font-family:'IBM Plex Mono',monospace;font-weight:600}
.rysunek{font-family:'IBM Plex Mono',monospace;font-size:13px;line-height:1.35;white-space:pre;overflow-x:auto;
  background:#f7fafb;border:1px solid var(--linia);border-radius:6px;padding:10px;margin:8px 0}
"

skrypt <- "
function kopiuj(b){navigator.clipboard.writeText(b.dataset.seq).then(function(){
  var t=b.dataset.etykieta||b.textContent;b.dataset.etykieta=t;b.textContent='Skopiowano';
  setTimeout(function(){b.textContent=t},1500)})}
function sortuj(th){
  var t=th.closest('table'), i=th.cellIndex, asc=th.dataset.asc!=='1';
  th.dataset.asc=asc?'1':'0';
  var rows=Array.from(t.tBodies[0].rows);
  rows.sort(function(a,b){
    var x=a.cells[i].dataset.v, y=b.cells[i].dataset.v, nx=parseFloat(x), ny=parseFloat(y);
    var c=(!isNaN(nx)&&!isNaN(ny))?nx-ny:x.localeCompare(y);
    return asc?c:-c;});
  rows.forEach(function(r){t.tBodies[0].appendChild(r)});
}
function wybierz(i){
  Shiny.setInputValue('wybor', i, {priority:'event'});
  document.querySelectorAll('.por tbody tr').forEach(function(e){e.classList.toggle('wybrana', e.dataset.para==i)});
  var s=document.getElementById('szczegoly');
  if(s) setTimeout(function(){s.scrollIntoView({behavior:'smooth',block:'start'})},150);
}
"

liczba <- function(id, etykieta, wartosc) numericInput(id, etykieta, wartosc)

wybor_enzymu <- function(id, etykieta)
  selectInput(id, etykieta, width = "100%",
              choices = c("brak" = "", setNames(names(ENZYMY), sprintf("%s (%s)", names(ENZYMY), ENZYMY))))

ui <- fluidPage(
  # Shiny sam dodaje <meta name="viewport">, więc tu go nie powtarzamy
  tags$head(tags$title("Projektant starterów"), tags$style(HTML(styl)), tags$script(HTML(skrypt))),
  div(class = "uklad",
    div(class = "panel",
      h1("Projektant starterów"),
      radioButtons("zakladka", NULL, inline = TRUE,
                   choices = setNames(c("projekt", "sprawdz", "mieszanina"),
                                      c("Projektuj", "Sprawdź własne", "Mieszanina i cykle"))),

      conditionalPanel("input.zakladka == 'projekt'",
        textAreaInput("wejscie", "Sekwencja, FASTA lub numer accession", rows = 6,
                      width = "100%", placeholder = "np. NM_002046"),
        actionLink("przyklad", "Wstaw przykład: ludzki gen GAPDH", class = "przyklad"),
        selectInput("zastosowanie", "Zastosowanie", width = "100%",
                    choices = setNames(c("pcr", "qpcr", "klon"),
                                       c("PCR standardowy (70–1000 pz)", "qPCR, krótki produkt (70–200 pz)",
                                         "Klonowanie, dłuższy produkt (100–3000 pz)"))),
        tags$details(
          tags$summary("Ogony 5′ (klonowanie)"),
          wybor_enzymu("enz_f", "Miejsce enzymu na starterze F"),
          textInput("klamra_f", "Dodatkowe zasady przed miejscem, F (np. CAGTCA)"),
          wybor_enzymu("enz_r", "Miejsce enzymu na starterze R"),
          textInput("klamra_r", "Dodatkowe zasady przed miejscem, R"),
          selectizeInput("enz_pokaz", "Zaznacz na sekwencji miejsca enzymów", multiple = TRUE,
                         choices = names(ENZYMY), width = "100%")),
        tags$details(
          tags$summary("Eksony i izoformy"),
          selectInput("exon_tryb", "Granice eksonów", width = "100%",
                      choices = setNames(c("brak", "miedzy", "na_zlaczu"),
                                         c("Bez ograniczeń", "Granica eksonów między starterami (omija gDNA)",
                                           "Jeden ze starterów obejmuje granicę eksonów"))),
          textInput("zlacza_reczne", "Granice eksonów ręcznie (opcjonalnie)", width = "100%",
                    placeholder = "ostatnia zasada eksonu, np. 150, 310"),
          selectInput("izo_tryb", "Izoformy genu (z NCBI)", width = "100%",
                      choices = setNames(c("brak", "pokaz", "wszystkie"),
                                         c("Nie uwzględniaj", "Pokaż, które izoformy daje para",
                                           "Tylko pary dające produkt w każdej izoformie"))),
          div(class = "opis", "Adnotacje eksonów i izoform pobieram z rekordu NCBI, więc działają po podaniu numeru accession (np. NM_002046).")),
        tags$details(
          tags$summary("Specyficzność"),
          textInput("baza", "Szybkie sprawdzenie we własnej liście (opcjonalnie)", width = "100%",
                    placeholder = "accession po przecinku"),
          div(class = "opis", "Albo pełny BLAST w NCBI, uruchamiany przyciskiem przy wybranej parze:"),
          selectInput("blast_baza", "Baza BLAST", width = "100%",
                      choices = setNames(names(BLAST_BAZY), unname(BLAST_BAZY))),
          selectInput("blast_organizm", "Ogranicz do organizmu", width = "100%",
                      choices = c(setNames(names(BLAST_ORGANIZMY), unname(BLAST_ORGANIZMY)),
                                  setNames("", "bez ograniczenia"))),
          textInput("blast_email", "Twój e-mail (NCBI o to prosi)", width = "100%",
                    placeholder = "nazwa@example.com"),
          div(class = "opis",
              "BLAST uruchamiasz przyciskiem przy wybranej parze. Publiczna kolejka NCBI bywa wolna, ",
              "więc wynik potrafi przyjść po kilkunastu minutach.")),
        tags$details(
          tags$summary("Parametry zaawansowane"),
          div(class = "dwa",
            liczba("prod_min", "Produkt min (pz)", 70), liczba("prod_max", "Produkt max (pz)", 1000),
            liczba("tm_min", "Tm min (°C)", 57), liczba("tm_max", "Tm max (°C)", 63),
            liczba("tm_opt", "Tm optymalna", 60), liczba("tm_roznica", "Maks. różnica Tm", 3),
            liczba("dl_min", "Długość min", 18), liczba("dl_max", "Długość max", 25),
            liczba("dl_opt", "Długość optymalna", 20), liczba("ile", "Liczba par", 10),
            liczba("gc_min", "GC min (%)", 40), liczba("gc_max", "GC max (%)", 60),
            textInput("zakres_f", "Zakres F (od-do)"), textInput("zakres_r", "Zakres R (od-do)")),
          textInput("wlasny_f", "Własny starter F (5'→3')", width = "100%"),
          textInput("wlasny_r", "Własny starter R (5'→3')", width = "100%"),
          checkboxInput("preferuj_3", "Preferuj okolice końca 3'"))),

      conditionalPanel("input.zakladka == 'sprawdz'",
        textAreaInput("szablon2", "Matryca (opcjonalnie): sekwencja lub accession", rows = 4,
                      width = "100%", placeholder = "Podaj, aby znaleźć miejsca przyłączenia"),
        textInput("chk_f", "Starter forward (5'→3')", width = "100%"),
        textInput("chk_r", "Starter reverse (5'→3')", width = "100%")),

      conditionalPanel("input.zakladka == 'mieszanina'",
        div(class = "dwa",
          liczba("v_reakcji", "Objętość reakcji (µl)", 25),
          liczba("n_reakcji", "Liczba reakcji", 8),
          liczba("zapas", "Zapas na straty (%)", 10),
          liczba("cykli", "Liczba cykli", 35)),
        selectInput("polimeraza", "Polimeraza", width = "100%",
                    choices = setNames(names(POLIMERAZY), vapply(POLIMERAZY, function(x) x$nazwa, ""))),
        checkboxInput("pcr_z_pary", "Weź Ta i długość produktu z wybranej pary", TRUE),
        conditionalPanel("!input.pcr_z_pary",
          div(class = "dwa",
            liczba("pcr_ta", "Ta (°C)", 55),
            liczba("pcr_produkt", "Produkt (pz)", 500))),
        tags$details(
          tags$summary("Stężenia składników"),
          uiOutput("pola_skladnikow"))),

      tags$details(
        tags$summary("Warunki reakcji"),
        div(class = "dwa",
          liczba("na", "Na⁺/K⁺ (mM)", 50), liczba("mg", "Mg²⁺ (mM)", 1.5),
          liczba("dntp", "dNTP (mM)", 0.6), liczba("oligo", "Starter (nM)", 50))),

      conditionalPanel("input.zakladka == 'projekt'",
        actionButton("start", "Zaprojektuj startery", class = "btn-glowny")),
      conditionalPanel("input.zakladka == 'sprawdz'",
        actionButton("sprawdz", "Sprawdź startery", class = "btn-glowny"))),

    div(
      conditionalPanel("input.zakladka == 'projekt'", uiOutput("wyniki")),
      conditionalPanel("input.zakladka == 'sprawdz'", uiOutput("sprawdzenie")),
      conditionalPanel("input.zakladka == 'mieszanina'", uiOutput("kalkulator")),
      div(class = "ograniczenia",
        tags$b("Ograniczenia. "),
        "Specyficzność jest sprawdzana tylko w podanej bazie sekwencji, to nie BLAST na całym genomie. ",
        "Dimery i spinki są oceniane uproszczoną metodą, nie termodynamicznie, i tylko dla części startera ",
        "przyłączającej się do matrycy (bez ogona 5′). Przed zamówieniem starterów zweryfikuj je w Primer-BLAST.")))
)

# --- pomocnicze ------------------------------------------------------------------

zakres <- function(x, nazwa) {
  if (!nzchar(trimws(x))) return(NULL)
  if (!grepl("^\\s*[0-9]+\\s*-\\s*[0-9]+\\s*$", x)) stop("Zakres ", nazwa, " wpisz jako od-do, np. 100-400.")
  as.numeric(strsplit(x, "-")[[1]])
}

pusty_na_null <- function(x) if (nzchar(trimws(x))) trimws(x) else NULL

# Silnik umie czytać pliki z dysku, więc w aplikacji dopuszczamy tylko sekwencję lub accession
normalizuj_wejscie <- function(x) {
  x <- trimws(x)
  if (!nzchar(x)) stop("Wklej sekwencję albo wpisz numer accession.")
  if (file.exists(x)) stop("Wpisz sekwencję lub numer accession, nie nazwę pliku.")
  if (grepl(RE_ACCESSION, x) && grepl(RE_GENOMOWE, toupper(x)))
    stop("Podaj accession transkryptu (np. NM_002046), a nie całego chromosomu lub genomu.")
  if (grepl("^[A-Za-z]{1,2}_?[0-9]{5,}(\\.[0-9]+)?$", x)) x <- toupper(x)
  x
}

normalizuj_baze <- function(b) {
  b <- trimws(b)
  if (!nzchar(b)) return(NULL)
  if (file.exists(b) || !grepl("^[A-Za-z0-9_.]+( *, *[A-Za-z0-9_.]+)*$", b))
    stop("W polu specyficzności wpisz numery accession oddzielone przecinkami.")
  b
}

zlacza_z_pola <- function(x) {
  x <- trimws(x)
  if (!nzchar(x)) return(integer(0))
  if (!grepl("^[0-9]+([ ]*[,; ][ ]*[0-9]+)*$", x))
    stop("Granice eksonów wpisz jako liczby oddzielone przecinkami, np. 150, 310.")
  as.integer(strsplit(x, "[,; ]+")[[1]])
}

chip <- function(ok, tekst) span(class = paste("chip", if (ok) "ok" else "zle"), tekst)

tabela_html <- function(d) {
  tags$table(class = "tab",
    tags$thead(tags$tr(lapply(names(d), tags$th))),
    tags$tbody(lapply(seq_len(nrow(d)), function(i)
      tags$tr(lapply(d[i, ], function(v) tags$td(as.character(v)))))))
}

# Mapka: każda para w osobnym wierszu, w skali całej matrycy; kliknięcie wybiera parę
mapka <- function(w, n, zl = integer(0)) {
  X <- function(poz) 20 + 930 * poz / n
  y <- 40 + 28 * (seq_len(nrow(w)) - 1)
  H <- max(y) + 20
  os <- pretty(c(0, n)); os <- os[os <= n]
  podz <- sprintf("<line x1='%.1f' x2='%.1f' y1='20' y2='%d' stroke='#d3dde3'/><text x='%.1f' y='14' font-size='11' text-anchor='middle' fill='#5d6f7e'>%d</text>",
                  X(os), X(os), H, X(os), as.integer(os))
  zlacza_svg <- if (length(zl)) sprintf(paste0("<line x1='%.1f' x2='%.1f' y1='20' y2='%d' stroke='#c0630a' ",
    "stroke-dasharray='3 3' opacity='.8'><title>Granica eksonów po pozycji %d</title></line>"),
    X(zl + 0.5), X(zl + 0.5), as.integer(H), as.integer(zl)) else character(0)
  a <- X(w$start_f); b <- X(w$koniec_r)
  lf <- pmax(930 * nchar(w$forward) / n, 9); lr <- pmax(930 * nchar(w$reverse) / n, 9)
  wiersze <- sprintf(paste0(
    "<g class='wiersz-mapy' onclick='wybierz(%d)'><title>Para %d: %d pz. Kliknij, aby zobaczyć szczegóły</title>",
    "<rect x='20' y='%d' width='930' height='22' fill='transparent'/>",
    "<line x1='20' x2='950' y1='%d' y2='%d' stroke='#d3dde3' stroke-width='2'/>",
    "<line x1='%.1f' x2='%.1f' y1='%d' y2='%d' stroke='#12263a' stroke-width='4'/>",
    "<path d='M%.1f %dh%.1fl6 7h-%.1fz' fill='#0b7a75'/>",
    "<path d='M%.1f %dh-%.1fl-6 -7h%.1fz' fill='#b5367a'/>",
    "<text x='958' y='%d' font-size='12' fill='#12263a'>%d</text></g>"),
    seq_along(y), seq_along(y), as.integer(w$produkt_calk), y - 11, y, y, a, b, y, y,
    a, y - 8, lf, lf + 6, b, y + 8, lr, lr + 6, y + 4, seq_along(y))
  HTML(paste0("<svg viewBox='0 0 980 ", H, "' role='img' aria-label='Położenie par starterów na matrycy'>",
              paste(podz, collapse = ""), paste(zlacza_svg, collapse = ""),
              paste(wiersze, collapse = ""), "</svg>"))
}

# Starter z kolorowym ogonem 5' i przyciskiem kopiowania pełnej sekwencji
starter_ui <- function(nazwa, klasa, ogon, seq, tm, tm_pelny, gc, poz) {
  tm_txt <- if (nzchar(ogon)) sprintf("Tm %.1f °C (z ogonem %.1f °C)", tm, tm_pelny) else sprintf("Tm %.1f °C", tm)
  div(class = paste("starter", klasa),
    div(class = "opis", nazwa, tags$button("Kopiuj", class = "kopiuj", type = "button",
                                           `data-seq` = paste0(ogon, seq), onclick = "kopiuj(this)")),
    div(class = "seq", "5'-", span(class = "ogon", ogon), seq, "-3'"),
    div(class = "opis", sprintf("%s, GC %.1f%%, %d nt, %s", tm_txt, gc, nchar(seq), poz)))
}

# Gdy nie ma żadnej pary: pokazujemy, na którym warunku odpadli kandydaci, i co poluzować.
lejek <- function(d) {
  if (is.null(d)) return(NULL)
  wiersz <- function(etykieta, ile) tags$tr(tags$td(etykieta), tags$td(ile))
  et <- function(x, k) if (is.null(x) || is.na(x[k])) 0L else as.integer(x[k])
  tabela <- tags$table(class = "tab",
    tags$thead(tags$tr(tags$th("Etap"), tags$th("Ile zostało"))),
    tags$tbody(
      wiersz("Możliwe startery F (wszystkie odcinki)", et(d$F, "wszystkie")),
      wiersz("F po warunku GC", et(d$F, "po_gc")),
      wiersz("F po odrzuceniu powtórzeń (5 takich samych zasad)", et(d$F, "po_powtorzeniach")),
      wiersz("F po warunku na końcu 3'", et(d$F, "po_koncu_3")),
      wiersz("F po warunku Tm", et(d$F, "po_tm")),
      wiersz("Startery R po wszystkich warunkach", et(d$R, "po_tm")),
      if (isTRUE(d$tryb_izo)) wiersz("Startery F obecne we wszystkich izoformach", d$F_w_izoformach),
      if (isTRUE(d$tryb_izo)) wiersz("Startery R obecne we wszystkich izoformach", d$R_w_izoformach),
      wiersz("Pary mieszczące się w długości produktu", d$par_po_dlugosci),
      wiersz("Pary po warunku różnicy Tm", d$par_po_tm),
      wiersz("Pary po warunku granic eksonów", d$par_po_eksonach),
      wiersz("Pary z dobrymi pojedynczymi starterami (bez spinek i self-dimerów)", d$par_po_pojedynczych),
      if (isTRUE(d$tryb_izo)) wiersz("Pary dające produkt we wszystkich izoformach", d$par_po_izoformach),
      wiersz("Pary bez dimeru F+R", d$par_po_strukturach)))
  rada <- if (et(d$F, "po_gc") == 0 || et(d$R, "po_gc") == 0)
      "Wszystko odpadło na zawartości GC — poszerz zakres GC min/max."
    else if (et(d$F, "po_tm") == 0 || et(d$R, "po_tm") == 0)
      "Wszystko odpadło na temperaturze topnienia — poszerz zakres Tm min/max albo zakres długości startera."
    else if (d$par_po_dlugosci == 0)
      "Startery są, ale żadna para nie mieści się w podanej długości produktu — poszerz zakres produktu."
    else if (d$par_po_tm == 0)
      "Pary są, ale różnią się za bardzo temperaturą topnienia — zwiększ maksymalną różnicę Tm."
    else if (d$par_po_eksonach == 0)
      "Pary odpadły na warunku granic eksonów — zmień tryb eksonów na „Bez ograniczeń”."
    else if (isTRUE(d$tryb_izo) && isTRUE(d$par_po_izoformach == 0))
      "Pary odpadły na warunku izoform — wybierz „Pokaż, które izoformy daje para” zamiast wymagania produktu w każdej."
    else "Pary odpadły na dimerach lub spinkach — spróbuj innego fragmentu matrycy albo innej długości produktu."
  div(tags$details(tags$summary("Dlaczego nic nie znaleziono?"), tabela), div(class = "uwaga", rada))
}

rysunek_html <- function(linie, podpis = NULL) tagList(
  div(class = "rysunek", paste(linie, collapse = "\n")),
  if (!is.null(podpis)) div(class = "opis", podpis))

# Rysunki sklejeń dla jednego startera: spinka i self-dimer
rysunki_startera <- function(seq) {
  wynik <- list()
  sp <- najlepsza_spinka(seq)
  if (!is.null(sp))
    wynik[[length(wynik) + 1]] <- tags$details(
      tags$summary(sprintf("Pokaż spinkę (trzon %d par, pętla %d nt)", sp$dlugosc, sp$petla)),
      rysunek_html(rysuj_spinke(seq, sp),
        "Starter zwija się sam na siebie. Zwinięty nie przyłącza się do matrycy, więc reakcja idzie słabiej."))
  d <- najlepszy_dimer(seq, seq)
  if (d$ciag >= 4)
    wynik[[length(wynik) + 1]] <- tags$details(
      tags$summary(sprintf("Pokaż self-dimer (najdłuższy ciąg %d par, razem %d)", d$ciag, d$pary)),
      rysunek_html(rysuj_dimer(seq, seq, d$przesuniecie),
        "Dwie kopie tego samego startera sklejają się ze sobą zamiast z matrycą."))
  wynik
}

czas_mmss <- function(sek) sprintf("%d:%02d", sek %/% 60, sek %% 60)

# Panel BLAST przy wybranej parze: przycisk, stan oczekiwania albo wynik
blast_ui <- function(st, teraz) {
  naglowek <- div(class = "opis", tags$b("Specyficzność przez BLAST (NCBI)"))
  if (is.null(st)) return(div(class = "blast", naglowek,
    div(class = "przyciski",
      actionButton("blast_start", "Sprawdź tę parę w BLAST", class = "kopiuj"),
      actionButton("blast_wznow", "Mam już RID, sprawdź wynik", class = "kopiuj"))))

  if (!is.null(st$blad))
    return(div(class = "blast", naglowek, div(class = "uwaga zle", st$blad),
      div(class = "przyciski", actionButton("blast_reset", "Spróbuj jeszcze raz", class = "kopiuj"))))

  if (is.null(st$wynik)) {
    czeka <- as.integer(difftime(teraz, st$start, units = "secs"))
    return(div(class = "blast", naglowek,
      div(class = "blast-czeka",
        sprintf("Zapytanie w kolejce NCBI od %s. ", czas_mmss(czeka)),
        "Publiczna kolejka bywa wolna i potrafi to potrwać kilkanaście minut. ",
        "Możesz w tym czasie korzystać z aplikacji — sprawdzam co minutę. ",
        tags$br(), "Numer zapytania (RID): ", span(class = "rid", st$rid),
        tags$br(), "Jeśli zamkniesz kartę, wróć tu i wpisz ten numer, żeby odebrać wynik."),
      div(class = "przyciski", actionButton("blast_reset", "Przerwij", class = "kopiuj"))))
  }

  w <- st$wynik
  naglowki <- div(class = "opis", sprintf("Para: F %s / R %s. RID %s.", st$forward, st$reverse, st$rid))
  tresc <- if (!nrow(w)) div(class = "uwaga ok", podsumuj_blast(w))
    else tagList(div(class = "uwaga zle", podsumuj_blast(w)),
                 tabela_html(setNames(head(w, 25)[, c("sekwencja", "startery", "produkt_pz", "niedop")],
                                      c("Sekwencja", "Startery", "Produkt (pz)", "Niedopasowania"))),
                 if (nrow(w) > 25) div(class = "opis", sprintf("Pokazuję 25 z %d.", nrow(w))))
  div(class = "blast", naglowek, naglowki, tresc,
      div(class = "opis", st$uwaga_zakres),
      div(class = "przyciski", actionButton("blast_reset", "Sprawdź inną parę", class = "kopiuj")))
}

# Gdzie względem granic eksonów leży para (zl = pozycje ostatnich zasad eksonów)
opis_zlacz <- function(x, zl) {
  if (!length(zl)) return(NULL)
  koniec_f <- x$start_f + nchar(x$forward) - 1L
  start_r <- x$koniec_r - nchar(x$reverse) + 1L
  miedzy <- sum(zl >= koniec_f & zl <= start_r - 1L)
  w_f <- any(zl >= x$start_f & zl <= koniec_f - 1L)
  w_r <- any(zl >= start_r & zl <= x$koniec_r - 1L)
  if (!miedzy && !w_f && !w_r)
    return(div(class = "uwaga zle", "Produkt nie obejmuje granicy eksonów, więc ta para amplifikuje też gDNA."))
  tekst <- c(if (miedzy) sprintf("granice eksonów między starterami: %d", miedzy),
             if (w_f) "starter F obejmuje granicę eksonów", if (w_r) "starter R obejmuje granicę eksonów")
  div(class = "uwaga ok", paste0(toupper(substring(tekst[1], 1, 1)), substring(paste(tekst, collapse = "; "), 2)))
}

opis_izo <- function(x, pelny = FALSE) {
  if (is.null(x$izo_ile)) return(NULL)
  wszystkie <- x$izo_ile == x$izo_razem
  glowny <- div(class = paste("uwaga", if (wszystkie) "ok" else "zle"),
                sprintf("Izoformy: produkt w %d z %d", x$izo_ile, x$izo_razem))
  if (!pelny) return(glowny)
  kawalki <- strsplit(x$izo_opis, "; ", fixed = TRUE)[[1]]
  d <- data.frame(Transkrypt = sub(": .*$", "", kawalki), Produkt = sub("^.*?: ", "", kawalki))
  tagList(glowny, tabela_html(d))
}

# Sortowalna tabela porównawcza wszystkich par; kliknięcie nagłówka sortuje, kliknięcie wiersza wybiera parę
tabela_porownawcza <- function(w, zl = integer(0)) {
  kol <- list(
    list("Para", function(x, i) i), list("Produkt (pz)", function(x, i) x$produkt_calk),
    list("Forward", function(x, i) x$forward_pelny), list("Reverse", function(x, i) x$reverse_pelny),
    list("Tm F", function(x, i) x$tm_f), list("Tm R", function(x, i) x$tm_r),
    list("ΔTm", function(x, i) round(abs(x$tm_f - x$tm_r), 1)),
    list("GC F (%)", function(x, i) x$gc_f), list("GC R (%)", function(x, i) x$gc_r),
    list("Ta", function(x, i) x$ta))
  if (length(zl)) kol <- c(kol, list(list("Granice eksonów",
    function(x, i) sum(zl >= x$start_f & zl < x$koniec_r))))
  if (!is.null(w$izo_ile)) kol <- c(kol, list(list("Izoformy", function(x, i) sprintf("%d/%d", x$izo_ile, x$izo_razem))))
  if (!is.null(w$uboczne)) kol <- c(kol, list(list("Uboczne", function(x, i) x$uboczne)))
  naglowek <- tags$tr(lapply(kol, function(k) tags$th(k[[1]], onclick = "sortuj(this)")))
  wiersze <- lapply(seq_len(nrow(w)), function(i) {
    x <- w[i, ]
    tags$tr(`data-para` = i, class = if (i == 1) "wybrana" else NULL, onclick = sprintf("wybierz(%d)", i),
      lapply(kol, function(k) { v <- k[[2]](x, i)
        tags$td(`data-v` = as.character(v), class = if (is.character(v)) "seq" else NULL, as.character(v)) }))
  })
  div(class = "por-wrap", tags$table(class = "por", tags$thead(naglowek), tags$tbody(wiersze)))
}

legenda <- HTML(paste0("<div class='legenda'><i style='background:#0b7a75'></i>forward",
  "<i style='background:#b5367a'></i>reverse (zaznaczony na nici +)",
  "<i style='background:#dde8ee'></i>produkt<i style='background:#f4cf5b'></i>miejsce enzymu",
  "<i style='background:#fff;border-left:3px solid #c0630a;border-radius:0'></i>granica eksonów</div>"))

# --- serwer ----------------------------------------------------------------------

server <- function(input, output, session) {
  observeEvent(input$przyklad, updateTextAreaInput(session, "wejscie", value = "NM_002046"))
  observeEvent(input$zastosowanie, {
    z <- switch(input$zastosowanie, qpcr = c(70, 200), klon = c(100, 3000), c(70, 1000))
    updateNumericInput(session, "prod_min", value = z[1])
    updateNumericInput(session, "prod_max", value = z[2])
  })

  warunki <- function() {
    w <- list(na = input$na, mg = input$mg, dntp = input$dntp, oligo = input$oligo)
    if (anyNA(unlist(w)) || any(unlist(w) < 0) || w$oligo <= 0)
      stop("Warunki reakcji muszą być liczbami dodatnimi (stężenie startera) lub nieujemnymi.")
    w
  }

  sel <- reactiveVal(1L)
  observeEvent(input$wybor, sel(as.integer(input$wybor)))

  # --- BLAST: stan trzymamy w jednym obiekcie, bo zapytanie żyje dłużej niż jedno kliknięcie
  blast <- reactiveVal(NULL)
  zegar_teraz <- function() { zegar(); Sys.time() }
  zegar <- reactiveTimer(5000)       # tylko do odliczania na ekranie
  observeEvent(input$blast_reset, blast(NULL))

  zacznij_blast <- function(rid = NULL) {
    r <- wynik()
    if (is.null(r) || !is.null(r$blad) || !nrow(r$w)) return()
    i <- min(sel(), nrow(r$w)); x <- r$w[i, ]
    st <- list(rid = rid, start = Sys.time(), ostatnie = Sys.time() - 120,
               forward = x$forward, reverse = x$reverse,
               dl_f = nchar(x$forward), dl_r = nchar(x$reverse), produkt = x$produkt_pz,
               akcesja = r$akcesja, baza = input$blast_baza, wynik = NULL, blad = NULL,
               uwaga_zakres = sprintf(paste("Przeszukano bazę %s%s. Trafienie liczy się jako miejsce startu,",
                                            "gdy dopasowanie obejmuje koniec 3' startera i ma najwyżej 3 niedopasowania;",
                                            "ich rozmieszczenia tabela BLAST nie podaje, więc tego nie sprawdzamy."),
                                      BLAST_BAZY[[input$blast_baza]],
                                      if (nzchar(input$blast_organizm))
                                        paste0(", organizm: ", BLAST_ORGANIZMY[[input$blast_organizm]]) else ""))
    if (is.null(rid)) {
      st <- tryCatch({
        o <- blast_wyslij(x$forward, x$reverse, input$blast_baza, input$blast_organizm, input$blast_email)
        modifyList(st, list(rid = o$rid))
      }, error = function(e) modifyList(st, list(blad = conditionMessage(e))))
    }
    blast(st)
  }
  observeEvent(input$blast_start, zacznij_blast())
  observeEvent(input$blast_wznow, showModal(modalDialog(
    title = "Odbierz wynik wcześniejszego zapytania",
    textInput("blast_rid", "Numer zapytania (RID)", placeholder = "np. JSP7ZE0X016"),
    footer = tagList(modalButton("Anuluj"), actionButton("blast_rid_ok", "Sprawdź")))))
  observeEvent(input$blast_rid_ok, {
    removeModal()
    rid <- toupper(trimws(input$blast_rid))
    if (grepl("^[A-Z0-9_-]{5,}$", rid)) zacznij_blast(rid)
  })

  # Odpytywanie: NCBI prosi, by nie pytać o ten sam RID częściej niż raz na minutę
  observe({
    zegar()
    st <- isolate(blast())
    if (is.null(st) || !is.null(st$blad) || !is.null(st$wynik) || is.null(st$rid)) return()
    if (as.numeric(difftime(Sys.time(), st$ostatnie, units = "secs")) < BLAST_ODSTEP_S) return()
    st$ostatnie <- Sys.time()
    blast(st)
    nowy <- tryCatch({
      status <- blast_status(st$rid)
      if (status == "WAITING") st
      else if (status == "READY") {
        d <- parsuj_tabular(blast_wyniki_tekst(st$rid))
        w <- produkty_blast(d, st$dl_f, st$dl_r)
        modifyList(st, list(wynik = odsiej_zamierzony(w, st$akcesja, st$produkt)))
      }
      else if (status == "UNKNOWN")
        modifyList(st, list(blad = paste0("NCBI nie zna już zapytania ", st$rid,
                                          ". Wyniki są przechowywane ograniczony czas — wyślij je jeszcze raz.")))
      else modifyList(st, list(blad = paste0("BLAST zakończył się błędem (status ", status, ").")))
    }, error = function(e) modifyList(st, list(blad = paste0("Nie udało się odpytać NCBI: ", conditionMessage(e)))))
    blast(nowy)
  })

  # --- projektowanie
  wynik <- eventReactive(input$start, {
    withProgress(message = "Szukam starterów…", tryCatch({
      wej <- normalizuj_wejscie(input$wejscie)
      pola <- c("tm_min", "tm_opt", "tm_max", "tm_roznica", "dl_min", "dl_opt", "dl_max",
                "gc_min", "gc_max", "ile")
      p <- setNames(lapply(pola, function(id) input[[id]]), pola)
      p$produkt <- c(input$prod_min, input$prod_max)
      if (anyNA(unlist(p))) stop("Uzupełnij wszystkie parametry liczbowe.")
      p <- c(p, warunki(), list(zakres_f = zakres(input$zakres_f, "F"), zakres_r = zakres(input$zakres_r, "R"),
                                wlasny_f = pusty_na_null(input$wlasny_f), wlasny_r = pusty_na_null(input$wlasny_r),
                                preferuj_3 = input$preferuj_3))
      ogon_f <- zbuduj_ogon(input$enz_f, input$klamra_f)
      ogon_r <- zbuduj_ogon(input$enz_r, input$klamra_r)
      tr <- wczytaj_transkrypt(wej)
      szablon <- tr$seq
      if (nchar(szablon) > 20000) stop("Sekwencja może mieć najwyżej 20 000 pz.")
      if (p$ile < 1 || p$ile > 30) stop("Liczba par musi być od 1 do 30.")
      baza <- normalizuj_baze(input$baza)

      # Granice eksonów: z adnotacji rekordu NCBI plus wpisane ręcznie
      reczne <- zlacza_z_pola(input$zlacza_reczne)
      if (any(reczne < 1 | reczne >= nchar(szablon)))
        stop("Granica eksonów musi leżeć w zakresie 1 do ", nchar(szablon) - 1, ".")
      zl <- sort(unique(c(tr$zlacza, reczne)))
      if (input$exon_tryb != "brak" && !length(zl))
        stop("Ten rekord nie ma adnotacji eksonów. Wpisz granice eksonów ręcznie albo wyłącz to ograniczenie.")

      # Izoformy genu z NCBI
      inne <- list(); izo <- NULL
      if (input$izo_tryb != "brak") {
        if (is.na(tr$geneid)) stop("Izoformy pobieram dla numeru accession z adnotacją genu (np. NM_002046).")
        inne <- tryCatch(pobierz_izoformy(tr$geneid), error = function(e)
          stop("Nie udało się pobrać izoform z NCBI. Spróbuj ponownie za chwilę.", call. = FALSE))
        izo <- sekwencje_izoform(tr, inne)
        if (length(izo) < 2) stop("NCBI nie zwróciło innych izoform tego genu.")
      }
      p <- c(p, list(zlacza = zl, exon_tryb = input$exon_tryb, izoformy = izo,
                     izo_tryb = if (!is.null(izo) && input$izo_tryb == "wszystkie") "wszystkie" else "brak"))
      uwaga <- "Brak par spełniających kryteria."
      w <- withCallingHandlers(
        if (is.null(baza)) do.call(zaprojektuj_startery, c(list(szablon), p))
        else do.call(zaprojektuj_specyficzne, c(list(szablon, baza), p)),
        message = function(m) { uwaga <<- conditionMessage(m); invokeRestart("muffleMessage") })
      if (nrow(w)) w <- dodaj_ogony(w, ogon_f, ogon_r, p)
      enz <- unique(c(input$enz_f, input$enz_r)); enz <- enz[nzchar(enz)]
      list(w = w, szablon = szablon, n = nchar(szablon), uwaga = uwaga, enz = enz, zl = zl,
           akcesja = tr$nazwa, diag = attr(w, "diagnostyka"),
           izo = if (!is.null(izo)) tabela_izoform(tr, inne))
    }, error = function(e) {
      tekst <- conditionMessage(e)
      if (grepl("cannot open", tekst))
        tekst <- "Nie udało się pobrać danych z NCBI. Sprawdź numer accession i internet."
      list(blad = tekst)
    }))
  })
  observeEvent(wynik(), sel(1L))

  output$wyniki <- renderUI({
    if (input$start == 0) return(div(class = "panel",
      "Podaj sekwencję i kliknij „Zaprojektuj startery”. Tu pojawi się mapka, szczegóły wybranej pary i lista par."))
    r <- wynik()
    if (!is.null(r$blad)) return(div(class = "panel zle", r$blad))
    if (!nrow(r$w)) return(div(class = "panel", div(class = "uwaga zle", r$uwaga), lejek(r$diag)))
    tagList(
      div(class = "mapa mapa-przewijana",
        div(class = "opis", paste("Matryca:", r$n, "pz. Kliknij wiersz, aby zobaczyć szczegóły pary.",
                                  if (length(r$zl)) "Pomarańczowe linie to granice eksonów.")),
        mapka(r$w, r$n, r$zl)),
      if (!is.null(r$izo)) div(class = "mapa",
        tags$b(sprintf("Izoformy genu (%d)", nrow(r$izo))), tabela_html(r$izo)),
      downloadButton("csv", "Pobierz wszystkie pary (CSV)"),
      tabela_porownawcza(r$w, r$zl),
      uiOutput("szczegoly"))
  })

  output$szczegoly <- renderUI({
    r <- wynik()
    req(is.null(r$blad), nrow(r$w) > 0)
    i <- min(sel(), nrow(r$w)); x <- r$w[i, ]
    amplikon <- substr(r$szablon, x$start_f, x$koniec_r)
    ciecia <- ciecia_enzymow(amplikon)
    pokaz <- union(r$enz, input$enz_pokaz)
    ostrz <- lapply(r$enz, function(e)
      if (ciecia[[e]] > 0)
        div(class = "uwaga zle", sprintf("%s tnie wewnątrz produktu (%d razy). Do klonowania tym enzymem wybierz inną parę lub enzym.", e, ciecia[[e]]))
      else div(class = "uwaga ok", sprintf("%s nie tnie wewnątrz produktu.", e)))
    rozmiar <- if (x$produkt_calk != x$produkt_pz)
      sprintf("produkt %d pz (z ogonami %d pz)", x$produkt_pz, x$produkt_calk) else sprintf("produkt %d pz", x$produkt_pz)
    div(class = "karta szczegoly",
      div(class = "gora", tags$b(sprintf("Wybrana para: %d", i)), span(rozmiar)),
      if (!is.null(x$uboczne))
        (if (x$uboczne == 0) div(class = "uwaga ok", "Brak produktów ubocznych w podanej liście sekwencji")
         else div(class = "uwaga zle", sprintf("Produkty uboczne w podanej liście: %d. %s", x$uboczne, x$gdzie))),
      div(class = "kolumny",
        div(
          starter_ui("Forward", "", x$ogon_f, x$forward, x$tm_f, x$tm_f_pelny, x$gc_f, paste("od pozycji", x$start_f)),
          starter_ui("Reverse", "rev", x$ogon_r, x$reverse, x$tm_r, x$tm_r_pelny, x$gc_r, paste("do pozycji", x$koniec_r)),
          div(class = "opis", sprintf("Orientacyjna temperatura przyłączania Ta ≈ %.1f °C (niższe Tm − 5 °C)", x$ta)),
          ostrz,
          opis_zlacz(x, r$zl), opis_izo(x, pelny = TRUE),
          div(class = "uwaga",
              tags$b("Tną raz w produkcie: "), paste(c(names(ciecia)[ciecia == 1], if (!any(ciecia == 1)) "żaden"), collapse = ", ")),
          div(class = "uwaga",
              tags$b("Nie tną: "), paste(c(names(ciecia)[ciecia == 0], if (!any(ciecia == 0)) "żaden"), collapse = ", "))),
        div(class = "zel", HTML(zel_svg(x$produkt_calk)),
            div(class = "opis", "Wirtualny żel: drabina i prążek produktu"))),
      HTML(widok_sekwencji(r$szablon, x, enzymy = pokaz, zlacza = r$zl)), legenda,
      div(class = "przyciski",
        tags$button("Kopiuj sekwencję produktu", class = "kopiuj", type = "button", onclick = "kopiuj(this)",
                    `data-seq` = sekwencja_produktu(r$szablon, x)),
        downloadButton("zamowienie", "Pobierz do zamówienia (CSV)")),
      blast_ui(blast(), zegar_teraz()))
  })

  output$csv <- downloadHandler("wyniki.csv",
    function(plik) write.csv(wynik()$w, plik, row.names = FALSE))

  output$zamowienie <- downloadHandler(
    filename = function() sprintf("startery_para%d.csv", min(sel(), nrow(wynik()$w))),
    content = function(plik) {
      r <- wynik(); i <- min(sel(), nrow(r$w)); x <- r$w[i, ]
      pelne <- c(x$forward_pelny, x$reverse_pelny)
      write.csv(data.frame(nazwa = sprintf("Para%d_%s", i, c("F", "R")), sekwencja_5_3 = pelne,
                           dlugosc_nt = nchar(pelne), tm_czesci_przyl_C = c(x$tm_f, x$tm_r)),
                plik, row.names = FALSE)
    })

  # --- kalkulator mieszaniny i cykli
  SK <- domyslne_skladniki()

  output$pola_skladnikow <- renderUI({
    lapply(seq_len(nrow(SK)), function(i) {
      tagList(
        div(class = "opis", SK$nazwa[i]),
        div(class = "dwa",
          numericInput(paste0("sk_wyj_", i), paste("wyjściowe", SK$jedn_wyj[i]), SK$wyjsciowe[i]),
          numericInput(paste0("sk_kon_", i),
                       paste(if (SK$tryb[i] == "ilosc") "na reakcję" else "końcowe", SK$jedn_konc[i]),
                       SK$koncowe[i])))
    })
  })

  kalkulacja <- reactive({
    tryCatch({
      sk <- SK
      for (i in seq_len(nrow(sk))) {
        w <- input[[paste0("sk_wyj_", i)]]; k <- input[[paste0("sk_kon_", i)]]
        if (!is.null(w)) sk$wyjsciowe[i] <- w
        if (!is.null(k)) sk$koncowe[i] <- k
      }
      m <- mieszanina(sk, input$v_reakcji, input$n_reakcji, input$zapas)
      r <- wynik_bezpieczny()
      z_pary <- isTRUE(input$pcr_z_pary) && !is.null(r)
      ta <- if (z_pary) r$ta else input$pcr_ta
      produkt <- if (z_pary) r$produkt else input$pcr_produkt
      if (is.null(ta) || is.null(produkt)) stop("Podaj Ta i długość produktu.")
      list(m = m, prog = program_cykli(ta, produkt, input$polimeraza, input$cykli),
           czas = czas_programu_min(produkt, input$polimeraza, input$cykli),
           ta = ta, produkt = produkt, z_pary = z_pary, para = if (z_pary) r$i else NA_integer_)
    }, error = function(e) list(blad = conditionMessage(e)))
  })

  # dane wybranej pary, jeśli są; NULL gdy jeszcze nie projektowano
  wynik_bezpieczny <- reactive({
    if (input$start == 0) return(NULL)
    r <- wynik()
    if (!is.null(r$blad) || !nrow(r$w)) return(NULL)
    i <- min(sel(), nrow(r$w))
    list(ta = r$w$ta[i], produkt = r$w$produkt_calk[i], i = i)
  })

  output$kalkulator <- renderUI({
    k <- kalkulacja()
    if (!is.null(k$blad)) return(div(class = "panel zle", k$blad))
    m <- k$m
    liczby <- function(x) formatC(x, format = "f", digits = 2)
    wiersze <- lapply(seq_len(nrow(m$tabela)), function(i) {
      osobno <- m$tabela$nazwa[i] %in% m$osobno
      tags$tr(
        tags$td(m$tabela$nazwa[i]),
        tags$td(liczby(m$tabela$objetosc[i])),
        tags$td(if (osobno) "—" else liczby(m$tabela$na_mieszanine[i])))
    })
    div(
      div(class = "mapa",
        tags$b("Mieszanina reakcyjna"),
        div(class = "opis", sprintf(
          "%s reakcji po %s µl, zapas %s%%, czyli mieszanina na %s reakcji.",
          m$n_reakcji, m$v_reakcji, m$zapas_proc, formatC(m$mnoznik, format = "f", digits = 1))),
        if (m$za_duzo) div(class = "uwaga zle", sprintf(
          "Składniki zajmują %s µl, czyli więcej niż cała reakcja (%s µl). Zwiększ objętość reakcji albo zmniejsz stężenia.",
          liczby(m$suma_skladnikow), m$v_reakcji)),
        tags$table(class = "tab",
          tags$thead(tags$tr(tags$th("Składnik"), tags$th("Na 1 reakcję (µl)"),
                             tags$th("Na mieszaninę (µl)"))),
          tags$tbody(wiersze)),
        if (length(m$osobno))
          div(class = "opis", paste0(paste(m$osobno, collapse = ", "),
            " dodaj osobno do każdej probówki, dlatego nie liczy się do wspólnej mieszaniny.")),
        div(class = "przyciski",
          tags$button("Kopiuj mieszaninę", class = "kopiuj", type = "button", onclick = "kopiuj(this)",
            `data-seq` = paste(c(sprintf("Mieszanina PCR: %d reakcji po %s ul (zapas %s%%)",
                                         m$n_reakcji, m$v_reakcji, m$zapas_proc),
              sprintf("%s: %s ul na reakcje, %s ul na mieszanine", m$tabela$nazwa,
                      liczby(m$tabela$objetosc),
                      ifelse(m$tabela$nazwa %in% m$osobno, "-", liczby(m$tabela$na_mieszanine)))),
              collapse = "\n")))),

      div(class = "mapa",
        tags$b("Program cykli"),
        div(class = "opis", if (k$z_pary)
          sprintf("Ta %.1f °C i produkt %d pz z wybranej pary %d.", k$ta, as.integer(k$produkt), k$para)
          else sprintf("Ta %.1f °C i produkt %d pz wpisane ręcznie.", k$ta, as.integer(k$produkt))),
        tags$table(class = "tab",
          tags$thead(tags$tr(tags$th("Etap"), tags$th("Temperatura (°C)"), tags$th("Czas"), tags$th("Cykle"))),
          tags$tbody(lapply(seq_len(nrow(k$prog)), function(i) tags$tr(
            tags$td(k$prog$etap[i]), tags$td(k$prog$temperatura[i]),
            tags$td(k$prog$czas[i]), tags$td(k$prog$cykle[i]))))),
        div(class = "opis", sprintf("Szacowany czas programu: około %d minut (bez czasu na zmiany temperatury).",
                                    round(k$czas))),
        div(class = "uwaga zle", tags$b("To są wyliczenia, nie protokół producenta. "),
            "Czasy, temperatury i stężenia sprawdź w instrukcji swojej polimerazy — ",
            "różne zestawy wymagają innych warunków.")))
  })

  # --- sprawdzanie własnych starterów
  sprawdzenie <- eventReactive(input$sprawdz, {
    tryCatch({
      p <- warunki()
      f <- if (nzchar(trimws(input$chk_f))) czysc_starter(input$chk_f, "forward")
      r <- if (nzchar(trimws(input$chk_r))) czysc_starter(input$chk_r, "reverse")
      if (is.null(f) && is.null(r)) stop("Wpisz co najmniej jeden starter.")
      szablon <- NULL
      if (nzchar(trimws(input$szablon2))) {
        szablon <- wczytaj_sekwencje(normalizuj_wejscie(input$szablon2))
        if (nchar(szablon) > 20000) stop("Sekwencja może mieć najwyżej 20 000 pz.")
      }
      opisz <- function(nazwa, s) if (!is.null(s))
        list(nazwa = nazwa, a = analiza_startera(s, p), traf = if (!is.null(szablon)) dopasowania(s, szablon))
      st <- Filter(Negate(is.null), list(opisz("Forward", f), opisz("Reverse", r)))
      para <- NULL
      if (!is.null(f) && !is.null(r)) {
        af <- st[[1]]$a; ar <- st[[2]]$a
        rys <- najlepszy_dimer(f, r)
        rys$linie <- rysuj_dimer(f, r, rys$przesuniecie)
        para <- list(dtm = abs(af$tm - ar$tm), ta = min(af$tm, ar$tm) - 5, rys = rys,
                     dimer = max_komplementarnosc(f, r), dimer3 = max_komplementarnosc(f, r, TRUE),
                     produkty = if (!is.null(szablon)) produkty_pary(st[[1]]$traf, st[[2]]$traf, nchar(f), nchar(r)))
      }
      list(startery = st, para = para, ma_szablon = !is.null(szablon))
    }, error = function(e) {
      tekst <- conditionMessage(e)
      if (grepl("cannot open", tekst)) tekst <- "Nie udało się pobrać danych z NCBI. Sprawdź numer accession i internet."
      list(blad = tekst)
    })
  })

  output$sprawdzenie <- renderUI({
    if (input$sprawdz == 0) return(div(class = "panel",
      "Wpisz jeden lub dwa startery i kliknij „Sprawdź startery”. Pokażę Tm, GC, spinki, dimery, a po podaniu matrycy także miejsca przyłączenia i produkt."))
    r <- sprawdzenie()
    if (!is.null(r$blad)) return(div(class = "panel zle", r$blad))
    tagList(
      lapply(r$startery, function(s) {
        a <- s$a
        zle_dimer <- a$dimer >= 8 || a$dimer3 >= 4
        traf <- if (!r$ma_szablon) NULL else if (!nrow(s$traf)) div(class = "uwaga zle",
          "Nie znaleziono miejsca przyłączenia w matrycy (do 3 niedopasowań).")
        else tabela_html(data.frame(
          Pozycja = sprintf("%d–%d", s$traf$poz, s$traf$poz + a$dl - 1L)[seq_len(min(8, nrow(s$traf)))],
          Orientacja = ifelse(s$traf$nic == "+", "jak forward (nić +)", "jak reverse (nić −)")[seq_len(min(8, nrow(s$traf)))],
          Niedopasowania = s$traf$niedop[seq_len(min(8, nrow(s$traf)))], check.names = FALSE))
        div(class = "karta sprawdz-karta",
          div(class = "gora", tags$b(s$nazwa), span(sprintf("%d nt", a$dl))),
          div(class = "seq", paste0("5'-", a$seq, "-3'")),
          div(chip(a$dl >= 18 && a$dl <= 25, sprintf("długość %d nt", a$dl)),
              chip(a$gc >= 40 && a$gc <= 60, sprintf("GC %.1f%%", a$gc)),
              chip(a$tm >= 55 && a$tm <= 65, sprintf("Tm %.1f °C", a$tm)),
              chip(a$klamra, if (a$klamra) "G/C na końcu 3′" else "brak G/C na końcu 3′"),
              chip(!a$spinka, if (a$spinka) "możliwa spinka" else "brak spinek"),
              chip(!zle_dimer, if (zle_dimer) "możliwy self-dimer" else "brak self-dimeru")),
          rysunki_startera(a$seq),
          traf)
      }),
      if (!is.null(r$para)) {
        pa <- r$para
        zle_c <- pa$dimer >= 8 || pa$dimer3 >= 4
        div(class = "karta sprawdz-karta",
          div(class = "gora", tags$b("Para")),
          div(chip(pa$dtm <= 3, sprintf("różnica Tm %.1f °C", pa$dtm)),
              chip(!zle_c, if (zle_c) "możliwy dimer F+R" else "brak dimeru F+R"),
              chip(TRUE, sprintf("Ta ≈ %.1f °C", pa$ta))),
          if (!is.null(pa$rys) && pa$rys$ciag >= 4) tags$details(
            tags$summary(sprintf("Pokaż sklejenie F z R (najdłuższy ciąg %d par, razem %d)",
                                 pa$rys$ciag, pa$rys$pary)),
            rysunek_html(pa$rys$linie,
              "Startery sklejają się ze sobą. Sklejone zużywają się na siebie zamiast na matrycę, a przy końcach 3' polimeraza może je wydłużyć i powstaje produkt złożony z samych starterów.")),
          if (r$ma_szablon) {
            if (is.null(pa$produkty) || !nrow(pa$produkty))
              div(class = "uwaga zle", "Ta para nie daje produktu w podanej matrycy.")
            else tabela_html(setNames(
              data.frame(pa$produkty$od, pa$produkty$do, pa$produkty$produkt_pz,
                         pa$produkty$niedop_f, pa$produkty$niedop_r),
              c("Od", "Do", "Długość (pz)", "Niedop. F", "Niedop. R")))
          })
      })
  })
}

shinyApp(ui, server)
