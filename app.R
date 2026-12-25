# Aplikacja Shiny v1.1.0. Uruchom z folderu projektu: Rscript -e 'shiny::runApp(".", launch.browser=TRUE)'
# Serwery często mają język bez UTF-8, wtedy polskie znaki wyświetlają się jako <U+017A>. Wymuszamy UTF-8.
# UWAGA: nie używaj polskich liter w NAZWACH argumentów (c("Zażółć" = 1)), bo przy takim języku się psują;
# etykiety zapisuj jako wartości: setNames(c("a", "b"), c("Zażółć", "Gęślą")).
# UWAGA 2: nie mieszaj w jednym napisie polskich liter z zapisem \uXXXX ("reakcję (µl)").
# R przy takim mieszaniu przelicza napis na kodowanie systemu już na etapie wczytywania pliku
# i polskie litery się psują. Znaki specjalne wpisuj wprost: µ, °, ×, ∞.
# UWAGA 3: cały arkusz stylów i skrypt siedzą w napisach R w cudzysłowach, więc w komentarzach
# CSS i JS nie wstawiaj znaku " — zamyka napis i plik przestaje się parsować. Używaj apostrofu.
if (!isTRUE(l10n_info()[["UTF-8"]])) {
  for (loc in c("C.UTF-8", "en_US.UTF-8", "pl_PL.UTF-8"))
    if (nzchar(suppressWarnings(Sys.setlocale("LC_ALL", loc)))) break
}
library(shiny)
source("R/teksty.R")
source("R/primer_design.R")
source("R/specificity.R")
source("R/narzedzia.R")
source("R/anotacje.R")
source("R/blast.R")
source("R/pcr.R")
source("R/panel.R")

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
/* Zakładki w siatce 2 kolumn: w panelu szerokim na 340 px cztery nazwy nie zmieszczą się w rzędzie,
   a siatka przyjmie też kolejne zakładki bez przebudowy. Przerwy 1 px na tle linii robią kreski. */
#zakladka .shiny-options-group{display:grid;grid-template-columns:1fr 1fr;gap:1px;background:var(--linia)}
#zakladka{border:1px solid var(--linia);border-radius:6px;overflow:hidden;margin-bottom:16px}
#zakladka .radio-inline{margin:0!important;padding:0!important;text-align:center;position:relative}
#zakladka input{position:absolute;opacity:0}
#zakladka .radio-inline span{display:block;padding:9px 6px;cursor:pointer;font-weight:600;font-size:13px;
  background:var(--biel);white-space:nowrap;overflow:hidden;text-overflow:ellipsis}
#zakladka input:checked + span{background:var(--tusz);color:#fff}
.przyklad{padding:0;margin:-8px 0 14px;font-size:13px}
/* Ekran startowy: zamiast pustego miejsca kilka gotowych wejść do wypróbowania */
.start-chipy{display:flex;flex-wrap:wrap;gap:8px;margin-top:12px}
.start-chipy a{border:1px solid var(--linia);border-radius:16px;padding:6px 14px;font-size:13px;
  background:var(--biel);color:var(--tusz);text-decoration:none;cursor:pointer}
.start-chipy a:hover{border-color:var(--tusz);background:#f3f7f9}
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
/* ta sama klasa bywa na odnośniku (wynik BLAST na stronie NCBI), a link ma swoje domyślne style */
a.kopiuj{color:var(--tusz);text-decoration:none;display:inline-block;line-height:1.6}
a.kopiuj:hover{border-color:var(--tusz);background:#f3f7f9}
.ok{color:var(--f)}.zle{color:var(--r)}
.kolumny{display:grid;grid-template-columns:minmax(0,1fr) 190px;gap:18px;margin-bottom:14px}
@media(max-width:700px){.kolumny{grid-template-columns:1fr}}
.zel svg{width:190px;max-width:100%}
.zel-panelu svg{width:300px;max-width:100%}
.widok-seq{overflow-x:auto;background:#f7fafb;border:1px solid var(--linia);border-radius:6px;padding:10px;font-family:'IBM Plex Mono',monospace;font-size:14px;line-height:1.75}
.wiersz{white-space:nowrap}
.nr{display:inline-block;width:52px;margin-right:12px;text-align:right;color:var(--szary);user-select:none}
.zl{border-left:3px solid var(--ogon)}
.k1{background:#dde8ee}.k2{background:var(--f);color:#fff}.k3{background:var(--r);color:#fff}.k4{background:#f4cf5b}
.legenda{font-size:12px;color:var(--szary);margin:8px 0 12px}
.legenda i{display:inline-block;width:12px;height:12px;border-radius:2px;margin:0 4px 0 12px;vertical-align:-2px}
.legenda i:first-child{margin-left:0}
.przyciski{display:flex;flex-wrap:wrap;gap:10px;margin-top:12px}
.pb-form{display:inline;margin:0}
.csv-format{min-width:230px}
.csv-format .form-group{margin:0}
.chip{display:inline-block;border:1px solid var(--linia);border-radius:12px;padding:2px 10px;margin:3px 6px 3px 0;font-size:13px}
.chip.ok{border-color:var(--f)}.chip.zle{border-color:var(--r);color:var(--r)}
.werdykt{font-size:12px;padding:2px 10px;border-radius:12px;font-weight:600;margin-left:auto}
.werdykt.werd-ok{background:#e4f1f0;color:var(--f)}
.werdykt.werd-uwaga{background:#fdf0e3;color:var(--ogon)}
.werdykt.werd-odrzuc{background:#fbe8f1;color:var(--r)}
.karta.werd-odrzuc{border-color:var(--r)}.karta.werd-uwaga{border-color:var(--ogon)}
ul.powody{margin:8px 0 0;padding-left:18px;font-size:13px;color:var(--szary);line-height:1.5}
ul.powody li{margin:2px 0}
#rozlaczono{position:fixed;inset:0;background:rgba(18,38,58,.72);display:flex;align-items:center;justify-content:center;z-index:9999}
.rozlaczono-karta{background:var(--biel);border-radius:8px;padding:28px 32px;max-width:420px;text-align:center}
.rozlaczono-karta b{font-size:18px;display:block;margin-bottom:10px}
.rozlaczono-karta p{color:var(--szary);line-height:1.5;margin:0 0 18px}
.rozlaczono-karta button{background:var(--tusz);color:#fff;border:0;padding:10px 22px;border-radius:4px;font-weight:600;cursor:pointer}\n.nieaktualne{border-color:var(--ogon);color:var(--ogon);font-weight:600;padding:12px 18px}
.tab{border-collapse:collapse;font-size:13px;margin:8px 0}
.tab th,.tab td{border-bottom:1px solid var(--linia);padding:4px 12px 4px 0;text-align:left}
/* Długi komunikat bez spacji (np. adres) nie może rozpychać tabeli poza kartę.
   Wartość break-word, a nie anywhere: ta druga pozwala przeglądarce ścisnąć kolumnę
   do jednego znaku i łamie wtedy nawet krótkie nazwy w rodzaju Hprt1. */
.tab td{overflow-wrap:break-word}
.tab tr.razem td{border-top:2px solid var(--linia);border-bottom:0}
.sprawdz-karta{margin-bottom:14px}
.por-wrap{overflow-x:auto;margin-top:14px}
.por{border-collapse:collapse;width:100%;font-size:13px;background:var(--biel);border:1px solid var(--linia);border-radius:8px}
.por th,.por td{padding:7px 10px;text-align:left;border-bottom:1px solid var(--linia);white-space:nowrap}
.por th{cursor:pointer;user-select:none;color:var(--szary);font-weight:600}
.por th:hover{color:var(--tusz)}
.por tbody tr{cursor:pointer}.por tbody tr:hover{background:#f3f7f9}
.por tbody tr.wybrana{background:#e6eef2;font-weight:600}
.por .seq{font-size:12px}
/* Na telefonie sekwencje i tak sa nieczytelne, a to one rozpychaja tabele poza ekran.
   Chowamy te dwie kolumny, dzieki czemu reszta miesci sie w calosci i nic nie trzeba
   przewijac w bok. Pelne sekwencje sa w karcie pary, ktora otwiera klikniecie wiersza. */
@media(max-width:700px){
  .por th,.por td{padding:6px 7px;font-size:12px}
  .por th.seq,.por td.seq,.por th.bez-tel,.por td.bez-tel{display:none}
}
.ograniczenia{margin-top:18px;font-size:12px;color:var(--szary);line-height:1.5}
.stopka{margin-top:14px;padding-top:12px;border-top:1px solid var(--ramka);font-size:12px;color:var(--szary)}
.stopka a{color:var(--szary)}
.uwaga{margin:6px 0;font-size:14px}
.blast{margin-top:14px;border-top:1px solid var(--linia);padding-top:12px}
.blast-czeka{background:#fff8e8;border:1px solid #f0d9a8;border-radius:6px;padding:10px;font-size:13px;margin-top:8px}
.rid{font-family:'IBM Plex Mono',monospace;font-weight:600}
.jezyki{float:right;font-size:12px;margin-top:4px}
.jezyki a{color:var(--szary);text-decoration:none;padding:2px 5px;border-radius:4px}
.jezyki a.wybrany{background:var(--tusz);color:#fff}
.rysunek{font-family:'IBM Plex Mono',monospace;font-size:13px;line-height:1.35;white-space:pre;overflow-x:auto;
  background:#f7fafb;border:1px solid var(--linia);border-radius:6px;padding:10px;margin:8px 0}
"

skrypt <- "
/* Ctrl+Enter w polu sekwencji uruchamia projektowanie. Sam Enter zostaje zwykla nowa linia,
   bo w pole wkleja sie wieloliniowy FASTA. */
document.addEventListener('keydown', function(e){
  if(!(e.key==='Enter' && (e.ctrlKey||e.metaKey))) return;
  var pole=e.target;
  if(!pole || !pole.id) return;
  var guzik=({wejscie:'start', chk_f:'sprawdz', chk_r:'sprawdz', szablon2:'sprawdz',
              panel_geny:'panel_start'})[pole.id];
  if(!guzik) return;
  var b=document.getElementById(guzik);
  if(b){e.preventDefault(); b.click();}
});
/* Po przerwie w pracy Posit Connect zamyka sesje i Shiny zaslania strone szarym ekranem
   z napisem po angielsku. Pokazujemy swoj komunikat z przyciskiem, ktory przeladowuje
   strone - a poniewaz adres niesie ustawienia, po przeladowaniu wracaja one na miejsce. */
$(document).on('shiny:disconnected', function(){
  if(document.getElementById('rozlaczono')) return;
  var d=document.createElement('div');
  d.id='rozlaczono';
  d.innerHTML='<div class=rozlaczono-karta><b></b><p></p><button type=button>'+
              '</button></div>';
  d.querySelector('b').textContent=window.PDT_TEKSTY.rozl_tytul;
  d.querySelector('p').textContent=window.PDT_TEKSTY.rozl_opis;
  var g=d.querySelector('button');
  g.textContent=window.PDT_TEKSTY.rozl_guzik;
  g.onclick=function(){location.reload()};
  document.body.appendChild(d);
});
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

# Minimalny zapis JSON: tylko płaski obiekt napisów, więc nie potrzeba biblioteki.
teksty_dla_skryptu <- function() {
  k <- c(rozl_tytul = "ui_rozl_tytul", rozl_opis = "ui_rozl_opis", rozl_guzik = "ui_rozl_guzik")
  ucieczka <- function(x) gsub("\n", "\\n", gsub('"', '\\"', gsub("\\\\", "\\\\\\\\", x)))
  paste0("{", paste(sprintf('"%s":"%s"', names(k), vapply(k, function(x) ucieczka(tlumacz(x)), "")),
                    collapse = ","), "}")
}

# Podpowiedź przy polu jako dymek przeglądarki (atrybut title). Nie zajmuje miejsca na
# ekranie, więc formularz zostaje czytelny, a nie ma już pól bez wyjaśnienia.
PODPOWIEDZI <- c(
                 prod_min = "pod_prod_min", prod_max = "pod_prod_max", tm_min = "pod_tm_min",
                 tm_max = "pod_tm_max", tm_opt = "pod_tm_opt", tm_roznica = "pod_tm_roznica",
                 dl_min = "pod_dl_min", dl_max = "pod_dl_max", dl_opt = "pod_dl_opt",
                 ile = "pod_ile", gc_min = "pod_gc_min", gc_max = "pod_gc_max",
                 panel_rozrzut = "pod_panel_rozrzut", panel_roznica = "pod_panel_roznica", v_reakcji = "pod_v_reakcji",
                 n_reakcji = "pod_n_reakcji", zapas = "pod_zapas", cykli = "pod_cykli",
                 pcr_ta = "pod_pcr_ta", pcr_produkt = "pod_pcr_produkt", na = "pod_na",
                 mg = "pod_mg", dntp = "pod_dntp", oligo = "pod_oligo")

liczba <- function(id, etykieta, wartosc) {
  pole <- numericInput(id, etykieta, wartosc)
  klucz <- sub("^panel_(prod_(min|max))$", "\\1", id)        # panel używa tych samych opisów
  if (klucz %in% names(PODPOWIEDZI))
    pole <- tagAppendAttributes(pole, title = tlumacz(PODPOWIEDZI[[klucz]]))
  pole
}

wybor_enzymu <- function(id, etykieta)
  selectInput(id, etykieta, width = "100%",
              choices = c("brak" = "", setNames(names(ENZYMY), sprintf("%s (%s)", names(ENZYMY), ENZYMY))))

# Język bierzemy z adresu (?lang=en), bo dzięki temu przełącza się cała strona,
# także te elementy, które Shiny buduje raz przy wejściu.
# Numer wersji w jednym miejscu: stopka, README i CITATION.cff musza sie zgadzac.
WERSJA <- "1.1.0"

ui <- function(request) {
  jezyk_ustaw(parseQueryString(request$QUERY_STRING)$lang)
  fluidPage(
  # Shiny sam dodaje <meta name="viewport">, więc tu go nie powtarzamy
  # Teksty, których potrzebuje skrypt na stronie. Przekazujemy je z R, bo skrypt powstaje
  # raz i nie zna języka wybranego w adresie.
  tags$head(tags$title(tlumacz("ui_tytul")), tags$style(HTML(styl)),
            tags$script(HTML(sprintf("window.PDT_TEKSTY=%s;", teksty_dla_skryptu()))),
            tags$script(HTML(skrypt))),
  div(class = "uklad",
    div(class = "panel",
      div(class = "jezyki", lapply(names(JEZYKI), function(j)
        tags$a(href = paste0("?lang=", j), class = if (j == jezyk()) "wybrany" else NULL,
               toupper(j)))),
      h1(tlumacz("ui_tytul")),
      radioButtons("zakladka", NULL, inline = TRUE,
                   choices = setNames(c("projekt", "sprawdz", "mieszanina", "panel"),
                                      c(tlumacz("ui_zakl_projektuj"), tlumacz("ui_zakl_sprawdz"),
                                        tlumacz("ui_zakl_mieszanina"), tlumacz("ui_zakl_panel")))),

      conditionalPanel("input.zakladka == 'projekt'",
        textAreaInput("wejscie", tlumacz("ui_wejscie"), rows = 6,
                      width = "100%", placeholder = tlumacz("ui_wejscie_ph")),
        selectInput("zastosowanie", tlumacz("ui_zastosowanie"), width = "100%",
                    choices = setNames(c("pcr", "qpcr", "klon"),
                                       c(tlumacz("ui_pcr_std"), tlumacz("ui_pcr_qpcr"),
                                         tlumacz("ui_pcr_klon")))),
        tags$details(
          tags$summary(tlumacz("ui_ogony")),
          wybor_enzymu("enz_f", tlumacz("ui_enz_f")),
          textInput("klamra_f", tlumacz("ui_klamra_f")),
          wybor_enzymu("enz_r", tlumacz("ui_enz_r")),
          textInput("klamra_r", tlumacz("ui_klamra_r")),
          selectizeInput("enz_pokaz", tlumacz("ui_enz_pokaz"), multiple = TRUE,
                         choices = names(ENZYMY), width = "100%")),
        tags$details(
          tags$summary(tlumacz("ui_eksony_izo")),
          selectInput("exon_tryb", tlumacz("ui_granice"), width = "100%",
                      choices = setNames(c("brak", "miedzy", "na_zlaczu"),
                                         c(tlumacz("ui_bez_ogr"), tlumacz("ui_exon_miedzy"),
                                           tlumacz("ui_exon_na_zlaczu")))),
          textInput("zlacza_reczne", tlumacz("ui_granice_reczne"), width = "100%",
                    placeholder = tlumacz("ui_granice_ph")),
          checkboxInput("tylko_cds", tlumacz("ui_tylko_cds")),
          selectInput("izo_tryb", tlumacz("ui_izoformy"), width = "100%",
                      choices = setNames(c("brak", "pokaz", "wszystkie"),
                                         c(tlumacz("ui_izo_brak"), tlumacz("ui_izo_pokaz"),
                                           tlumacz("ui_izo_wszystkie")))),
          div(class = "opis", tlumacz("ui_izo_opis"))),
        tags$details(
          tags$summary(tlumacz("ui_specyficznosc")),
          textInput("baza", tlumacz("ui_baza"), width = "100%",
                    placeholder = tlumacz("ui_baza_ph")),
          div(class = "opis", tlumacz("ui_baza_opis")),
          div(class = "opis", tlumacz("ui_blast_opis1")),
          selectInput("blast_baza", tlumacz("ui_blast_baza"), width = "100%",
                      choices = setNames(names(blast_bazy()), unname(blast_bazy()))),
          textInput("blast_email", tlumacz("ui_blast_email"), width = "100%",
                    placeholder = "nazwa@example.com"),
          div(class = "opis", tlumacz("ui_blast_opis2"))),
        tags$details(
          tags$summary(tlumacz("ui_zaawansowane")),
          div(class = "dwa",
            liczba("prod_min", tlumacz("ui_prod_min"), 70), liczba("prod_max", tlumacz("ui_prod_max"), 1000),
            liczba("tm_min", "Tm min (°C)", 57), liczba("tm_max", "Tm max (°C)", 63),
            liczba("tm_opt", tlumacz("ui_tm_opt"), 60), liczba("tm_roznica", tlumacz("ui_tm_roznica"), 3),
            liczba("dl_min", tlumacz("ui_dl_min"), 18), liczba("dl_max", tlumacz("ui_dl_max"), 25),
            liczba("dl_opt", tlumacz("ui_dl_opt"), 20), liczba("ile", tlumacz("ui_ile"), 10),
            liczba("gc_min", "GC min (%)", 40), liczba("gc_max", "GC max (%)", 60),
            textInput("zakres_f", tlumacz("ui_zakres_f")), textInput("zakres_r", tlumacz("ui_zakres_r"))),
          textInput("wlasny_f", tlumacz("ui_wlasny_f"), width = "100%"),
          textInput("wlasny_r", tlumacz("ui_wlasny_r"), width = "100%"),
          checkboxInput("preferuj_3", tlumacz("ui_preferuj3")),
          actionLink("przywroc_domyslne", tlumacz("ui_przywroc")))),

      conditionalPanel("input.zakladka == 'sprawdz'",
        textAreaInput("szablon2", tlumacz("ui_szablon2"), rows = 4,
                      width = "100%", placeholder = tlumacz("ui_szablon2_ph")),
        textInput("chk_f", tlumacz("ui_chk_f"), width = "100%"),
        textInput("chk_r", tlumacz("ui_chk_r"), width = "100%")),

      conditionalPanel("input.zakladka == 'panel'",
        textAreaInput("panel_geny", tlumacz("ui_panel_geny"), rows = 5,
                      width = "100%", placeholder = tlumacz("ui_panel_geny_ph")),
        actionLink("panel_przyklad", tlumacz("ui_panel_przyklad"), class = "przyklad"),
        div(class = "dwa",
          liczba("panel_prod_min", tlumacz("ui_prod_min"), 70),
          liczba("panel_prod_max", tlumacz("ui_prod_max"), 250),
          liczba("panel_rozrzut", tlumacz("ui_panel_rozrzut"), 2)),
        checkboxInput("panel_qpcr", tlumacz("ui_panel_qpcr"), TRUE),
        checkboxInput("panel_multipleks", tlumacz("ui_panel_multipleks"), FALSE),
        conditionalPanel("input.panel_multipleks",
          liczba("panel_roznica", tlumacz("ui_panel_roznica"), PANEL_MIN_ROZNICA_PZ),
          div(class = "opis", tlumacz("ui_panel_multipleks_opis"))),
        div(class = "opis", tlumacz("ui_panel_opis", PANEL_MAKS_GENOW))),

      # Jeden wybór organizmu na całą stronę: rozstrzyga, w czyim genomie szukamy nazwy genu
      # i do czego ogranicza się BLAST. Nie dotyczy tylko kalkulatora mieszaniny.
      conditionalPanel("input.zakladka != 'mieszanina'",
        selectInput("organizm", tlumacz("ui_organizm"), width = "100%",
                    choices = c(setNames(names(blast_organizmy()), unname(blast_organizmy())),
                                setNames("wlasny", tlumacz("ui_organizm_wlasny")),
                                setNames("", tlumacz("ui_blast_bez_org")))),
        # Lista gotowych organizmów nigdy nie będzie pełna (brakuje choćby świni, kury
        # i Xenopusa), więc da się wpisać dowolny identyfikator taksonu z NCBI Taxonomy.
        conditionalPanel("input.organizm == 'wlasny'",
          textInput("taxid_wlasny", tlumacz("ui_taxid_wlasny"), width = "100%",
                    placeholder = "9823"),
          div(class = "opis", tlumacz("ui_taxid_opis"))),
        div(class = "opis", tlumacz("ui_organizm_opis"))),

      # Polimeraza nie dotyczy tylko kalkulatora: regula na Ta jest inna dla Taq, a inna dla
      # polimeraz korygujacych, wiec wybor musi byc widoczny takze przy projektowaniu.
      selectInput("polimeraza", tlumacz("ui_polimeraza"), width = "100%",
                  choices = setNames(names(POLIMERAZY),
                                     vapply(POLIMERAZY, function(x) tlumacz(x$nazwa_klucz), ""))),

      conditionalPanel("input.zakladka == 'mieszanina'",
        div(class = "dwa",
          liczba("v_reakcji", tlumacz("ui_v_reakcji"), 25),
          liczba("n_reakcji", tlumacz("ui_n_reakcji"), 8),
          liczba("zapas", tlumacz("ui_zapas"), 10),
          liczba("cykli", tlumacz("ui_cykli"), 35)),
        checkboxInput("pcr_z_pary", tlumacz("ui_pcr_z_pary"), TRUE),
        conditionalPanel("!input.pcr_z_pary",
          div(class = "dwa",
            liczba("pcr_ta", "Ta (°C)", 55),
            liczba("pcr_produkt", tlumacz("ui_produkt_kol"), 500))),
        tags$details(
          tags$summary(tlumacz("ui_stezenia")),
          uiOutput("pola_skladnikow"))),

      tags$details(
        tags$summary(tlumacz("ui_warunki")),
        div(class = "dwa",
          liczba("na", "Na⁺/K⁺ (mM)", 50), liczba("mg", "Mg²⁺ (mM)", 1.5),
          liczba("dntp", "dNTP (mM)", 0.6), liczba("oligo", "Starter (nM)", 50))),

      conditionalPanel("input.zakladka == 'projekt'",
        actionButton("start", tlumacz("ui_btn_projektuj"), class = "btn-glowny")),
      conditionalPanel("input.zakladka == 'sprawdz'",
        actionButton("sprawdz", tlumacz("ui_btn_sprawdz"), class = "btn-glowny")),
      conditionalPanel("input.zakladka == 'panel'",
        actionButton("panel_start", tlumacz("ui_btn_panel"), class = "btn-glowny"))),

    div(
      conditionalPanel("input.zakladka == 'projekt'", uiOutput("wyniki")),
      conditionalPanel("input.zakladka == 'sprawdz'", uiOutput("sprawdzenie")),
      conditionalPanel("input.zakladka == 'mieszanina'", uiOutput("kalkulator")),
      conditionalPanel("input.zakladka == 'panel'", uiOutput("panel_wynik")),
      div(class = "ograniczenia",
        tags$b(tlumacz("ui_ogr_naglowek")),
        tlumacz("ui_ogr_1"),
        tlumacz("ui_ogr_2"),
        tlumacz("ui_ogr_3")),
      div(class = "stopka",
        tlumacz("ui_stopka_zrodlo"), " ",
        tags$a(href = "https://github.com/tymonzylla/primer-designing-tool",
               target = "_blank", rel = "noopener", "GitHub"),
        " · ", tlumacz("ui_stopka_licencja"), paste0(" · v", WERSJA))))
  )
}

# --- pomocnicze ------------------------------------------------------------------

zakres <- function(x, nazwa) {
  if (!nzchar(trimws(x))) return(NULL)
  if (!grepl("^\\s*[0-9]+\\s*-\\s*[0-9]+\\s*$", x)) stop(tlumacz("ui_blad_zakres", nazwa))
  as.numeric(strsplit(x, "-")[[1]])
}

# Wejściem może być nazwa genu, numer accession albo sama sekwencja.
# Dla nazwy genu szukamy go w NCBI i bierzemy jego transkrypt RefSeq.
# maks: ile rekordów genu pobrać. W panelu bierzemy mniej, bo genów jest wiele,
# a interesuje nas tylko transkrypt wiodący.
transkrypt_z_wejscia <- function(wej, maks = 25, taxid = "9606") {
  if (!wyglada_na_gen(wej)) return(list(tr = wczytaj_transkrypt(wej), gen = NULL, rekordy = list()))
  gen <- szukaj_genu(wej, taxid)
  # Krótkie wejście złożone z samych zasad wygląda i jak symbol genu (GATA, ACTA), i jak urwana
  # sekwencja. Gdy NCBI takiego genu nie zna, komunikat o nieznanym genie jest mylący:
  # użytkownik wkleił po prostu za mało sekwencji.
  if (is.null(gen)) stop(if (!grepl("[^ACGTUacgtu]", wej))
    tlumacz("ui_blad_za_krotka_sekwencja", nchar(wej)) else tlumacz("ui_blad_brak_genu", wej))
  rekordy <- pobierz_izoformy(gen$geneid, maks)
  tr <- wybierz_transkrypt(rekordy)
  if (is.null(tr)) stop(tlumacz("ui_blad_brak_transkryptu", gen$nazwa))
  list(tr = tr, gen = gen, rekordy = rekordy)
}

pusty_na_null <- function(x) if (nzchar(trimws(x))) trimws(x) else NULL

# Silnik umie czytać pliki z dysku, więc w aplikacji dopuszczamy tylko sekwencję lub accession
normalizuj_wejscie <- function(x) {
  x <- trimws(x)
  if (!nzchar(x)) stop(tlumacz("ui_blad_puste"))
  if (file.exists(x)) stop(tlumacz("ui_blad_plik"))
  if (grepl(RE_ACCESSION, x) && grepl(RE_GENOMOWE, toupper(x)))
    stop(tlumacz("blad_genom"))
  if (grepl("^[A-Za-z]{1,2}_?[0-9]{5,}(\\.[0-9]+)?$", x)) x <- toupper(x)
  x
}

# Pole specyficzności przyjmuje numery accession i nazwy genów naraz. Nazwę trzeba najpierw
# zamienić na transkrypt, bo NCBI nie zna "ACTG1" jako identyfikatora sekwencji. Dzięki temu
# da się w sekundę sprawdzić paralog, zamiast czekać godzinami na BLAST.
rozwin_baze <- function(b, taxid = "9606") {
  if (is.null(b)) return(NULL)
  czesci <- trimws(strsplit(b, ",")[[1]])
  czesci <- czesci[nzchar(czesci)]
  if (!length(czesci)) return(NULL)
  sekw <- character(0)
  for (x in czesci) {
    if (wyglada_na_gen(x)) {
      tr <- transkrypt_z_wejscia(x, maks = 8, taxid = taxid)$tr
      sekw[[if (is.na(tr$nazwa)) x else tr$nazwa]] <- tr$seq
    } else {
      sekw <- c(sekw, wczytaj_baze(x))
    }
  }
  sekw
}

normalizuj_baze <- function(b) {
  b <- trimws(b)
  if (!nzchar(b)) return(NULL)
  if (file.exists(b) || !grepl("^[A-Za-z0-9_.]+( *, *[A-Za-z0-9_.]+)*$", b))
    stop(tlumacz("ui_blad_baza"))
  b
}

# Dlaczego nie da się omijać DNA genomowego. Jeden ekson to nie to samo co brak adnotacji:
# granicy po prostu nie ma i żadna para starterów jej nie ominie, więc rada "wpisz granice
# ręcznie" byłaby wtedy myląca. Trzeba powiedzieć, co zrobić zamiast tego.
brak_granic <- function(tr) {
  jeden <- !is.null(tr$exony) && nrow(tr$exony) == 1
  tlumacz(if (jeden) "ui_blad_jeden_ekson" else "ui_blad_bez_adn")
}

zlacza_z_pola <- function(x) {
  x <- trimws(x)
  if (!nzchar(x)) return(integer(0))
  if (!grepl("^[0-9]+([ ]*[,; ][ ]*[0-9]+)*$", x))
    stop(tlumacz("ui_blad_granice"))
  as.integer(strsplit(x, "[,; ]+")[[1]])
}

chip <- function(ok, tekst) span(class = paste("chip", if (ok) "ok" else "zle"), tekst)

# Werdykt startera: stan -> klucz tekstu. Jawna mapa zamiast sklejania nazwy klucza, żeby
# test słownika widział, że te teksty są używane.
WERDYKT_TEKST <- c(ok = "ui_werdykt_ok", uwaga = "ui_werdykt_uwaga", odrzuc = "ui_werdykt_odrzuc")

# Struktura ledwie stabilna wychodzi jako -0,04 kcal/mol, a sprintf pokazuje to jako "-0.0".
# To wygląda na usterkę, więc tak małe wartości pokazujemy po prostu jako zero.
dg_pokaz <- function(x) if (is.na(x) || abs(x) < 0.05) 0 else x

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
    "stroke-dasharray='3 3' opacity='.8'><title>", tlumacz("ui_svg_granica"), "</title></line>"),
    X(zl + 0.5), X(zl + 0.5), as.integer(H), as.integer(zl)) else character(0)
  a <- X(w$start_f); b <- X(w$koniec_r)
  lf <- pmax(930 * nchar(w$forward) / n, 9); lr <- pmax(930 * nchar(w$reverse) / n, 9)
  wiersze <- sprintf(paste0(
    "<g class='wiersz-mapy' onclick='wybierz(%d)'><title>", tlumacz("ui_svg_para"), "</title>",
    "<rect x='20' y='%d' width='930' height='22' fill='transparent'/>",
    "<line x1='20' x2='950' y1='%d' y2='%d' stroke='#d3dde3' stroke-width='2'/>",
    "<line x1='%.1f' x2='%.1f' y1='%d' y2='%d' stroke='#12263a' stroke-width='4'/>",
    "<path d='M%.1f %dh%.1fl6 7h-%.1fz' fill='#0b7a75'/>",
    "<path d='M%.1f %dh-%.1fl-6 -7h%.1fz' fill='#b5367a'/>",
    "<text x='958' y='%d' font-size='12' fill='#12263a'>%d</text></g>"),
    seq_along(y), seq_along(y), as.integer(w$produkt_calk), y - 11, y, y, a, b, y, y,
    a, y - 8, lf, lf + 6, b, y + 8, lr, lr + 6, y + 4, seq_along(y))
  HTML(paste0("<svg viewBox='0 0 980 ", H, "' role='img' aria-label='", tlumacz("ui_svg_opis"), "'>",
              paste(podz, collapse = ""), paste(zlacza_svg, collapse = ""),
              paste(wiersze, collapse = ""), "</svg>"))
}

# Starter z kolorowym ogonem 5' i przyciskiem kopiowania pełnej sekwencji
starter_ui <- function(nazwa, klasa, ogon, seq, tm, tm_pelny, gc, poz) {
  tm_txt <- if (nzchar(ogon)) tlumacz("ui_tm_z_ogonem", tm, tm_pelny) else sprintf("Tm %.1f °C", tm)
  div(class = paste("starter", klasa),
    div(class = "opis", nazwa, tags$button(tlumacz("ui_kopiuj"), class = "kopiuj", type = "button",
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
    tags$thead(tags$tr(tags$th(tlumacz("ui_lejek_etap")), tags$th(tlumacz("ui_lejek_ile")))),
    tags$tbody(
      wiersz(tlumacz("ui_lejek_wszystkie"), et(d$F, "wszystkie")),
      wiersz(tlumacz("ui_lejek_gc"), et(d$F, "po_gc")),
      wiersz(tlumacz("ui_lejek_powt"), et(d$F, "po_powtorzeniach")),
      wiersz(tlumacz("ui_lejek_koniec3"), et(d$F, "po_koncu_3")),
      wiersz(tlumacz("ui_lejek_tm"), et(d$F, "po_tm")),
      wiersz(tlumacz("ui_lejek_r"), et(d$R, "po_tm")),
      if (isTRUE(d$tryb_izo)) wiersz(tlumacz("ui_lejek_f_izo"), d$F_w_izoformach),
      if (isTRUE(d$tryb_izo)) wiersz(tlumacz("ui_lejek_r_izo"), d$R_w_izoformach),
      wiersz(tlumacz("ui_lejek_par_dl"), d$par_po_dlugosci),
      wiersz(tlumacz("ui_lejek_par_tm"), d$par_po_tm),
      wiersz(tlumacz("ui_lejek_par_eks"), d$par_po_eksonach),
      wiersz(tlumacz("ui_lejek_par_poj"), d$par_po_pojedynczych),
      if (isTRUE(d$tryb_izo)) wiersz(tlumacz("ui_lejek_par_izo"), d$par_po_izoformach),
      wiersz(tlumacz("ui_lejek_par_dim"), d$par_po_strukturach)))
  rada <- if (et(d$F, "po_gc") == 0 || et(d$R, "po_gc") == 0)
      tlumacz("ui_rada_gc")
    else if (et(d$F, "po_tm") == 0 || et(d$R, "po_tm") == 0)
      tlumacz("ui_rada_tm")
    else if (d$par_po_dlugosci == 0)
      tlumacz("ui_rada_dl")
    else if (d$par_po_tm == 0)
      tlumacz("ui_rada_roznica")
    else if (d$par_po_eksonach == 0)
      tlumacz("ui_rada_eks")
    else if (isTRUE(d$tryb_izo) && isTRUE(d$par_po_izoformach == 0))
      tlumacz("ui_rada_izo")
    else tlumacz("ui_rada_struktury")
  div(tags$details(tags$summary(tlumacz("ui_dlaczego")), tabela), div(class = "uwaga", rada))
}

rysunek_html <- function(linie, podpis = NULL) tagList(
  div(class = "rysunek", paste(linie, collapse = "\n")),
  if (!is.null(podpis)) div(class = "opis", podpis))

# Rysunki sklejeń dla jednego startera: spinka i self-dimer
# Próg pokazywania rysunku. Wcześniej zależał od długości ciągu komplementarnych zasad,
# ale struktura wybierana jest teraz po energii i bywa krótsza, a mimo to stabilniejsza -
# przy progu na ciągu realny dimer potrafił zniknąć z rysunków.
DG_RYSUNKU <- -3

rysunki_startera <- function(seq, p = domyslne()) {
  wynik <- list()
  sp <- najlepsza_spinka(seq, par = p)
  if (!is.null(sp) && sp$dg <= DG_RYSUNKU)
    wynik[[length(wynik) + 1]] <- tags$details(
      tags$summary(tlumacz("ui_pokaz_spinke", sp$dlugosc, sp$petla, sp$dg)),
      rysunek_html(rysuj_spinke(seq, sp),
        tlumacz("ui_opis_spinki")))
  d <- najlepszy_dimer(seq, seq, p = p)
  if (d$dg <= DG_RYSUNKU)
    wynik[[length(wynik) + 1]] <- tags$details(
      tags$summary(tlumacz("ui_pokaz_self", d$ciag, d$pary, d$dg)),
      rysunek_html(rysuj_dimer(seq, seq, d$przesuniecie),
        tlumacz("ui_opis_self")))
  wynik
}

czas_mmss <- function(sek) sprintf("%d:%02d", sek %/% 60, sek %% 60)

# Panel BLAST przy wybranej parze: przycisk, stan oczekiwania albo wynik
# Wyjście awaryjne: numer RID żyje na serwerze NCBI niezależnie od naszej karty, więc dajemy
# zwykły odnośnik do ich strony. Przy kolejce liczonej w godzinach to bywa jedyna droga do wyniku.
link_ncbi <- function(rid) {
  u <- blast_url_wyniku(rid)
  if (is.na(u)) return(NULL)
  tags$a(tlumacz("ui_blast_na_ncbi"), class = "kopiuj", href = u,
         target = "_blank", rel = "noopener noreferrer")
}

blast_ui <- function(st, teraz, skad = "projekt", forward = NULL, reverse = NULL,
                     taxid = "9606") {
  # panel pokazujemy tylko w tej zakładce, z której poszło zapytanie
  if (!is.null(st) && !identical(if (is.null(st$skad)) "projekt" else st$skad, skad)) return(NULL)
  naglowek <- div(class = "opis", tags$b(tlumacz("ui_blast_naglowek")))
  # Kolejka NCBI przy pelnym BLAST potrafi trwac od kilkunastu minut do dwoch godzin, a to
  # dla osoby przy stole najwiekszy brak. Primer-BLAST otwiera sie od razu z wpisanymi
  # starterami, wiec jest wyjsciem dla kogos, kto nie chce czekac w naszej zakladce.
  pb <- if (!is.null(forward) && !is.null(reverse) && nzchar(forward) && nzchar(reverse))
    primer_blast_formularz(forward, reverse, taxid, etykieta = tlumacz("ui_primer_blast"))
  przyciski_startu <- div(class = "przyciski",
    actionButton(paste0("blast_start_", skad), tlumacz("ui_blast_start"), class = "kopiuj"),
    actionButton(paste0("blast_wznow_", skad), tlumacz("ui_blast_wznow"), class = "kopiuj"), pb)
  if (is.null(st)) return(div(class = "blast", naglowek, przyciski_startu))

  # Przy błędzie zostawiamy zwykłe przyciski, żeby dało się poprawić dane i od razu spróbować jeszcze raz.
  if (!is.null(st$blad))
    return(div(class = "blast", naglowek, div(class = "uwaga zle", st$blad), przyciski_startu))

  if (is.null(st$wynik)) {
    czeka <- as.integer(difftime(teraz, st$start, units = "secs"))
    return(div(class = "blast", naglowek,
      div(class = "blast-czeka",
        tlumacz("ui_blast_czeka", czas_mmss(czeka)),
        tlumacz("ui_blast_czeka2"),
        tlumacz("ui_blast_czeka3"),
        if (!is.null(st$rtoe) && !is.na(st$rtoe) && st$rtoe > 0)
          tagList(tags$br(), tlumacz("ui_blast_szac", czas_mmss(st$rtoe))),
        tags$br(), tlumacz("ui_blast_rid"), span(class = "rid", st$rid),
        tags$br(), tlumacz("ui_blast_wroc")),
      div(class = "przyciski",
        tags$button(tlumacz("ui_kopiuj_rid"), class = "kopiuj", type = "button",
                    onclick = "kopiuj(this)", `data-seq` = st$rid),
        link_ncbi(st$rid),
        actionButton(paste0("blast_reset_", skad), tlumacz("ui_blast_przerwij"), class = "kopiuj"))))
  }

  w <- st$wynik
  naglowki <- div(class = "opis", tlumacz("ui_blast_para", st$forward, st$reverse, st$rid))
  zna_cel <- !is.na(st$akcesja)
  tresc <- if (!nrow(w)) div(class = "uwaga ok", if (zna_cel) podsumuj_blast(w) else tlumacz("ui_blast_nic"))
    else tagList(div(class = if (zna_cel) "uwaga zle" else "uwaga",
                     if (zna_cel) podsumuj_blast(w) else tlumacz("ui_blast_znalezione", nrow(w))),
                 if (!zna_cel) div(class = "opis", tlumacz("ui_blast_bez_celu")),
                 tabela_html(setNames(head(w, 25)[, c("sekwencja", "startery", "produkt_pz", "niedop")],
                                      c(tlumacz("ui_kol_sekwencja"), tlumacz("ui_kol_startery"), tlumacz("ui_produkt_kol"), tlumacz("ui_niedopasowania")))),
                 if (nrow(w) > 25) div(class = "opis", tlumacz("ui_blast_25z", nrow(w))))
  div(class = "blast", naglowek, naglowki, tresc,
      div(class = "opis", st$uwaga_zakres),
      div(class = "przyciski", link_ncbi(st$rid),
          actionButton(paste0("blast_reset_", skad), tlumacz("ui_blast_inna"), class = "kopiuj")))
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
    return(div(class = "uwaga zle", tlumacz("ui_zl_brak")))
  tekst <- c(if (miedzy) tlumacz("ui_zl_miedzy", miedzy),
             if (w_f) tlumacz("ui_zl_f"), if (w_r) tlumacz("ui_zl_r"))
  div(class = "uwaga ok", paste0(toupper(substring(tekst[1], 1, 1)), substring(paste(tekst, collapse = "; "), 2)))
}

opis_izo <- function(x, pelny = FALSE) {
  if (is.null(x$izo_ile)) return(NULL)
  wszystkie <- x$izo_ile == x$izo_razem
  glowny <- div(class = paste("uwaga", if (wszystkie) "ok" else "zle"),
                tlumacz("ui_izo_produkt_w", x$izo_ile, x$izo_razem))
  if (!pelny) return(glowny)
  kawalki <- strsplit(x$izo_opis, "; ", fixed = TRUE)[[1]]
  d <- setNames(data.frame(sub(": .*$", "", kawalki), sub("^.*?: ", "", kawalki)),
                c(tlumacz("ui_kol_transkrypt"), tlumacz("ui_kol_produkt")))
  tagList(glowny, tabela_html(d))
}

# Sortowalna tabela porównawcza wszystkich par; kliknięcie nagłówka sortuje, kliknięcie wiersza wybiera parę
# Tm i GC obu starterów trzymamy w jednej kolumnie ("60.0 / 59.8"). Osobne kolumny rozpychały
# tabelę poza kartę, a różnicę Tm i tak pokazuje osobna kolumna ΔTm.
tabela_porownawcza <- function(w, zl = integer(0), polimeraza = "taq") {
  # tel = FALSE: kolumna znika na telefonie. Chowamy to, co da się odczytać skądinąd
  # (ΔTm z dwóch Tm obok) albo co jest liczbą pomocniczą, a nie wynikiem.
  kolumna <- function(etykieta, tresc, sortuj_po = tresc, seq = FALSE, tel = TRUE)
    list(etykieta = etykieta, tresc = tresc, sortuj_po = sortuj_po, seq = seq, tel = tel)
  kol <- list(
    kolumna(tlumacz("ui_kol_para"), function(x, i) i),
    kolumna(tlumacz("ui_produkt_kol"), function(x, i) x$produkt_calk),
    kolumna("Forward", function(x, i) x$forward_pelny, seq = TRUE),
    kolumna("Reverse", function(x, i) x$reverse_pelny, seq = TRUE),
    kolumna(tlumacz("ui_kol_tm_fr"), function(x, i) sprintf("%.1f / %.1f", x$tm_f, x$tm_r),
            function(x, i) x$tm_f),
    kolumna("ΔTm", function(x, i) round(abs(x$tm_f - x$tm_r), 1), tel = FALSE),
    kolumna(tlumacz("ui_kol_gc_fr"), function(x, i) sprintf("%.0f / %.0f", x$gc_f, x$gc_r),
            function(x, i) x$gc_f),
    kolumna("Ta", function(x, i) ta_tekst(x$tm_f, x$tm_r, polimeraza),
            function(x, i) x$ta))
  # Para bez granicy eksonów między starterami powiela także DNA genomowe. Do wersji 1.0
  # mówiła o tym dopiero karta wybranej pary, więc taka para mogła stać na pierwszym miejscu
  # tabeli bez żadnego znaku ostrzegawczego.
  if (length(zl)) kol <- c(kol, list(kolumna(tlumacz("ui_granice"),
    function(x, i) { n <- sum(zl >= x$start_f & zl < x$koniec_r)
                     if (n == 0L) tlumacz("ui_granice_gdna") else as.character(n) },
    function(x, i) sum(zl >= x$start_f & zl < x$koniec_r))))
  if (!is.null(w$izo_ile)) kol <- c(kol, list(kolumna(tlumacz("ui_kol_izoformy"),
    function(x, i) sprintf("%d/%d", x$izo_ile, x$izo_razem), function(x, i) x$izo_ile)))
  if (!is.null(w$uboczne)) kol <- c(kol, list(kolumna(tlumacz("ui_kol_uboczne"), function(x, i) x$uboczne)))
  # Ocena na końcu, bo to liczba pomocnicza: mówi, czemu lista jest w tej kolejności.
  kol <- c(kol, list(kolumna(tlumacz("ui_kol_ocena"), function(x, i) sprintf("%.1f", x$kara),
                             function(x, i) x$kara, tel = FALSE)))
  naglowek <- tags$tr(lapply(kol, function(k)
    tags$th(k$etykieta, onclick = "sortuj(this)",
            class = paste(c(if (k$seq) "seq", if (!k$tel) "bez-tel"), collapse = " "))))
  wiersze <- lapply(seq_len(nrow(w)), function(i) {
    x <- w[i, ]
    tags$tr(`data-para` = i, class = if (i == 1) "wybrana" else NULL, onclick = sprintf("wybierz(%d)", i),
      lapply(kol, function(k)
        tags$td(`data-v` = as.character(k$sortuj_po(x, i)),
                class = paste(c(if (k$seq) "seq", if (!k$tel) "bez-tel"), collapse = " "),
                as.character(k$tresc(x, i)))))
  })
  tagList(
    div(class = "por-wrap", tags$table(class = "por", tags$thead(naglowek), tags$tbody(wiersze))),
    div(class = "opis", tlumacz("ui_por_kolejnosc"),
        if (!is.null(w$uboczne)) paste0(" ", tlumacz("ui_por_uboczne")),
        if (length(zl)) paste0(" ", tlumacz("ui_por_gdna"))))
}

legenda <- function() HTML(paste0("<div class='legenda'><i style='background:#0b7a75'></i>", tlumacz("ui_leg_f"),
  "<i style='background:#b5367a'></i>", tlumacz("ui_leg_r"),
  "<i style='background:#dde8ee'></i>", tlumacz("ui_leg_produkt"),
  "<i style='background:#f4cf5b'></i>", tlumacz("ui_leg_enzym"),
  "<i style='background:#fff;border-left:3px solid #c0630a;border-radius:0'></i>", tlumacz("ui_leg_granica"), "</div>"))

# --- serwer ----------------------------------------------------------------------

server <- function(input, output, session) {
  # Jedna opcja na proces, a sesji moze byc wiele, wiec ustawiamy jezyk na poczatku kazdego bloku,
  # ktory sklada teksty. W Shiny kod jednej sesji wykonuje sie w calosci przed kolejna, wiec to wystarcza.
  jez_sesji <- jezyk_ustaw(parseQueryString(isolate(session$clientData$url_search))$lang)
  J <- function() jezyk_ustaw(jez_sesji)

  # Adres strony niesie ustawienia z formularza. Daje to dwie rzeczy naraz: po zamknięciu
  # sesji przez serwer wystarczy przeładować stronę, żeby wrócić do swoich pól, a gotowy
  # zestaw można komuś wysłać linkiem.
  # Przyciski wykluczamy, bo zapisany numer kliknięcia uruchamiałby obliczenia po wejściu
  # z linku. Adresu e-mail do BLAST nie zapisujemy nigdy: link bywa wysyłany dalej.
  POLA_POZA_ADRESEM <- c("start", "sprawdz", "panel_start", "wybor", "blast_rid_ok", "blast_rid",
                         "pr_gapdh", "pr_tp53", "pr_losowa", "panel_przyklad", "blast_email",
                         paste0("blast_", c("start", "reset", "wznow"), "_projekt"),
                         paste0("blast_", c("start", "reset", "wznow"), "_sprawdz"))
  setBookmarkExclude(POLA_POZA_ADRESEM)
  onBookmarked(function(url) updateQueryString(url, mode = "replace"))
  # Wklejona sekwencja potrafi mieć tysiące zasad i adres zrobiłby się nie do użycia,
  # więc przy długim wejściu zapisujemy same ustawienia, a sekwencję pomijamy.
  dlugie_wejscie <- function() {
    w <- input$wejscie
    !is.null(w) && nchar(w) > 200
  }
  zapisz_w_adresie <- function() {
    setBookmarkExclude(c(POLA_POZA_ADRESEM, if (dlugie_wejscie()) "wejscie"))
    session$doBookmark()
  }
  # Jeden organizm na całą stronę; pusty ciąg znaczy "bez ograniczenia".
  # Gdy pola nie ma (np. w testach), trzymamy się człowieka jak dotąd.
  # Zwraca identyfikator taksonu albo "" (bez ograniczenia do organizmu). Przy wyborze
  # "własny" bierzemy wpisany numer; pusty traktujemy jak brak ograniczenia, a nie jak błąd,
  # bo użytkownik dopiero zaczyna wpisywać.
  organizm <- reactive({
    o <- input$organizm
    if (is.null(o)) return("9606")
    if (!identical(o, "wlasny")) return(o)
    t <- trimws(if (is.null(input$taxid_wlasny)) "" else input$taxid_wlasny)
    if (grepl("^[0-9]{1,8}$", t)) t else ""
  })

  # Przykłady z ekranu startowego wpisują wejście do pola, resztę robi zwykły przycisk.
  observeEvent(input$pr_gapdh, updateTextAreaInput(session, "wejscie", value = "GAPDH"))
  observeEvent(input$pr_tp53, updateTextAreaInput(session, "wejscie", value = "TP53"))
  observeEvent(input$pr_losowa, updateTextAreaInput(session, "wejscie",
    value = paste(readLines("data/przyklad.fasta", warn = FALSE)[-1], collapse = "")))
  observeEvent(input$panel_przyklad,
    updateTextAreaInput(session, "panel_geny", value = "GAPDH\nACTB\nTBP"))
  # ignoreInit: przy wejściu z linku Shiny przywraca pola z adresu, a ten obserwator
  # odpaliłby się zaraz potem i nadpisał przywróconą długość produktu wartością domyślną
  # dla zastosowania. Ma reagować tylko wtedy, gdy użytkownik sam zmieni zastosowanie.
  observeEvent(input$zastosowanie, {
    z <- switch(input$zastosowanie, qpcr = c(70, 200), klon = c(100, 3000), c(70, 1000))
    updateNumericInput(session, "prod_min", value = z[1])
    updateNumericInput(session, "prod_max", value = z[2])
    # Sens qPCR polega na mierzeniu RNA, a para bez granicy eksonów między starterami
    # powiela także DNA genomowe zanieczyszczające próbkę. Wybór "qPCR" ma więc od razu
    # ustawiać wymóg granicy; użytkownik może go zdjąć, bo pole zostaje do wyboru.
    updateSelectInput(session, "exon_tryb",
                      selected = if (identical(input$zastosowanie, "qpcr")) "miedzy" else "brak")
  }, ignoreInit = TRUE)

  # Wartości domyślne pól zaawansowanych, w jednym miejscu, żeby przycisk przywracania
  # i same pola nie rozjechały się ze sobą. Długość produktu zależy od zastosowania,
  # więc liczymy ją z aktualnego wyboru, a nie wpisujemy tu na sztywno.
  DOMYSLNE_POLA <- list(tm_min = 57, tm_max = 63, tm_opt = 60, tm_roznica = 3,
                        dl_min = 18, dl_max = 25, dl_opt = 20, ile = 10,
                        gc_min = 40, gc_max = 60, na = 50, mg = 1.5, dntp = 0.6, oligo = 50)
  observeEvent(input$przywroc_domyslne, {
    J()
    for (id in names(DOMYSLNE_POLA)) updateNumericInput(session, id, value = DOMYSLNE_POLA[[id]])
    z <- switch(if (is.null(input$zastosowanie)) "pcr" else input$zastosowanie,
                qpcr = c(70, 200), klon = c(100, 3000), c(70, 1000))
    updateNumericInput(session, "prod_min", value = z[1])
    updateNumericInput(session, "prod_max", value = z[2])
    for (id in c("zakres_f", "zakres_r", "wlasny_f", "wlasny_r"))
      updateTextInput(session, id, value = "")
    updateCheckboxInput(session, "preferuj_3", value = FALSE)
    showNotification(tlumacz("ui_przywrocono"), duration = 4)
  })

  warunki <- function() {
    w <- list(na = input$na, mg = input$mg, dntp = input$dntp, oligo = input$oligo)
    if (anyNA(unlist(w)) || any(unlist(w) < 0) || w$oligo <= 0)
      stop(tlumacz("ui_blad_warunki"))
    w
  }

  # Pełny zestaw parametrów: domyślne progi (w tym progi dG struktur) nadpisane warunkami reakcji
  # z formularza. Potrzebny wszędzie tam, gdzie oceniamy startera, a nie tylko go liczymy.
  p_bazowe <- function() modifyList(domyslne(), warunki())

  sel <- reactiveVal(1L)
  observeEvent(input$wybor, sel(as.integer(input$wybor)))

  # --- BLAST: stan trzymamy w jednym obiekcie, bo zapytanie żyje dłużej niż jedno kliknięcie
  blast <- reactiveVal(NULL)
  zegar_teraz <- function() { zegar(); Sys.time() }
  zegar <- reactiveTimer(5000)       # tylko do odliczania na ekranie
  for (z in c("projekt", "sprawdz")) local({
    zz <- z
    observeEvent(input[[paste0("blast_reset_", zz)]], blast(NULL))
    observeEvent(input[[paste0("blast_start_", zz)]], uruchom_blast())
    observeEvent(input[[paste0("blast_wznow_", zz)]], { J(); showModal(modalDialog(
      title = tlumacz("ui_blast_modal"),
      textInput("blast_rid", tlumacz("ui_blast_rid_pole"), placeholder = tlumacz("ui_blast_rid_ph")),
      footer = tagList(modalButton(tlumacz("ui_anuluj")), actionButton("blast_rid_ok", tlumacz("ui_sprawdz"))))) })
  })

  # Startery podajemy wprost, dzięki czemu ten sam mechanizm obsługuje
  # zaprojektowaną parę i parę wpisaną w zakładce "Sprawdź własne".
  zacznij_blast <- function(f, r, produkt = NA_integer_, akcesja = NA_character_,
                            skad = "projekt", rid = NULL) {
    J()
    st <- list(rid = rid, start = Sys.time(), ostatnie = Sys.time() - 120,
               forward = f, reverse = r, skad = skad,
               dl_f = nchar(f), dl_r = nchar(r), produkt = produkt,
               akcesja = akcesja, baza = input$blast_baza, wynik = NULL, blad = NULL,
               # Przy odbiorze po numerze RID nie wiemy, z jakimi ustawieniami zapytanie poszło,
               # więc nie wmawiamy użytkownikowi bazy ani organizmu z aktualnych pól.
               uwaga_zakres = if (!is.null(rid)) tlumacz("ui_blast_zakres_rid")
                 else tlumacz("ui_blast_zakres", blast_bazy()[[input$blast_baza]],
                              if (nzchar(organizm()))
                                tlumacz("ui_blast_organizm_opis", blast_organizmy()[[organizm()]]) else ""))
    if (is.null(rid)) {
      st <- tryCatch({
        o <- blast_wyslij(f, r, input$blast_baza, organizm(), input$blast_email)
        modifyList(st, list(rid = o$rid, rtoe = o$rtoe))
      }, error = function(e) modifyList(st, list(blad = conditionMessage(e))))
    }
    blast(st)
  }
  # Skąd wziąć startery: z wybranej pary albo z pól w zakładce "Sprawdź własne"
  blast_zrodlo <- function() {
    if (identical(input$zakladka, "sprawdz")) {
      f <- tryCatch(czysc_starter(input$chk_f, "forward"), error = function(e) NULL)
      r <- tryCatch(czysc_starter(input$chk_r, "reverse"), error = function(e) NULL)
      if (is.null(f) || is.null(r)) return(NULL)
      # jeśli podano matrycę jako accession, umiemy odsiać produkt zamierzony
      akc <- NA_character_; prod <- NA_integer_
      sp <- tryCatch(sprawdzenie(), error = function(e) NULL)
      if (!is.null(sp) && is.null(sp$blad)) {
        if (!is.null(sp$akcesja) && !is.na(sp$akcesja)) akc <- sp$akcesja
        if (!is.null(sp$para) && !is.null(sp$para$produkty) && nrow(sp$para$produkty))
          prod <- as.integer(sp$para$produkty$produkt_pz[1])
      }
      return(list(f = f, r = r, produkt = prod, akcesja = akc, skad = "sprawdz"))
    }
    w <- wynik()
    if (is.null(w) || !is.null(w$blad) || !nrow(w$w)) return(NULL)
    i <- min(sel(), nrow(w$w)); x <- w$w[i, ]
    list(f = x$forward, r = x$reverse, produkt = x$produkt_pz, akcesja = w$akcesja, skad = "projekt")
  }
  uruchom_blast <- function(rid = NULL) {
    J()
    z <- blast_zrodlo()
    if (is.null(z)) { blast(list(blad = tlumacz("ui_blast_brak_pary"), skad = input$zakladka)); return() }
    zacznij_blast(z$f, z$r, z$produkt, z$akcesja, z$skad, rid)
  }


  observeEvent(input$blast_rid_ok, {
    removeModal()
    rid <- toupper(trimws(input$blast_rid))
    if (grepl("^[A-Z0-9_-]{5,}$", rid)) uruchom_blast(rid)
  })

  # Odpytywanie: NCBI prosi, by nie pytać o ten sam RID częściej niż raz na minutę
  observe({
    zegar()
    J()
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
        modifyList(st, list(blad = tlumacz("ui_blast_wygaslo", st$rid)))
      else modifyList(st, list(blad = tlumacz("ui_blast_blad_status", status)))
    }, error = function(e) modifyList(st, list(blad = tlumacz("ui_blast_blad_zapytania", conditionMessage(e)))))
    blast(nowy)
  })

  # Wszystko, co wpływa na wynik projektowania. Służy do rozpoznania, czy wyniki na ekranie
  # pasują jeszcze do tego, co jest w polach: pokazywanie starterów GAPDH, gdy w polu stoi już
  # ACTB, jest po prostu mylące.
  POLA_WYNIKU <- c("wejscie", "baza", "organizm", "tm_min", "tm_opt", "tm_max", "tm_roznica",
                   "dl_min", "dl_opt", "dl_max", "gc_min", "gc_max", "ile", "prod_min",
                   "prod_max", "zakres_f", "zakres_r", "wlasny_f", "wlasny_r", "preferuj_3",
                   "enz_f", "enz_r", "klamra_f", "klamra_r", "zlacza_reczne", "exon_tryb",
                   "izo_tryb", "tylko_cds", "na", "mg", "dntp", "oligo")
  sygnatura_wejscia <- function()
    paste(vapply(POLA_WYNIKU, function(id) {
      v <- input[[id]]
      if (is.null(v)) "" else paste(as.character(v), collapse = "\u001f")
    }, ""), collapse = "\u001e")

  # --- projektowanie
  wynik <- eventReactive(input$start, {
    J()
    withProgress(message = tlumacz("ui_szukam"), tryCatch({
      wej <- normalizuj_wejscie(input$wejscie)
      pola <- c("tm_min", "tm_opt", "tm_max", "tm_roznica", "dl_min", "dl_opt", "dl_max",
                "gc_min", "gc_max", "ile")
      p <- setNames(lapply(pola, function(id) input[[id]]), pola)
      p$produkt <- c(input$prod_min, input$prod_max)
      if (anyNA(unlist(p))) stop(tlumacz("ui_blad_param"))
      p <- c(p, warunki(), list(zakres_f = zakres(input$zakres_f, "F"), zakres_r = zakres(input$zakres_r, "R"),
                                wlasny_f = pusty_na_null(input$wlasny_f), wlasny_r = pusty_na_null(input$wlasny_r),
                                preferuj_3 = input$preferuj_3))
      ogon_f <- zbuduj_ogon(input$enz_f, input$klamra_f)
      ogon_r <- zbuduj_ogon(input$enz_r, input$klamra_r)
      z <- transkrypt_z_wejscia(wej, taxid = organizm())
      tr <- z$tr; gen <- z$gen; rekordy_genu <- z$rekordy
      szablon <- tr$seq
      if (nchar(szablon) > 20000) stop(tlumacz("ui_blad_20k"))
      if (p$ile < 1 || p$ile > 30) stop(tlumacz("ui_blad_ile"))
      baza <- normalizuj_baze(input$baza)

      # Granice eksonów: z adnotacji rekordu NCBI plus wpisane ręcznie
      reczne <- zlacza_z_pola(input$zlacza_reczne)
      if (any(reczne < 1 | reczne >= nchar(szablon)))
        stop(tlumacz("blad_granica_zakres", nchar(szablon) - 1L))
      zl <- sort(unique(c(tr$zlacza, reczne)))

      # Ograniczenie do regionu kodującego: zawężamy zakresy obu starterów.
      # Jeśli użytkownik wpisał własne zakresy, bierzemy część wspólną.
      if (isTRUE(input$tylko_cds)) {
        if (is.null(tr$cds)) stop(tlumacz("ui_blad_bez_cds"))
        przeciecie <- function(z) if (is.null(z)) unname(tr$cds)
          else c(max(z[1], tr$cds[["od"]]), min(z[2], tr$cds[["do"]]))
        p$zakres_f <- przeciecie(p$zakres_f)
        p$zakres_r <- przeciecie(p$zakres_r)
        if (p$zakres_f[1] >= p$zakres_f[2] || p$zakres_r[1] >= p$zakres_r[2])
          stop(tlumacz("ui_blad_cds_pusty"))
      }
      if (input$exon_tryb != "brak" && !length(zl)) stop(brak_granic(tr))

      # Izoformy genu z NCBI
      inne <- list(); izo <- NULL
      if (input$izo_tryb != "brak") {
        if (is.na(tr$geneid)) stop(tlumacz("ui_blad_izo_acc"))
        inne <- tryCatch(if (length(rekordy_genu)) rekordy_genu else pobierz_izoformy(tr$geneid), error = function(e)
          stop(tlumacz("ui_blad_izo_pobranie"), call. = FALSE))
        izo <- sekwencje_izoform(tr, inne)
        if (length(izo) < 2) stop(tlumacz("ui_blad_izo_brak"))
      }
      p <- c(p, list(zlacza = zl, exon_tryb = input$exon_tryb, izoformy = izo,
                     izo_tryb = if (!is.null(izo) && input$izo_tryb == "wszystkie") "wszystkie" else "brak"))
      uwaga <- tlumacz("ui_brak_par")
      w <- withCallingHandlers(
        if (is.null(baza)) do.call(zaprojektuj_startery, c(list(szablon), p))
        else do.call(zaprojektuj_specyficzne, c(list(szablon, rozwin_baze(baza, organizm())), p)),
        message = function(m) { uwaga <<- conditionMessage(m); invokeRestart("muffleMessage") })
      if (nrow(w)) w <- dodaj_ogony(w, ogon_f, ogon_r, p)
      enz <- unique(c(input$enz_f, input$enz_r)); enz <- enz[nzchar(enz)]
      list(w = w, szablon = szablon, n = nchar(szablon), uwaga = uwaga, enz = enz, zl = zl,
           akcesja = tr$nazwa, diag = attr(w, "diagnostyka"), gen = gen, uzyty = tr$nazwa,
           mane = isTRUE(tr$mane), sygnatura = sygnatura_wejscia(),
           izo = if (!is.null(izo)) tabela_izoform(tr, inne))
    }, error = function(e) {
      tekst <- conditionMessage(e)
      if (grepl("cannot open", tekst))
        tekst <- tlumacz("ui_blad_ncbi")
      list(blad = tekst)
    }))
  })
  observeEvent(wynik(), { sel(1L); zapisz_w_adresie() })

  output$wyniki <- renderUI({
    J()
    if (input$start == 0) return(div(class = "karta",
      tags$b(tlumacz("ui_start_naglowek")),
      div(class = "uwaga", tlumacz("ui_start_opis")),
      div(class = "start-chipy",
        actionLink("pr_gapdh", tlumacz("ui_start_gapdh")),
        actionLink("pr_tp53", tlumacz("ui_start_tp53")),
        actionLink("pr_losowa", tlumacz("ui_start_losowa")))))
    r <- wynik()
    nieaktualne <- !is.null(r$sygnatura) && !identical(r$sygnatura, sygnatura_wejscia())
    pasek <- if (nieaktualne) div(class = "panel nieaktualne", tlumacz("ui_wyniki_nieaktualne"))
    if (!is.null(r$blad)) return(tagList(pasek, div(class = "panel zle", r$blad)))
    if (!nrow(r$w)) return(tagList(pasek, div(class = "panel", div(class = "uwaga zle", r$uwaga), lejek(r$diag))))
    tagList(
      pasek,
      div(class = "mapa mapa-przewijana",
        div(class = "opis", paste(tlumacz("ui_matryca"), r$n, tlumacz("ui_mapa_opis"),
                                  if (length(r$zl)) tlumacz("ui_mapa_zlacza"))),
        mapka(r$w, r$n, r$zl)),
      if (!is.null(r$gen)) div(class = "mapa",
        div(class = "uwaga ok", tlumacz("ui_wybrany_transkrypt", r$uzyty, r$gen$nazwa,
                                        r$gen$opis, r$gen$organizm),
            " ",
            if (r$mane) tlumacz("ui_transkrypt_mane") else tlumacz("ui_transkrypt_bez_mane"))),
      # Przy 25 izoformach (np. TP53) ta tabela spychała tabelę par poniżej ekranu, a jest
      # materiałem do sprawdzenia, nie wynikiem. Krótkie listy zostają otwarte.
      if (!is.null(r$izo)) div(class = "mapa",
        if (nrow(r$izo) > 6)
          tags$details(tags$summary(tlumacz("ui_izoformy_genu", nrow(r$izo))), tabela_html(r$izo))
        else tagList(tags$b(tlumacz("ui_izoformy_genu", nrow(r$izo))), tabela_html(r$izo))),
      downloadButton("csv", tlumacz("ui_pobierz_csv")),
      # Format pod polskiego Excela (średnik, przecinek dziesiętny) jest źle czytany
      # w angielskim Excelu, w R i w Pythonie, więc to musi być wybór, a nie domyślność języka.
      div(class = "csv-format",
        selectInput("csv_format", NULL, width = "100%", selected = "auto",
                    choices = setNames(c("auto", "pl", "std"),
                                       c(tlumacz("ui_csv_auto"), tlumacz("ui_csv_pl"),
                                         tlumacz("ui_csv_std"))))),
      # Matryca z nieznanymi zasadami: produkt je obejmuje, więc nie wiadomo, co się powieli.
      if (!is.null(r$w$n_w_produkcie) && any(r$w$n_w_produkcie > 0))
        div(class = "uwaga", tlumacz("ui_n_w_produkcie",
                                     sum(r$w$n_w_produkcie > 0), nrow(r$w))),
      tabela_porownawcza(r$w, r$zl, if (is.null(input$polimeraza)) "taq" else input$polimeraza),
      uiOutput("szczegoly"))
  })

  output$szczegoly <- renderUI({
    J()
    r <- wynik()
    req(is.null(r$blad), nrow(r$w) > 0)
    i <- min(sel(), nrow(r$w)); x <- r$w[i, ]
    amplikon <- substr(r$szablon, x$start_f, x$koniec_r)
    ciecia <- ciecia_enzymow(amplikon)
    pokaz <- union(r$enz, input$enz_pokaz)
    ostrz <- lapply(r$enz, function(e)
      if (ciecia[[e]] > 0)
        div(class = "uwaga zle", tlumacz("ui_enz_tnie", e, ciecia[[e]]))
      else div(class = "uwaga ok", tlumacz("ui_enz_nie_tnie", e)))
    # Ogony 5' nie wchodza do oceny przylaczania (silnik dobiera startery po czesci
    # matrycowej), ale w probowce sa. Kazde miejsce restrykcyjne jest palindromem, wiec ten
    # sam enzym na obu starterach zawsze tworzy dimer - dla NotI az -13,5 kcal/mol.
    psuja <- ogony_psuja(x, p_bazowe())
    ostrz_ogony <- if (!is.null(psuja)) div(class = "uwaga zle",
      tags$b(tlumacz("ui_ogony_psuja")),
      tags$ul(lapply(psuja, tags$li)),
      tlumacz("ui_ogony_rada"))
    rozmiar <- if (x$produkt_calk != x$produkt_pz)
      tlumacz("ui_produkt_z_ogonami", x$produkt_pz, x$produkt_calk) else tlumacz("ui_produkt_pz", x$produkt_pz)
    div(class = "karta szczegoly",
      div(class = "gora", tags$b(tlumacz("ui_wybrana_para", i)), span(rozmiar)),
      if (!is.null(x$uboczne))
        (if (x$uboczne == 0) div(class = "uwaga ok", tlumacz("ui_brak_ubocznych"))
         else div(class = "uwaga zle", tlumacz("ui_sa_uboczne", x$uboczne, x$gdzie))),
      div(class = "kolumny",
        div(
          starter_ui("Forward", "", x$ogon_f, x$forward, x$tm_f, x$tm_f_pelny, x$gc_f, paste(tlumacz("ui_od_pozycji"), x$start_f)),
          starter_ui("Reverse", "rev", x$ogon_r, x$reverse, x$tm_r, x$tm_r_pelny, x$gc_r, paste(tlumacz("ui_do_pozycji"), x$koniec_r)),
          # Dla Taq jedna liczba z reguły kciuka, dla polimerazy korygującej zakres między
          # regułą dla Taq a regułą NEB — bo ta druga odnosi się do ich modelu Tm, nie naszego.
          if (identical(input$polimeraza, "korekta"))
            tagList(div(class = "opis", tlumacz("ui_ta_zakres",
                                                ta_dolne(x$tm_f, x$tm_r), ta_gorne(x$tm_f, x$tm_r))),
                    div(class = "uwaga", tlumacz("ui_ta_korekta")))
          else div(class = "opis", tlumacz("ui_ta_opis", x$ta)),
          ostrz, ostrz_ogony,
          opis_zlacz(x, r$zl), opis_izo(x, pelny = TRUE),
          div(class = "uwaga",
              tags$b(tlumacz("ui_tna_raz")), paste(c(names(ciecia)[ciecia == 1], if (!any(ciecia == 1)) tlumacz("ui_zaden")), collapse = ", ")),
          # Enzymy tnące kilka razy trzeba wymienić osobno: bez tego znikały z obu list
          # i przy klonowaniu wyglądałoby to tak, jakby ich w ogóle nie sprawdzono.
          if (any(ciecia > 1)) div(class = "uwaga",
              tags$b(tlumacz("ui_tna_wiele")),
              paste(sprintf("%s (%d\u00d7)", names(ciecia)[ciecia > 1], ciecia[ciecia > 1]),
                    collapse = ", ")),
          div(class = "uwaga",
              tags$b(tlumacz("ui_nie_tna")), paste(c(names(ciecia)[ciecia == 0], if (!any(ciecia == 0)) tlumacz("ui_zaden")), collapse = ", "))),
        div(class = "zel", HTML(zel_svg(x$produkt_calk)),
            div(class = "opis", tlumacz("ui_zel")))),
      HTML(widok_sekwencji(r$szablon, x, enzymy = pokaz, zlacza = r$zl)), legenda(),
      div(class = "przyciski",
        tags$button(tlumacz("ui_kopiuj_produkt"), class = "kopiuj", type = "button", onclick = "kopiuj(this)",
                    `data-seq` = sekwencja_produktu(r$szablon, x)),
        # Plik niesie wybrana pare, nie wszystkie - numer w nazwie przycisku mowi to wprost
        downloadButton("zamowienie", tlumacz("ui_pobierz_zamowienie", i))),
      blast_ui(blast(), zegar_teraz(), "projekt", x$forward, x$reverse, organizm()))
  })

  output$csv <- downloadHandler("wyniki.csv",
    function(plik) zapisz_csv(wynik()$w, plik, format = input$csv_format))

  output$zamowienie <- downloadHandler(
    filename = function() sprintf("startery_para%d.csv", min(sel(), nrow(wynik()$w))),
    content = function(plik) {
      r <- wynik(); i <- min(sel(), nrow(r$w)); x <- r$w[i, ]
      pelne <- c(x$forward_pelny, x$reverse_pelny)
      # Firmy syntezujące pytają o skalę i oczyszczanie, więc plik niesie je od razu.
      # Dla zwykłego PCR wystarczy najmniejsza skala i odsolenie; dla sond czy klonowania
      # trzeba to zmienić ręcznie, i dlatego są to kolumny, a nie liczby ukryte w kodzie.
      zapisz_csv(setNames(data.frame(
        sprintf("Para%d_%s", i, c("F", "R")), pelne, nchar(pelne), c(x$tm_f, x$tm_r),
        rep("25 nmol", 2), rep(tlumacz("ui_odsolenie"), 2), stringsAsFactors = FALSE),
        vapply(c("csv_nazwa", "csv_sekwencja", "csv_dlugosc_nt", "csv_tm",
                 "csv_skala", "csv_oczyszczanie"), tlumacz, "", USE.NAMES = FALSE)),
        plik, naglowki = FALSE)
    })

  # --- kalkulator mieszaniny i cykli
  # Skład zależy od wybranej polimerazy (bufor 5× albo 10×, inne stężenie starterów i enzymu)
  # oraz od tego, ile Mg2+ ma być w reakcji. Zmiana polimerazy przestawia pola na nowe
  # wartości domyślne - to celowe, bo to jest inny protokół, a nie inna liczba w tym samym.
  SK <- reactive({
    pol <- if (is.null(input$polimeraza)) "taq" else input$polimeraza
    domyslne_skladniki(pol, mg_docelowe = input$mg)
  })

  output$pola_skladnikow <- renderUI({
    J()
    sk <- SK()
    lapply(seq_len(nrow(sk)), function(i) {
      tagList(
        div(class = "opis", sk$nazwa[i]),
        div(class = "dwa",
          numericInput(paste0("sk_wyj_", i), paste(tlumacz("ui_wyjsciowe"), sk$jedn_wyj[i]), sk$wyjsciowe[i]),
          numericInput(paste0("sk_kon_", i),
                       paste(if (sk$tryb[i] == "ilosc") tlumacz("ui_na_reakcje") else tlumacz("ui_koncowe"), sk$jedn_konc[i]),
                       sk$koncowe[i])))
    })
  })

  kalkulacja <- reactive({
    J()
    tryCatch({
      sk <- SK()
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
      if (is.null(ta) || is.null(produkt)) stop(tlumacz("ui_blad_ta_produkt"))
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
    J()
    k <- kalkulacja()
    if (!is.null(k$blad)) return(div(class = "panel zle", k$blad))
    m <- k$m
    # Dwa miejsca po przecinku wystarczają prawie zawsze, ale objętość polimerazy bywa
    # ułamkiem w rodzaju 0,125 µl i zaokrąglenie do 0,12 jest już inną liczbą niż
    # w protokole. Trzecie miejsce pokazujemy tylko wtedy, gdy coś zmienia.
    liczby <- function(x) formatC(x, format = "f",
                                  digits = if (any(abs(x - round(x, 2)) > 1e-9)) 3 else 2)
    wiersze <- lapply(seq_len(nrow(m$tabela)), function(i) {
      osobno <- m$tabela$nazwa[i] %in% m$osobno
      tags$tr(
        tags$td(m$tabela$nazwa[i]),
        tags$td(liczby(m$tabela$objetosc[i])),
        tags$td(if (osobno) "—" else liczby(m$tabela$na_mieszanine[i])))
    })
    div(
      div(class = "mapa",
        tags$b(tlumacz("ui_mieszanina")),
        div(class = "opis", tlumacz("ui_podsumowanie_mieszaniny",
          m$n_reakcji, m$v_reakcji, m$zapas_proc, formatC(m$mnoznik, format = "f", digits = 1))),
        if (m$za_duzo) div(class = "uwaga zle", sprintf(
          tlumacz("ui_za_duzo"),
          liczby(m$suma_skladnikow), m$v_reakcji)),
        tags$table(class = "tab",
          tags$thead(tags$tr(tags$th(tlumacz("ui_skladnik")), tags$th(tlumacz("ui_na_1_reakcje")),
                             tags$th(tlumacz("ui_na_mieszanine")))),
          tags$tbody(wiersze,
            tags$tr(class = "razem",
              tags$td(tags$b(tlumacz("ui_razem"))),
              tags$td(tags$b(liczby(m$v_reakcji))),
              tags$td(tags$b(liczby(m$razem_mieszaniny)))))),
        # najważniejsza liczba przy stole: ile wspólnej mieszaniny trafia do jednej probówki
        div(class = "uwaga", if (length(m$osobno))
          tlumacz("ui_na_probowke", liczby(m$na_probowke),
                  paste(sprintf("%s %s \u00b5l", m$osobno, liczby(m$osobno_v)), collapse = ", "))
          else tlumacz("ui_na_probowke_bez", liczby(m$na_probowke))),
        if (length(m$osobno))
          div(class = "opis", tlumacz("ui_osobno", paste(m$osobno, collapse = ", "))),
        # Skąd biorą się te liczby i dlaczego wiersz MgCl2 bywa zerem.
        local({
          pol <- POLIMERAZY[[if (is.null(input$polimeraza)) "taq" else input$polimeraza]]
          cel <- input$mg
          tagList(
            div(class = "opis", tlumacz("ui_mix_zrodlo", pol$zrodlo, pol$bufor_x, pol$mg_w_buforze)),
            if (!is.null(cel) && is.finite(cel) && cel < pol$mg_w_buforze)
              div(class = "uwaga", tlumacz("ui_mix_mg_nizej", cel, pol$mg_w_buforze)))
        }),
        div(class = "przyciski",
          tags$button(tlumacz("ui_kopiuj_mieszanine"), class = "kopiuj", type = "button", onclick = "kopiuj(this)",
            `data-seq` = paste(c(tlumacz("ui_kopia_mieszaniny",
                                         m$n_reakcji, m$v_reakcji, m$zapas_proc),
              sprintf("%s: %s ul na reakcje, %s ul na mieszanine", m$tabela$nazwa,
                      liczby(m$tabela$objetosc),
                      ifelse(m$tabela$nazwa %in% m$osobno, "-", liczby(m$tabela$na_mieszanine))),
              sprintf("%s: %s ul / %s ul", tlumacz("ui_razem"),
                      liczby(m$v_reakcji), liczby(m$razem_mieszaniny)),
              if (length(m$osobno))
                tlumacz("ui_na_probowke", liczby(m$na_probowke),
                        paste(sprintf("%s %s ul", m$osobno, liczby(m$osobno_v)), collapse = ", "))
              else tlumacz("ui_na_probowke_bez", liczby(m$na_probowke))),
              collapse = "\n")))),

      div(class = "mapa",
        tags$b(tlumacz("ui_program")),
        # Trzy stany, nie dwa. Gdy "weź z pary" jest zaznaczone, a pary jeszcze nie ma,
        # liczby pochodzą z wartości domyślnych — napis "wpisane ręcznie" był wtedy nieprawdą,
        # bo użytkownik niczego nie wpisywał, a pola do wpisania są w tym stanie ukryte.
        div(class = "opis", if (k$z_pary)
          tlumacz("ui_prog_z_pary", k$ta, as.integer(k$produkt), k$para)
          else if (isTRUE(input$pcr_z_pary))
            tlumacz("ui_prog_domyslne", k$ta, as.integer(k$produkt))
          else tlumacz("ui_prog_recznie", k$ta, as.integer(k$produkt))),
        if (isTRUE(input$pcr_z_pary) && !k$z_pary)
          div(class = "uwaga", tlumacz("ui_prog_brak_pary", tlumacz("ui_pcr_z_pary"))),
        tags$table(class = "tab",
          tags$thead(tags$tr(tags$th(tlumacz("ui_lejek_etap")), tags$th(tlumacz("ui_temperatura")), tags$th(tlumacz("ui_czas")), tags$th(tlumacz("ui_cykle")))),
          tags$tbody(lapply(seq_len(nrow(k$prog)), function(i) tags$tr(
            tags$td(k$prog$etap[i]), tags$td(k$prog$temperatura[i]),
            tags$td(k$prog$czas[i]), tags$td(k$prog$cykle[i]))))),
        div(class = "opis", tlumacz("ui_czas_programu",
                                    round(k$czas))),
        # Ta liczymy regułą kciuka dla Taq; producenci polimeraz korygujących mają własną
        if (identical(input$polimeraza, "korekta"))
          div(class = "uwaga", tlumacz("ui_prog_korekta")),
        div(class = "uwaga zle", tags$b(tlumacz("ui_nie_protokol")),
            tlumacz("ui_nie_protokol2"),
            tlumacz("ui_nie_protokol3"))))
  })

  # --- sprawdzanie własnych starterów
  sprawdzenie <- eventReactive(input$sprawdz, {
    J()
    tryCatch({
      p <- warunki()
      f <- if (nzchar(trimws(input$chk_f))) czysc_starter(input$chk_f, "forward")
      r <- if (nzchar(trimws(input$chk_r))) czysc_starter(input$chk_r, "reverse")
      if (is.null(f) && is.null(r)) stop(tlumacz("ui_blad_jeden_starter"))
      szablon <- NULL; akcesja2 <- NA_character_
      if (nzchar(trimws(input$szablon2))) {
        z2 <- transkrypt_z_wejscia(normalizuj_wejscie(input$szablon2), taxid = organizm())
        szablon <- z2$tr$seq
        akcesja2 <- z2$tr$nazwa
        if (nchar(szablon) > 20000) stop(tlumacz("ui_blad_20k"))
      }
      opisz <- function(nazwa, s) if (!is.null(s))
        list(nazwa = nazwa, a = analiza_startera(s, p), traf = if (!is.null(szablon)) dopasowania(s, szablon))
      st <- Filter(Negate(is.null), list(opisz("Forward", f), opisz("Reverse", r)))
      para <- NULL
      if (!is.null(f) && !is.null(r)) {
        af <- st[[1]]$a; ar <- st[[2]]$a
        rys <- najlepszy_dimer(f, r, p = p)
        rys$linie <- rysuj_dimer(f, r, rys$przesuniecie)
        para <- list(dtm = abs(af$tm - ar$tm), tm_f = af$tm, tm_r = ar$tm, rys = rys,
                     f = f, r = r,
                     dimer_dg = dg_dimer(f, r, FALSE, p$na, p$mg, p$dntp),
                     dimer3_dg = dg_dimer(f, r, TRUE, p$na, p$mg, p$dntp),
                     produkty = if (!is.null(szablon)) produkty_pary(st[[1]]$traf, st[[2]]$traf, nchar(f), nchar(r)))
      }
      list(startery = st, para = para, ma_szablon = !is.null(szablon), akcesja = akcesja2)
    }, error = function(e) {
      tekst <- conditionMessage(e)
      if (grepl("cannot open", tekst)) tekst <- tlumacz("ui_blad_ncbi")
      list(blad = tekst)
    })
  })

  output$sprawdzenie <- renderUI({
    J()
    if (input$sprawdz == 0) return(div(class = "panel",
      tlumacz("ui_pusto_sprawdz")))
    r <- sprawdzenie()
    if (!is.null(r$blad)) return(div(class = "panel zle", r$blad))
    tagList(
      lapply(r$startery, function(s) {
        a <- s$a
        w <- werdykt_startera(a, p_bazowe())
        traf <- if (!r$ma_szablon) NULL else if (!nrow(s$traf)) div(class = "uwaga zle",
          tlumacz("ui_brak_miejsca"))
        else { ile <- seq_len(min(8, nrow(s$traf)))
          tabela_html(setNames(data.frame(
            sprintf("%d–%d", s$traf$poz, s$traf$poz + a$dl - 1L)[ile],
            ifelse(s$traf$nic == "+", tlumacz("ui_jak_forward"), tlumacz("ui_jak_reverse"))[ile],
            s$traf$niedop[ile]),
            c(tlumacz("ui_kol_pozycja"), tlumacz("ui_kol_orientacja"), tlumacz("ui_niedopasowania")))) }
        pr <- p_bazowe()
        div(class = paste("karta sprawdz-karta", if (w$stan != "ok") paste0("werd-", w$stan)),
          div(class = "gora", tags$b(s$nazwa),
              span(class = paste0("werdykt werd-", w$stan), tlumacz(WERDYKT_TEKST[[w$stan]])),
              span(sprintf("%d nt", a$dl))),
          div(class = "seq", paste0("5'-", a$seq, "-3'")),
          div(chip(a$dl >= 18 && a$dl <= 25, tlumacz("ui_dlugosc_nt", a$dl)),
              chip(a$gc >= 40 && a$gc <= 60, sprintf("GC %.1f%%", a$gc)),
              chip(a$tm >= 55 && a$tm <= 65, sprintf("Tm %.1f °C", a$tm)),
              chip(a$klamra && a$gc3 <= 3, tlumacz("ui_koniec3_opis", substr(a$seq, a$dl, a$dl), a$gc3)),
              chip(a$spinka_dg > pr$dg_spinka_max, tlumacz("ui_spinka_dg", dg_pokaz(a$spinka_dg))),
              chip(a$dimer_dg > pr$dg_dimer_max, tlumacz("ui_self_dg", dg_pokaz(a$dimer_dg))),
              chip(a$dimer3_dg > pr$dg_dimer3_max, tlumacz("ui_self3_dg", dg_pokaz(a$dimer3_dg))),
              chip(is.na(a$dg3) || a$dg3 > -9, tlumacz("ui_dg3", a$dg3)),
              if (a$seria >= 4) chip(a$seria < 5, tlumacz("ui_seria_zasad", a$seria)),
              if (a$dinukl >= 4) chip(FALSE, tlumacz("ui_dinukl_chip", a$dinukl))),
          if (length(w$powody)) tags$ul(class = "powody", lapply(w$powody, tags$li)),
          rysunki_startera(a$seq, pr),
          traf)
      }),
      if (!is.null(r$para)) {
        pa <- r$para
        pr <- p_bazowe()
        div(class = "karta sprawdz-karta",
          div(class = "gora", tags$b(tlumacz("ui_kol_para"))),
          div(chip(pa$dtm <= 3, tlumacz("ui_roznica_tm", pa$dtm)),
              chip(pa$dimer_dg > pr$dg_dimer_max, tlumacz("ui_fr_dg", dg_pokaz(pa$dimer_dg))),
              chip(pa$dimer3_dg > pr$dg_dimer3_max, tlumacz("ui_fr3_dg", dg_pokaz(pa$dimer3_dg))),
              # Ta regułą właściwą dla wybranej polimerazy, tak samo jak w zakładce
              # projektowania - wcześniej tu zawsze liczyła się reguła dla Taq.
              chip(TRUE, sprintf("Ta ≈ %s °C",
                   ta_tekst(pa$tm_f, pa$tm_r,
                            if (is.null(input$polimeraza)) "taq" else input$polimeraza)))),
          if (!is.null(pa$rys) && pa$rys$dg <= DG_RYSUNKU) tags$details(
            tags$summary(tlumacz("ui_pokaz_fr",
                                 pa$rys$ciag, pa$rys$pary, pa$rys$dg)),
            rysunek_html(pa$rys$linie,
              tlumacz("ui_opis_fr"))),
          if (r$ma_szablon) {
            if (is.null(pa$produkty) || !nrow(pa$produkty))
              div(class = "uwaga zle", tlumacz("ui_brak_produktu"))
            else tabela_html(setNames(
              data.frame(pa$produkty$od, pa$produkty$do, pa$produkty$produkt_pz,
                         pa$produkty$niedop_f, pa$produkty$niedop_r),
              c(tlumacz("ui_kol_od"), tlumacz("ui_kol_do"), tlumacz("ui_dlugosc_pz"), tlumacz("ui_niedop_f"), tlumacz("ui_niedop_r"))))
          })
      },
      # panel BLAST w osobnej karcie, żeby nie wisiał na tle strony jak w zakładce projektowania,
      # gdzie siedzi w karcie wybranej pary
      local({
        bl <- blast_ui(blast(), zegar_teraz(), "sprawdz",
                       r$para$f, r$para$r, organizm())
        if (!is.null(bl)) div(class = "karta sprawdz-karta", bl)
      }))
  })

  # --- panel wielu genów
  # Każdy gen to osobne zapytanie do NCBI i osobne projektowanie; dopiero potem wybieramy
  # po jednej parze tak, żeby cały zestaw dał się puścić razem.
  panel_dane <- eventReactive(input$panel_start, {
    J()
    tryCatch({
      lista <- parsuj_liste_genow(input$panel_geny)
      if (!length(lista)) stop(tlumacz("ui_panel_blad_pusto"))
      if (length(lista) > PANEL_MAKS_GENOW) stop(tlumacz("ui_panel_blad_za_duzo", PANEL_MAKS_GENOW))
      prod <- c(input$panel_prod_min, input$panel_prod_max)
      if (anyNA(prod)) stop(tlumacz("ui_blad_param"))
      p <- warunki()
      geny <- list(); bledy <- list()
      withProgress(message = tlumacz("ui_panel_szukam"), value = 0, {
        for (nazwa in lista) {
          incProgress(1 / length(lista), detail = nazwa)
          res <- tryCatch({
            z <- transkrypt_z_wejscia(normalizuj_wejscie(nazwa), maks = 8, taxid = organizm())
            tr <- z$tr
            if (isTRUE(input$panel_qpcr) && !length(tr$zlacza)) stop(brak_granic(tr), call. = FALSE)
            uwaga <- tlumacz("ui_brak_par")
            w <- withCallingHandlers(
              do.call(zaprojektuj_startery, c(list(tr$seq),
                list(produkt = prod, ile = 15, zlacza = tr$zlacza,
                     exon_tryb = if (isTRUE(input$panel_qpcr)) "miedzy" else "brak"), p)),
              message = function(m) { uwaga <<- trimws(conditionMessage(m)); invokeRestart("muffleMessage") })
            if (!nrow(w)) stop(uwaga, call. = FALSE)
            list(gen = if (!is.null(z$gen)) z$gen$nazwa else nazwa,
                 transkrypt = if (is.na(tr$nazwa)) nazwa else tr$nazwa, pary = w, seq = tr$seq)
          }, error = function(e) {
            tekst <- conditionMessage(e)
            if (grepl("cannot open", tekst)) tekst <- tlumacz("ui_blad_ncbi")
            structure(list(powod = tekst), class = "blad_genu")
          })
          if (inherits(res, "blad_genu"))
            bledy[[length(bledy) + 1L]] <- data.frame(gen = nazwa, powod = res$powod,
                                                      stringsAsFactors = FALSE)
          else geny[[length(geny) + 1L]] <- res
        }
      })
      if (!length(geny)) stop(tlumacz("ui_panel_nic"))
      mux <- isTRUE(input$panel_multipleks)
      roznica <- if (mux) input$panel_roznica else PANEL_MIN_ROZNICA_PZ
      if (mux && (is.null(roznica) || is.na(roznica) || roznica < 0)) stop(tlumacz("ui_blad_param"))
      r <- zbuduj_panel(geny, input$panel_rozrzut, multipleks = mux, min_roznica = roznica)
      r$pominiete <- rbind(r$pominiete, do.call(rbind, bledy))
      r$razem <- length(lista)
      r
    }, error = function(e) {
      tekst <- conditionMessage(e)
      if (grepl("cannot open", tekst)) tekst <- tlumacz("ui_blad_ncbi")
      list(blad = tekst)
    })
  })

  output$panel_wynik <- renderUI({
    J()
    if (input$panel_start == 0) return(div(class = "panel", tlumacz("ui_panel_pusto")))
    r <- panel_dane()
    if (!is.null(r$blad)) return(div(class = "panel zle", r$blad))
    pominiete <- if (nrow(r$pominiete)) div(class = "mapa",
      tags$b(tlumacz("ui_panel_pominiete")),
      div(class = "por-wrap", tabela_html(setNames(r$pominiete,
                           c(tlumacz("ui_panel_kol_gen"), tlumacz("ui_panel_powod"))))))
    if (is.null(r$wybrane))
      return(tagList(div(class = "panel zle", tlumacz("ui_panel_nic")), pominiete))
    w <- r$wybrane
    tagList(
      div(class = "mapa",
        tags$b(tlumacz(if (isTRUE(r$multipleks)) "ui_panel_naglowek_mux" else "ui_panel_naglowek")),
        div(class = "uwaga ok", tlumacz("ui_panel_podsumowanie", nrow(w), r$razem, r$ta, r$rozrzut)),
        if (r$zmienione > 0) div(class = "opis", tlumacz("ui_panel_zmienione", r$zmienione)),
        # Kolumna granic eksonów pojawia się, gdy silnik je znał. Bez niej przy zaznaczonym
        # "qPCR: omijać DNA genomowe" nie było po wyniku widać, czy pary faktycznie
        # przechodzą przez granicę.
        local({
          pol <- if (is.null(input$polimeraza)) "taq" else input$polimeraza
          d <- data.frame(w$gen, w$transkrypt, w$produkt_pz, w$forward, w$reverse,
                          sprintf("%.1f / %.1f", w$tm_f, w$tm_r),
                          ta_tekst(w$tm_f, w$tm_r, pol), stringsAsFactors = FALSE)
          n <- c(tlumacz("ui_panel_kol_gen"), tlumacz("ui_kol_transkrypt"), tlumacz("ui_produkt_kol"),
                 "Forward", "Reverse", tlumacz("ui_kol_tm_fr"), "Ta")
          if (!is.null(w$zlacza_miedzy) && !all(is.na(w$zlacza_miedzy))) {
            d <- cbind(d, ifelse(is.na(w$zlacza_miedzy), "?",
                                 ifelse(w$zlacza_miedzy == 0L, tlumacz("ui_granice_gdna"),
                                        as.character(w$zlacza_miedzy))))
            n <- c(n, tlumacz("ui_granice"))
          }
          div(class = "por-wrap", tabela_html(setNames(d, n)))
        }),
        # w multipleksie wszystko leci jedną ścieżką, więc żel od razu pokazuje, czy prążki
        # da się rozdzielić; przy jednej parze na studzienkę nie miałby sensu
        if (isTRUE(r$multipleks)) div(class = "zel zel-panelu",
          HTML(zel_panelu_svg(w$produkt_pz, w$gen)),
          div(class = "opis", tlumacz("ui_panel_zel"))),
        div(class = "przyciski", downloadButton("panel_csv", tlumacz("ui_panel_pobierz")))),
      div(class = "mapa",
        if (!nrow(r$kolizje)) div(class = "uwaga ok", tlumacz("ui_panel_brak_kolizji"))
        else tagList(
          # bez czerwieni: przy jednej parze na studzienkę to informacja, nie usterka
          div(class = "uwaga", tlumacz("ui_panel_sa_kolizje", nrow(r$kolizje))),
          tabela_html(setNames(data.frame(
            sprintf("%s %s + %s %s", r$kolizje$gen_a, r$kolizje$starter_a,
                    r$kolizje$gen_b, r$kolizje$starter_b),
            sprintf("%.1f", r$kolizje$dg), sprintf("%.1f", r$kolizje$dg3), stringsAsFactors = FALSE),
            c(tlumacz("ui_kol_startery"), tlumacz("ui_panel_kol_ciag"),
              tlumacz("ui_panel_kol_koniec3"))))),
        if (!is.null(r$krzyzowe)) (if (!nrow(r$krzyzowe))
            div(class = "uwaga ok", tlumacz("ui_panel_brak_krzyzowych"))
          else tagList(
            div(class = "uwaga zle", tlumacz("ui_panel_sa_krzyzowe", nrow(r$krzyzowe))),
            div(class = "por-wrap", tabela_html(setNames(
              head(r$krzyzowe, 10)[, c("gen", "cel", "startery", "produkt_pz")],
              c(tlumacz("ui_panel_kol_startery_genu"), tlumacz("ui_panel_kol_cel"),
                tlumacz("ui_kol_startery"), tlumacz("ui_produkt_kol"))))))),
        div(class = "opis", tlumacz("ui_panel_uwaga"))),
      pominiete)
  })

  output$panel_csv <- downloadHandler("panel.csv", function(plik) {
    w <- panel_dane()$wybrane
    seqs <- as.vector(rbind(w$forward, w$reverse))
    zapisz_csv(setNames(data.frame(
      paste0(rep(w$gen, each = 2), c("_F", "_R")), seqs, nchar(seqs),
      as.vector(rbind(w$tm_f, w$tm_r)), rep(w$produkt_pz, each = 2), rep(w$ta, each = 2),
      stringsAsFactors = FALSE),
      vapply(c("csv_nazwa", "csv_sekwencja", "csv_dlugosc_nt", "csv_tm",
               "csv_produkt", "csv_ta"), tlumacz, "", USE.NAMES = FALSE)),
      plik, naglowki = FALSE)
  })
}

# store = "url": caly stan siedzi w adresie, nic nie zapisujemy po stronie serwera.
shinyApp(ui, server, enableBookmarking = "url")
