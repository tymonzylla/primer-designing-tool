# Aplikacja Shiny. Uruchom z folderu projektu: Rscript -e 'shiny::runApp(".", launch.browser=TRUE)'
library(shiny)
source("R/primer_design.R")
source("R/specificity.R")

styl <- "
@import url('https://fonts.googleapis.com/css2?family=IBM+Plex+Mono&family=IBM+Plex+Sans:wght@400;600&display=swap');
:root{--tlo:#eef2f4;--biel:#fff;--tusz:#12263a;--szary:#5d6f7e;--f:#0b7a75;--r:#b5367a;--linia:#d3dde3}
body{background:var(--tlo);color:var(--tusz);font-family:'IBM Plex Sans',system-ui,sans-serif}
.uklad{display:grid;grid-template-columns:340px minmax(0,1fr);gap:28px;max-width:1300px;margin:auto;padding:24px 8px}
@media(max-width:800px){.uklad{grid-template-columns:1fr}}
h1{font-size:28px;font-weight:600;margin:0 0 16px}
.panel,.mapa,.karta{background:var(--biel);border:1px solid var(--linia);border-radius:8px;padding:18px}
.panel{align-self:start}
textarea,.seq{font-family:'IBM Plex Mono',monospace}
summary{display:list-item;cursor:pointer;margin:8px 0 14px;font-weight:600}
.dwa{display:grid;grid-template-columns:minmax(0,1fr) minmax(0,1fr);gap:0 10px;align-items:end}
.panel .shiny-input-container{width:100%!important}
.dwa label{font-size:13px}
#start{width:100%;background:var(--tusz);color:#fff;border:0;padding:12px;font-weight:600}
.mapa{margin-bottom:20px}.mapa svg{width:100%;height:auto}
.karty{display:grid;grid-template-columns:repeat(auto-fill,minmax(360px,1fr));gap:14px;margin-top:14px}
@media(max-width:500px){.karty{grid-template-columns:1fr}}
.karta:target{border:2px solid var(--tusz)}
.gora{display:flex;justify-content:space-between;align-items:baseline;margin-bottom:10px}
.gora b{font-size:18px}
.starter{border-left:4px solid var(--f);padding-left:10px;margin:10px 0}
.starter.rev{border-color:var(--r)}
.seq{font-size:15px;word-break:break-all}
.opis{color:var(--szary);font-size:13px}
.kopiuj{border:1px solid var(--linia);background:none;border-radius:4px;font-size:12px;margin-left:8px}
.przyklad{padding:0;margin:-8px 0 14px;font-size:13px}
.ok{color:var(--f)}.zle{color:var(--r)}
"

skrypt <- "
function kopiuj(b){navigator.clipboard.writeText(b.dataset.seq).then(function(){
  var t=b.textContent;b.textContent='Skopiowano';setTimeout(function(){b.textContent=t},1500)})}
"

liczba <- function(id, etykieta, wartosc) numericInput(id, etykieta, wartosc)

ui <- fluidPage(
  tags$head(tags$title("Projektant starterów"), tags$style(HTML(styl)), tags$script(HTML(skrypt))),
  div(class = "uklad",
    div(class = "panel",
      h1("Projektant starterów"),
      textAreaInput("wejscie", "Sekwencja, FASTA lub numer accession", rows = 6,
                    width = "100%", placeholder = "np. NM_002046"),
      actionLink("przyklad", "Wstaw przykład: ludzki gen GAPDH", class = "przyklad"),
      textInput("baza", "Sprawdź specyficzność w (opcjonalnie)", width = "100%",
                placeholder = "accession po przecinku"),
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
        checkboxInput("preferuj_3", "Preferuj okolice końca 3'")),
      actionButton("start", "Zaprojektuj startery")),
    div(uiOutput("wyniki")))
)

zakres <- function(x, nazwa) {
  if (!nzchar(trimws(x))) return(NULL)
  if (!grepl("^\\s*[0-9]+\\s*-\\s*[0-9]+\\s*$", x)) stop("Zakres ", nazwa, " wpisz jako od-do, np. 100-400.")
  as.numeric(strsplit(x, "-")[[1]])
}

pusty_na_null <- function(x) if (nzchar(trimws(x))) trimws(x) else NULL

# Mapka: każda para w osobnym wierszu, w skali całej matrycy
mapka <- function(w, n) {
  X <- function(poz) 20 + 930 * poz / n
  y <- 40 + 28 * (seq_len(nrow(w)) - 1)
  H <- max(y) + 20
  os <- pretty(c(0, n)); os <- os[os <= n]
  podz <- sprintf("<line x1='%.1f' x2='%.1f' y1='20' y2='%d' stroke='#d3dde3'/><text x='%.1f' y='14' font-size='11' text-anchor='middle' fill='#5d6f7e'>%d</text>",
                  X(os), X(os), H, X(os), as.integer(os))
  a <- X(w$start_f); b <- X(w$koniec_r)
  lf <- pmax(930 * nchar(w$forward) / n, 9); lr <- pmax(930 * nchar(w$reverse) / n, 9)
  wiersze <- sprintf(paste0(
    "<a href='#para%d'><title>Para %d: %d pz</title>",
    "<rect x='20' y='%d' width='930' height='22' fill='transparent'/>",
    "<line x1='20' x2='950' y1='%d' y2='%d' stroke='#d3dde3' stroke-width='2'/>",
    "<line x1='%.1f' x2='%.1f' y1='%d' y2='%d' stroke='#12263a' stroke-width='4'/>",
    "<path d='M%.1f %dh%.1fl6 7h-%.1fz' fill='#0b7a75'/>",
    "<path d='M%.1f %dh-%.1fl-6 -7h%.1fz' fill='#b5367a'/>",
    "<text x='958' y='%d' font-size='12' fill='#12263a'>%d</text></a>"),
    seq_along(y), seq_along(y), as.integer(w$produkt_pz), y - 11, y, y, a, b, y, y,
    a, y - 8, lf, lf + 6, b, y + 8, lr, lr + 6, y + 4, seq_along(y))
  HTML(paste0("<svg viewBox='0 0 980 ", H, "' role='img' aria-label='Położenie par starterów na matrycy'>",
              paste(podz, collapse = ""), paste(wiersze, collapse = ""), "</svg>"))
}

starter_ui <- function(nazwa, klasa, seq, tm, gc, poz) {
  div(class = paste("starter", klasa),
    div(class = "opis", nazwa, tags$button("Kopiuj", class = "kopiuj", type = "button",
                                           `data-seq` = seq, onclick = "kopiuj(this)")),
    div(class = "seq", paste0("5'-", seq, "-3'")),
    div(class = "opis", sprintf("Tm %.1f °C, GC %.1f%%, %d nt, %s", tm, gc, nchar(seq), poz)))
}

karta <- function(x, i) {
  spec <- if (is.null(x$uboczne)) span(class = "opis", "Specyficzność niesprawdzona")
    else if (x$uboczne == 0) span(class = "ok", "Brak produktów ubocznych w bazie")
    else span(class = "zle", paste0("Produkty uboczne: ", x$uboczne, ". ", x$gdzie))
  div(class = "karta", id = paste0("para", i),
    div(class = "gora", tags$b(paste("Para", i)), span(paste("Produkt", x$produkt_pz, "pz"))),
    starter_ui("Forward", "", x$forward, x$tm_f, x$gc_f, paste("od pozycji", x$start_f)),
    starter_ui("Reverse", "rev", x$reverse, x$tm_r, x$gc_r, paste("do pozycji", x$koniec_r)),
    spec,
    tags$button("Kopiuj parę", class = "kopiuj", type = "button", onclick = "kopiuj(this)",
                `data-seq` = paste0("F: ", x$forward, "\nR: ", x$reverse)))
}

server <- function(input, output, session) {
  observeEvent(input$przyklad, updateTextAreaInput(session, "wejscie", value = "NM_002046"))

  wynik <- eventReactive(input$start, {
    withProgress(message = "Szukam starterów…", tryCatch({
      wej <- trimws(input$wejscie)
      if (!nzchar(wej)) stop("Wklej sekwencję albo wpisz numer accession.")
      b <- trimws(input$baza)
      # silnik umie czytać pliki, więc w aplikacji publicznej blokujemy ścieżki
      if (file.exists(wej) || (nzchar(b) && (file.exists(b) ||
          !grepl("^[A-Za-z0-9_.]+( *, *[A-Za-z0-9_.]+)*$", b))))
        stop("Wpisz sekwencję lub numer accession, nie nazwę pliku.")
      pola <- c("tm_min", "tm_opt", "tm_max", "tm_roznica", "dl_min", "dl_opt", "dl_max",
                "gc_min", "gc_max", "ile")
      p <- setNames(lapply(pola, function(id) input[[id]]), pola)
      p$produkt <- c(input$prod_min, input$prod_max)
      if (anyNA(unlist(p))) stop("Uzupełnij wszystkie parametry liczbowe.")
      p <- c(p, list(zakres_f = zakres(input$zakres_f, "F"), zakres_r = zakres(input$zakres_r, "R"),
                     wlasny_f = pusty_na_null(input$wlasny_f), wlasny_r = pusty_na_null(input$wlasny_r),
                     preferuj_3 = input$preferuj_3))
      szablon <- wczytaj_sekwencje(wej)
      if (nchar(szablon) > 20000) stop("Sekwencja może mieć najwyżej 20 000 pz.")
      if (p$ile < 1 || p$ile > 30) stop("Liczba par musi być od 1 do 30.")
      baza <- pusty_na_null(input$baza)
      uwaga <- "Brak par spełniających kryteria."
      w <- withCallingHandlers(
        if (is.null(baza)) do.call(zaprojektuj_startery, c(list(szablon), p))
        else do.call(zaprojektuj_specyficzne, c(list(szablon, baza), p)),
        message = function(m) { uwaga <<- conditionMessage(m); invokeRestart("muffleMessage") })
      list(w = w, n = nchar(szablon), uwaga = uwaga)
    }, error = function(e) {
      tekst <- conditionMessage(e)
      if (grepl("cannot open", tekst))
        tekst <- "Nie udało się pobrać danych z NCBI. Sprawdź numer accession i internet."
      list(blad = tekst)
    }))
  })

  output$wyniki <- renderUI({
    if (input$start == 0) return(div(class = "panel",
      "Podaj sekwencję i kliknij „Zaprojektuj startery”. Tu pojawi się mapka i lista par."))
    r <- wynik()
    if (!is.null(r$blad)) return(div(class = "panel zle", r$blad))
    if (!nrow(r$w)) return(div(class = "panel", r$uwaga, " Poszerz zakres Tm, GC lub długości produktu."))
    tagList(
      div(class = "mapa",
        div(class = "opis", paste("Matryca:", r$n, "pz. Kliknij wiersz, aby wyróżnić kartę pary.")),
        mapka(r$w, r$n)),
      downloadButton("csv", "Pobierz CSV"),
      div(class = "karty", lapply(seq_len(nrow(r$w)), function(i) karta(r$w[i, ], i))))
  })

  output$csv <- downloadHandler("wyniki.csv",
    function(plik) write.csv(wynik()$w, plik, row.names = FALSE))
}

shinyApp(ui, server)
