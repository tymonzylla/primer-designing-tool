# Projektant starterów PCR

[![Testy](https://github.com/tymonzylla/primer-designing-tool/actions/workflows/testy.yml/badge.svg)](https://github.com/tymonzylla/primer-designing-tool/actions/workflows/testy.yml)
[![Licencja: AGPL-3.0](https://img.shields.io/badge/licencja-AGPL--3.0-blue.svg)](LICENSE)
![Wersja](https://img.shields.io/badge/wersja-1.1.0-informational)

**Aplikacja działa tutaj: https://tymonzylla-primer-designing-tool.share.connect.posit.cloud/**
Nie wymaga logowania ani instalowania czegokolwiek.

*This file is the Polish version. English: [README.md](README.md).*

Wpisujesz nazwę genu, dostajesz gotowe pary starterów: z omijaniem DNA genomowego, z policzoną
temperaturą przyłączania, z mapką, widokiem sekwencji i listą do zamówienia. Napisane w czystym
R (base R + Shiny), bez zewnętrznych pakietów bioinformatycznych — cała termodynamika,
parsowanie rekordów NCBI i logika projektowania są w tym repozytorium.

Na 62 ludzkich genach i przy identycznych ograniczeniach startery z tego narzędzia mają
istotnie słabsze struktury drugorzędowe niż startery z Primer3 w ustawieniach domyślnych —
liczone silnikiem termodynamicznym samego Primer3. Szczegóły i surowe dane:
[Jak wypada wobec Primer3](#jak-wypada-wobec-primer3).

![Zrzut ekranu aplikacji](docs/ekran.png)

## Co potrafi

**Projektowanie.** Wejście to nazwa genu (`GAPDH`), numer accession (`NM_002046`), plik FASTA
albo wklejona sekwencja. Wybór organizmu obejmuje człowieka, mysz, szczura, danio pręgowanego,
muszkę owocową, nicienia, drożdże, *E. coli* i rzodkiewnik. Wynik to mapka par na matrycy,
sortowalna tabela porównawcza i karta wybranej pary z widokiem sekwencji, wirtualnym żelem
i eksportem do zamówienia (CSV).

**qPCR i eksony.** Granice eksonów pochodzą z adnotacji rekordu NCBI (można je też wpisać
ręcznie). Dwa tryby: „granica eksonów między starterami" (para nie zadziała na gDNA)
i „starter obejmuje granicę eksonów". Dla genów jednoeksonowych aplikacja mówi wprost,
że żadna para nie odróżni tu cDNA od gDNA, i podpowiada, co zrobić zamiast tego.

**Izoformy.** Pobiera wszystkie transkrypty RefSeq genu i pokazuje, w ilu z nich para daje
produkt i jakiej długości. Jest też tryb „tylko pary dające produkt w każdej izoformie".

**Panel wielu genów.** Wpisujesz listę genów, dostajesz po jednej parze na gen dobranej tak,
żeby cały zestaw poszedł w jednym programie. Primer-BLAST i Primer3 projektują parę po parze,
więc z założenia nie widzą pozostałych genów z zestawu — panel widzi je wszystkie naraz:

- wspólna temperatura przyłączania dla całej płytki (geny nie do pogodzenia z resztą lądują na osobnej liście z podanym powodem),
- **para jednego genu nie może przyłączać się do transkryptu innego genu z listy.** cDNA ze wszystkimi transkryptami trafia przecież do każdej studzienki. Przykład z prawdziwych danych: w panelu GAPDH + ACTB + ACTG1 większość par dla ACTB daje produkt także na ACTG1, bo to paralogi. Panel znajduje tę, która nie daje, i wybiera ją bez pytania,
- sklejenia między starterami różnych genów — panel ich unika, jeśli może, ale ustępują pierwszeństwa punktowi wyżej. Przy jednej parze na studzienkę takie startery nigdy się nie spotykają, więc są pokazane jako informacja, a nie błąd.

Przełącznik **multipleks** zmienia zasady na te z jednej probówki: brak sklejeń staje się
warunkiem, produkty muszą dać się rozróżnić na żelu (reguła skaluje się z długością, bo żel
rozdziela logarytmicznie), a gen nie do pogodzenia z resztą wypada z probówki. Do tego rysunek
żelu całego panelu w jednej ścieżce. Multipleks ma sens przy zwykłym PCR odczytywanym na żelu —
w qPCR z SYBR Green nie zadziała, bo barwnik nie odróżnia produktów.

**Specyficzność.** Dwie drogi. Szybka: wpisujesz nazwy genów (np. `ACTG1` przy projektowaniu
ACTB) i w kilka sekund wiesz, czy para daje na nich produkt. Dokładna: prawdziwy BLAST w NCBI,
z wyborem bazy i organizmu, odpytywaniem w tle i odbiorem wyniku po numerze RID — kolejka
potrafi stać godzinami, więc jest też odnośnik otwierający wynik wprost na stronie NCBI.

**Sprawdzanie cudzych starterów.** Osobna zakładka: wklejasz parę z publikacji albo
z zamrażarki i dostajesz Tm, GC, spinki, dimery (z rysunkiem, gdzie dokładnie się sklejają),
stabilność końca 3′, miejsca przyłączenia w matrycy i produkt. BLAST działa tu tak samo.

**Kalkulator mieszaniny i programu cykli.** Objętości składników na reakcję i na wspólną
mieszaninę z zapasem, ile mieszaniny wlać do probówki, czas wydłużania liczony z długości
produktu. Ta i długość produktu można wziąć z wybranej pary.

**Klonowanie.** Ogony 5′ z miejscami enzymów restrykcyjnych i kontrola, które enzymy tną
w produkcie (raz, kilka razy albo wcale).

**Reszta.** Wyjaśnianie braku wyników (na którym warunku odpadli kandydaci i co poluzować),
układ dopasowany do telefonu, polski i angielski.

## Skąd biorą się liczby

Żeby dało się je sprawdzić, a nie tylko im wierzyć:

- **Temperatura topnienia (Tm)** — model nearest-neighbor na ujednoliconych parametrach SantaLucia (1998), tych samych co w tablicy Allawi i SantaLucia (1997). Człony inicjacji: ΔH = +0,1 kcal/mol i ΔS = −2,8 cal/(mol·K) dla końca G·C, ΔH = +2,3 i ΔS = +4,1 dla końca A·T. Dla sekwencji samokomplementarnych poprawka symetrii ΔS = −1,4 i pełne stężenie nici zamiast C<sub>T</sub>/4. Poprawka na sól: ΔS + 0,368·(N−1)·ln[Na⁺] (SantaLucia 1998). Magnez i dNTP przeliczane na sód równoważny wzorem von Ahsena i wsp. (2001): [Na⁺]<sub>eq</sub> = [Na⁺] + 120·√([Mg²⁺] − [dNTP]).
  **Sprawdzone niezależnie:** `tests/test_termodynamika.R` porównuje nasz wynik z Biopythonem (`Bio.SeqUtils.MeltingTemp.Tm_NN`, tablica `DNA_NN3`, poprawka na sól metodą 5) na 180 przypadkach — różnica wynosi 0,00000 °C. Wzorce leżą w `tests/dane/tm_referencyjne.csv`.
  Uwaga: IDT i NEB liczą poprawkę na magnez nowszym wzorem Owczarzego i wsp. (2008). Różnica wobec naszej przy typowych warunkach PCR to średnio pół stopnia (zakres od −1,9 do +1,5 °C), więc drobne rozbieżności z ich kalkulatorami są oczekiwane.
- **Ta (temperatura przyłączania)** — reguła kciuka: niższe z dwóch Tm minus 5 °C. To wartość wyjściowa do gradientu, a nie wynik pomiaru. Dla polimeraz korygujących producenci podają własną regułę i własny kalkulator Tm (NEB dla Q5 zaleca Tm + 3 °C) — aplikacja mówi o tym wprost po wybraniu takiej polimerazy.
- **Stabilność końca 3′** — suma ΔG(37 °C) = ΔH − T·ΔS dla pięciu ostatnich par sąsiednich zasad, z tych samych tablic. Bez poprawek na końce i sól, bo służy do porównywania starterów między sobą, a nie do podawania wartości bezwzględnej.
- **Dimery i spinki** — ΔG°(37 °C) liczone metodą nearest-neighbor, z tych samych tablic co Tm. Dla każdego możliwego ułożenia dwóch starterów szukamy najstabilniejszego układu sąsiadujących helis: suma energii stakingu, człony inicjacji helisy, poprawka na sól na entropii, kary za luki między helisami i człony końców helisy. Spinki dodatkowo z tablicą inicjacji pętli (SantaLucia i Hicks, 2004).
  Progi odrzucenia: **−9 kcal/mol** dla dimeru w dowolnym miejscu (granica podawana przez [IDT](https://eu.idtdna.com/pages/support/faqs/how-do-i-use-the-oligoanalyzer-tool-to-analyze-possible-hairpins-and-dimers-formed-by-my-oligo)), **−5 kcal/mol** dla dimeru obejmującego koniec 3′ (bo tylko taki polimeraza wydłuża w produkt uboczny) i **−3 kcal/mol** dla spinki — ten ostatni jest nasz roboczy.
  **Sprawdzone niezależnie:** `tests/test_termo_struktury.R` porównuje nasz wynik z silnikiem termodynamicznym Primer3 (`primer3-py`, `calc_heterodimer` / `calc_homodimer` / `calc_hairpin`) na 310 sekwencjach: RMS 0,75 kcal/mol na heterodimerach, 1,29 na homodimerach i 0,55 na spinkach, a zgodność samej decyzji o odrzuceniu — 93–97%. Wzorce leżą w `tests/dane/termo_ref.csv`.
  Czego model nie obejmuje: pełnych tablic niedopasowań (Allawi i SantaLucia 1997–1998, Peyret 1999), wybrzuszeń i stakingu koaksjalnego. Zastępują je stałe uśrednione, skalibrowane na Primer3 — stąd rozrzut podany wyżej. Nie obejmuje też struktur innych niż Watsona-Cricka: poli-G wychodzi jako ΔG = 0, bo G nie paruje z G, i dlatego serie tych samych zasad są sprawdzane osobno.
- **Serie i powtórzenia** — seria 5 tych samych zasad dyskwalifikuje starter (jak domyślne `PRIMER_MAX_POLY_X` w Primer3), powtórzenie dwunukleotydu ≥ 4 razy i ≥ 4 zasady G lub C w ostatnich pięciu dają ostrzeżenie.
- **Skład mieszaniny** — wartości domyślne pochodzą wprost z protokołów producenta i każdą da się tam sprawdzić: Taq według [NEB M0273](https://www.neb.com/en/protocols/taq-dna-polymerase-with-standard-taq-buffer-m0273) (bufor 10×, 1,5 mM Mg²⁺ w 1×, startery 0,2 µM, 1,25 U na 50 µl), polimeraza korygująca według [NEB M0491](https://www.neb.com/en/protocols/pcr-using-q5-high-fidelity-dna-polymerase-m0491) (bufor **5×**, 2,0 mM Mg²⁺ w 1×, startery 0,5 µM, 1 U na 50 µl). Objętości: C₁V₁ = C₂V₂ dla składników podanych stężeniem końcowym, V = ilość / stężenie wyjściowe dla podanych ilością. Woda dopełnia do objętości reakcji.
  Wiersz MgCl₂ pokazuje **dodatek ponad magnez z buforu**, liczony ze stężenia Mg²⁺ podanego w warunkach reakcji — zero znaczy, że bufor wystarcza.
- **Czas wydłużania** — z długości produktu: 60 s/kpz dla Taq, 30 s/kpz dla polimeraz korygujących, zaokrąglane w górę do 5 s, nie krócej niż 15 s. Temperatury i czasy etapów też pochodzą z tych samych protokołów. Inne zestawy mają inne wartości; aplikacja mówi to pod tabelą.
- **Wybór transkryptu** — gdy podasz nazwę genu, bierzemy transkrypt **MANE Select**, czyli ten, który za referencyjny uznają wspólnie NCBI i Ensembl (NCBI zapisuje to w polu KEYWORDS rekordu GenBank). Dzięki temu każda zakładka podaje ten sam transkrypt. Gdy gen nie ma MANE Select — dotyczy to m.in. genów niekodujących białka — bierzemy pierwszy wariant RefSeq i aplikacja o tym mówi.

## Jak wypada wobec Primer3

Primer3 jest narzędziem, którego ludzie używają od ponad dwudziestu lat i któremu ufają, więc
to z nim trzeba się porównać. Cały benchmark leży w `benchmark/` i da się go powtórzyć:
`01_pobierz.R` ściąga transkrypty, `02_nasze.R` i `03_primer3.py` projektują, `04_raport.R`
liczy wyniki. Surowe wyniki są w `benchmark/WYNIK.txt`.

**Zestaw:** 62 ludzkie geny (referencyjne do qPCR, onkologia, immunologia, neuro, metabolizm,
różnicowanie, białka strukturalne), transkrypty referencyjne z NCBI, 465–11 954 nt.
**Identyczne ograniczenia po obu stronach:** starter 18–25 nt (opt. 20), Tm 57–63 °C (opt. 60),
GC 40–60%, produkt 100–300 pz, 50 mM Na⁺ + 1,5 mM Mg²⁺ + 0,6 mM dNTP, u Primer3 dodatkowo
`PRIMER_TM_FORMULA=1` i `PRIMER_SALT_CORRECTIONS=1`, czyli ten sam model Tm co nasz.
Granic eksonów **nie** używamy, bo Primer3 o nich nie wie — porównujemy same silniki doboru.

| | nasz silnik | Primer3 (domyślny) | Primer3 (z wagami struktur) |
|---|---|---|---|
| para znaleziona | 62 / 62 | 62 / 62 | 62 / 62 |
| najgorsza struktura w parze, mediana | **−4,41** | −5,65 | −4,47 |
| najgorszy przypadek | **−8,65** | −10,70 | −8,02 |
| par poniżej progu −9 kcal/mol | **0 / 62** | 3 / 62 | 0 / 62 |
| czas dla 62 genów | 153 s | **1 s** | 243 s |

Energie struktur w tej tabeli liczy **Primer3**, nie my — nasze pary są sądzone narzędziem,
któremu ludzie ufają, a nie własnym.

**Co z tego wynika.** Wobec Primer3 w ustawieniach domyślnych nasze pary mają istotnie słabsze
struktury drugorzędowe: mediana różnicy +1,08 kcal/mol na naszą korzyść, test Wilcoxona na parach
p = 8,4 × 10⁻⁵, lepsi na 41 z 62 genów. Powód jest konkretny: Primer3 liczy struktury
termodynamicznie i **odrzuca** po progach, ale wagi w funkcji kary (`PRIMER_WT_SELF_ANY_TH`
i pokrewne) ma domyślnie zerowe, więc po nich nie **szereguje**. Nasz silnik robi jedno i drugie.

Żeby sprawdzić, czy to nie jest tylko artefakt ustawień domyślnych, powtórzyliśmy porównanie
z Primer3, któremu te wagi włączono. Wtedy wychodzi **remis** (mediana różnicy 0,00 kcal/mol,
p = 0,94) — ale strojony Primer3 potrzebuje na to 243 s, czyli **więcej niż nasze 153 s**.
Innymi słowy: przy porównywalnej jakości strukturalnej jesteśmy szybsi, a stukrotna przewaga
Primer3 dotyczy jego ustawień domyślnych, które dają mierzalnie gorsze pary.

**Zgodność Tm.** Na tych samych 620 starterach nasze `tm_nn` kontra `oligotm` Primer3:
średni błąd −0,006 °C, RMS 0,033 °C, maksymalny 0,05 °C.

**Gdzie Primer3 jest lepszy.** Ma pełne tablice niedopasowań, wybrzuszenia i model mispriming
na matrycy, których nie mamy (patrz „Ograniczenia"). Oba narzędzia prawie nigdy nie wybierają
tego samego amplikonu (0 / 62 identycznych par, 23 / 62 nakładających się) — przy setkach
poprawnych rozwiązań na gen to normalne i nie znaczy, że któreś się myli.

**Czego ten benchmark nie mierzy.** Nie sprawdza, czy startery działają w probówce — na to
potrzeba mokrego laboratorium. Nie obejmuje specyficzności w skali genomu. Dotyczy jednego
profilu zadania (produkt 100–300 pz) i wag Primer3 ustawionych na 1,0; inne wagi mogłyby dać
inny kompromis między czasem a jakością.

## Ograniczenia

Spisane celowo, bo narzędzie, które nie mówi, czego nie sprawdza, jest groźniejsze od takiego,
które nie sprawdza nic:

- Szybkie sprawdzenie specyficzności obejmuje tylko podane geny albo sekwencje — to nie jest przeszukanie całego genomu. Do tego służy BLAST.
- BLAST: trafienie liczy się jako miejsce startu, gdy dopasowanie obejmuje koniec 3′ startera i ma najwyżej 3 niedopasowania, a produkt musi pomieścić oba startery w całości. Tabela BLAST nie podaje, gdzie leżą niedopasowania, więc ich rozmieszczenia przy końcu 3′ nie sprawdzamy — Primer-BLAST robi to dokładniej.
- Publiczna kolejka BLAST w NCBI bywa wolna: zwykle kilkanaście minut, ale zdarzyły się ponad dwie godziny. Numer RID zostaje, więc po wynik można wrócić później.
- Eksony i izoformy wymagają adnotacji z NCBI, czyli nazwy genu albo numeru accession. Dla wklejonej sekwencji granice eksonów można wpisać ręcznie.
- Geny jednoeksonowe (np. `SOX2`, `JUN`) nie mają granicy eksonów, więc **nie da się** zaprojektować dla nich pary omijającej DNA genomowe. To ograniczenie biologii, nie narzędzia; aplikacja mówi to wprost i podpowiada DNazę oraz kontrolę bez odwrotnej transkryptazy.
- Starter jest uznany za obecny w izoformie, gdy pasuje do niej dokładnie, bez niedopasowań.
- Dimery i spinki liczone termodynamicznie, ale bez tablic niedopasowań i bez wybrzuszeń (patrz wyżej).
  Silnik **dobiera** startery po ich części przyłączającej się do matrycy, bo tylko ona decyduje o przyłączeniu. Gdy dodasz ogony 5′, aplikacja liczy strukturę **całych** starterów osobno i ostrzega, jeśli to ogony psują parę. Ma to znaczenie przy klonowaniu: każde miejsce restrykcyjne jest palindromem, więc ten sam enzym na obu starterach zawsze tworzy dimer — dla NotI (GCGGCCGC) wychodzi −13,5 kcal/mol.
- Struktury inne niż Watsona-Cricka (G-kwadrupleksy, trójniciowe) nie są modelowane w ogóle.
- Kalkulator PCR podaje wartości domyślne z dwóch protokołów NEB i przelicza je na wybraną objętość. Jeśli masz zestaw innego producenta, sprawdź jego instrukcję i popraw pola — wszystkie są do edycji.
- BLAST wymaga podania adresu e-mail: NCBI tego żąda przy korzystaniu z BLAST URL API i blokuje adresy IP, które wysyłają zapytania bez kontaktu.
- Panel sprawdza tylko swoje wnętrze: wspólną Ta, sklejenia między starterami i przyłączanie do transkryptów pozostałych genów z listy. Reszty transkryptomu to nie obejmuje. Gdy żadna para danego genu nie jest wolna od przyłączania do pozostałych, aplikacja bierze najlepszą i wypisuje to w tabeli.
- Przed zamówieniem starterów warto zweryfikować je w Primer-BLAST.

## Uruchomienie u siebie

Potrzebny tylko R i pakiet `shiny`; reszta to base R.

    Rscript -e 'install.packages("shiny")'
    Rscript -e 'shiny::runApp(".", launch.browser=TRUE)'

Sam silnik działa też bez aplikacji:

    Rscript run.R                  # przykładowa (losowa) sekwencja
    Rscript run.R moj_gen.fasta    # własny plik FASTA
    Rscript run.R NM_002046        # accession z NCBI (wymaga internetu)
    Rscript run.R NM_002046 NM_001357943   # z testem specyficzności

## Testy

    Rscript tests/test.R                 # silnik: kandydaci, pary, specyficzność
    Rscript tests/test_v04.R             # ogony, enzymy, analiza własnych starterów
    Rscript tests/test_app.R             # logika serwera aplikacji
    Rscript tests/test_v05.R             # eksony i izoformy (makieta NCBI)
    Rscript tests/test_blast.R           # moduł BLAST (makieta + prawdziwa odpowiedź NCBI)
    Rscript tests/test_pcr.R             # kalkulator mieszaniny i cykli
    Rscript tests/test_diagnostyka.R     # wyjaśnianie, dlaczego nie znaleziono par
    Rscript tests/test_dimery.R          # rysunki dimerów i spinek
    Rscript tests/test_panel.R           # panel wielu genów (makieta NCBI)
    Rscript tests/test_termodynamika.R   # Tm wobec niezależnego wzorca (Biopython)
    Rscript tests/test_odpornosc.R       # 54 dziwne wejścia: żadne nie może wywalić aplikacji
    Rscript tests/test_teksty.R          # kompletność i spójność słownika
    Rscript tests/test_ncbi_na_zywo.R    # prawdziwy NCBI, wymaga internetu

Zestawy offline uruchamiają się automatycznie na GitHubie przy każdej zmianie na `main`
i przy każdym pull requeście (zakładka Actions). Test na żywym NCBI uruchamiamy ręcznie,
żeby nie obciążać ich serwerów.

## Dodawanie tekstów

Każdy tekst widoczny dla użytkownika siedzi w `R/teksty.R` i ma od razu obie wersje językowe.
Nowy tekst dodaje się jako jeden wpis (`pl` i `en`) i wywołuje przez `tlumacz("klucz")`.
Test `tests/test_teksty.R` pilnuje, żeby żaden klucz nie został bez tłumaczenia, żeby wstawki
`%s` / `%d` zgadzały się w obu wersjach i żeby w słowniku nie zostawały nieużywane klucze.

## Licencja

GNU Affero General Public License v3.0 lub nowsza ([LICENSE](LICENSE)). Wolno tego używać,
badać, zmieniać i rozprowadzać, także komercyjnie. Warunek jest taki, że prace pochodne zostają
na tej samej licencji — a że sekcja 13 obejmuje korzystanie przez sieć, dotyczy to również
uruchomienia zmienionej wersji jako serwisu internetowego: jego użytkownicy muszą móc dostać
jego kod źródłowy. Zamysł jest prosty i ten sam, który Primer3 ma od 1996 roku: ulepszenia tego
narzędzia zostają dostępne dla ludzi, którzy z niego korzystają.

Jak to cytować: [CITATION.cff](CITATION.cff).
