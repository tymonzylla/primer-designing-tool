# primer-design-tool

[![Testy](https://github.com/tymonzylla/primer-designing-tool/actions/workflows/testy.yml/badge.svg)](https://github.com/tymonzylla/primer-designing-tool/actions/workflows/testy.yml)

*English: the app is bilingual — add `?lang=en` to the address, or use the PL / EN switch in the top left corner.*

Projektowanie starterów PCR w R (base R + Shiny do aplikacji).

## Aplikacja (v1.0)
    Rscript -e 'shiny::runApp(".", launch.browser=TRUE)'

- **panel wielu genów (v1.0)**: wpisujesz listę genów, dostajesz po jednej parze na gen dobranej tak, żeby cały zestaw poszedł w jednym programie. Trzy rzeczy, których nie robi żadne darmowe narzędzie online, bo wszystkie patrzą na jedną parę naraz:
  - jedna wspólna temperatura przyłączania dla całej płytki (geny nie do pogodzenia z resztą lądują na osobnej liście z powodem),
  - kontrola, czy startery różnych genów nie sklejają się ze sobą — a gdy najlepsza para jednego genu skleja się z resztą panelu, aplikacja sama bierze następną,
  - kontrola, czy para jednego genu nie przyłącza się do transkryptu innego genu z listy. W jednej probówce z cDNA leżą wszystkie te transkrypty naraz. Na prawdziwym przykładzie: w panelu GAPDH + ACTB + ACTG1 para ACTB daje 240 pz także na transkrypcie ACTG1, bo to paralogi.
  Na końcu jeden plik CSV do zamówienia,
- projektowanie par starterów z sekwencji, pliku FASTA, numeru accession albo samej nazwy genu (np. `GAPDH`), którą aplikacja zamienia na transkrypt RefSeq,
- mapka par na matrycy i widok sekwencji z zaznaczonymi starterami,
- ogony 5′ z miejscami enzymów restrykcyjnych (klonowanie), kontrola cięć w produkcie,
- warunki reakcji (Na⁺, Mg²⁺, dNTP, stężenie startera) i orientacyjne Ta,
- wirtualny żel, kopiowanie sekwencji, eksport listy do zamówienia (CSV),
- zakładka „Sprawdź własne": Tm, GC, spinki, dimery, stabilność końca 3′, miejsca przyłączenia w matrycy (podanej tak samo: nazwą genu, accession albo sekwencją) i BLAST dla własnej pary,
- eksony (v0.5): granice eksonów z adnotacji rekordu NCBI (albo wpisane ręcznie), tryby „granica eksonów między starterami" (omija gDNA) i „starter obejmuje granicę eksonów" (min. 7 zasad po stronie 5′ i 4 po stronie 3′), zaznaczenie granic na mapce i w widoku sekwencji,
- kalkulator mieszaniny reakcyjnej i programu cykli (v0.7): objętości składników na reakcję i na wspólną mieszaninę z zapasem, czas wydłużania liczony z długości produktu, Ta i produkt brane z wybranej pary,
- dwa języki (v0.9): cały interfejs i komunikaty po polsku i po angielsku, przełącznik PL / EN w rogu (adres `?lang=en`),
- rysunki sklejeń (v0.8): pokazuje, w którym miejscu starter zwija się w spinkę albo skleja z drugim starterem, zamiast samego ostrzeżenia,
- wyjaśnianie braku wyników (v0.7): gdy nie ma żadnej pary, aplikacja pokazuje, na którym warunku odpadli kandydaci, i podpowiada, co poluzować,
- układ dopasowany do telefonu (v0.7): panel, mapka, tabele i widok sekwencji mieszczą się na wąskim ekranie,
- specyficzność przez prawdziwy BLAST w NCBI (v0.6, rozszerzone w v0.9 o zakładkę „Sprawdź własne"): wysłanie pary, wybór bazy i organizmu, odpytywanie w tle (aplikacja nie zamiera na czas oczekiwania), odbiór wyniku po numerze RID, lista produktów ubocznych z pominięciem produktu zamierzonego,
- ograniczenie projektowania do regionu kodującego (CDS) z adnotacji rekordu, przydatne przy klonowaniu całej ramki odczytu,
- izoformy (v0.5): pobranie wszystkich transkryptów RefSeq genu z NCBI, informacja, w ilu izoformach para daje produkt (i jakiej długości), oraz tryb „tylko pary dające produkt w każdej izoformie".

## Skrypt
    Rscript run.R                  # przykładowa (losowa) sekwencja
    Rscript run.R moj_gen.fasta    # własny plik FASTA
    Rscript run.R NM_002046        # accession z NCBI (wymaga internetu)
    Rscript run.R NM_002046 NM_001357943   # z testem specyficzności (baza: FASTA lub accession po przecinku)

## Testy
    Rscript tests/test.R
    Rscript tests/test_v04.R
    Rscript tests/test_app.R
    Rscript tests/test_v05.R             # eksony i izoformy, bez internetu (makieta NCBI)
    Rscript tests/test_blast.R           # moduł BLAST, bez internetu (makieta NCBI)
    Rscript tests/test_pcr.R             # kalkulator mieszaniny i cykli
    Rscript tests/test_diagnostyka.R     # wyjaśnianie, dlaczego nie znaleziono par
    Rscript tests/test_dimery.R          # rysunki dimerów i spinek
    Rscript tests/test_panel.R           # panel wielu genów, bez internetu (makieta NCBI)
    Rscript tests/test_teksty.R          # kompletność i spójność słownika
    Rscript tests/test_ncbi_na_zywo.R    # sprawdza prawdziwy NCBI, wymaga internetu

Zestawy offline uruchamiają się automatycznie na GitHubie przy każdej zmianie na `main`
i przy każdym pull requeście (zakładka Actions). Test na żywym NCBI uruchamiamy ręcznie.

## Dodawanie tekstów

Każdy tekst widoczny dla użytkownika siedzi w `R/teksty.R` i ma od razu obie wersje językowe.
Nowy tekst dodaje się jako jeden wpis (`pl` i `en`) i wywołuje przez `tlumacz("klucz")`.
Test `tests/test_teksty.R` pilnuje, żeby żaden klucz nie został bez tłumaczenia
i żeby wstawki `%s` / `%d` zgadzały się w obu wersjach.

## Ograniczenia
- Specyficzność sprawdzana tylko w podanej bazie (to nie BLAST na całym genomie).
- Eksony i izoformy działają po podaniu numeru accession transkryptu (np. NM_002046); dla surowej sekwencji granice eksonów można wpisać ręcznie.
- Starter jest uznany za obecny w izoformie, gdy pasuje do niej dokładnie (bez niedopasowań).
- Stabilność końca 3′ to suma energii par sąsiednich zasad w ostatnich 5 zasadach, bez poprawek na końce i sole. Służy do porównywania starterów między sobą, a nie jako wartość bezwzględna.
- Dimery i spinki oceniane uproszczoną metodą (ciągi komplementarnych zasad), nie termodynamicznie, i tylko dla części startera przyłączającej się do matrycy (bez ogona).
- BLAST: trafienie liczy się jako miejsce startu, gdy dopasowanie obejmuje koniec 3′ startera i ma najwyżej 3 niedopasowania. Produkt musi też pomieścić oba startery w całości. Tabela BLAST nie podaje, gdzie leżą niedopasowania, więc ich rozmieszczenia przy końcu 3′ nie sprawdzamy — Primer-BLAST robi to dokładniej.
- Publiczna kolejka BLAST w NCBI bywa wolna; pojedyncze zapytanie potrafi czekać kilkadziesiąt minut.
- Kalkulator PCR podaje wyliczenia z podanych stężeń, a nie protokół producenta. Czasy, temperatury i stężenia trzeba sprawdzić w instrukcji swojej polimerazy.
- Panel wielu genów sprawdza tylko swoje wnętrze: wspólną Ta, sklejenia między starterami i przyłączanie do transkryptów pozostałych genów z listy. Reszty transkryptomu to nie obejmuje — na to jest BLAST dla każdej pary osobno. Nie jest to też projektowanie multipleksu: panel zakłada, że każda para idzie do osobnej studzienki.
- Przyłączanie do cudzego transkryptu panel zgłasza, ale nie unika go przy wyborze pary (w odróżnieniu od sklejeń). Gdy coś wyjdzie, warto zmienić zakres długości produktu albo zaprojektować ten gen osobno.
- Wyniki przed zamówieniem starterów warto zweryfikować w Primer-BLAST.
