# primer-design-tool

[![Testy](https://github.com/tymonzylla/primer-designing-tool/actions/workflows/testy.yml/badge.svg)](https://github.com/tymonzylla/primer-designing-tool/actions/workflows/testy.yml)

Projektowanie starterów PCR w R (base R + Shiny do aplikacji).

## Aplikacja (v0.5)
    Rscript -e 'shiny::runApp(".", launch.browser=TRUE)'

- projektowanie par starterów z sekwencji, FASTA lub numeru accession (NCBI),
- mapka par na matrycy i widok sekwencji z zaznaczonymi starterami,
- ogony 5′ z miejscami enzymów restrykcyjnych (klonowanie), kontrola cięć w produkcie,
- warunki reakcji (Na⁺, Mg²⁺, dNTP, stężenie startera) i orientacyjne Ta,
- wirtualny żel, kopiowanie sekwencji, eksport listy do zamówienia (CSV),
- zakładka „Sprawdź własne": Tm, GC, spinki, dimery i miejsca przyłączenia w matrycy,
- eksony (v0.5): granice eksonów z adnotacji rekordu NCBI (albo wpisane ręcznie), tryby „granica eksonów między starterami" (omija gDNA) i „starter obejmuje granicę eksonów" (min. 7 zasad po stronie 5′ i 4 po stronie 3′), zaznaczenie granic na mapce i w widoku sekwencji,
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
    Rscript tests/test_ncbi_na_zywo.R    # sprawdza prawdziwy NCBI, wymaga internetu

Pierwsze cztery zestawy uruchamiają się automatycznie na GitHubie przy każdej zmianie na `main`
i przy każdym pull requeście (zakładka Actions). Test na żywym NCBI uruchamiamy ręcznie.

## Ograniczenia
- Specyficzność sprawdzana tylko w podanej bazie (to nie BLAST na całym genomie).
- Eksony i izoformy działają po podaniu numeru accession transkryptu (np. NM_002046); dla surowej sekwencji granice eksonów można wpisać ręcznie.
- Starter jest uznany za obecny w izoformie, gdy pasuje do niej dokładnie (bez niedopasowań).
- Dimery i spinki oceniane uproszczoną metodą (ciągi komplementarnych zasad), nie termodynamicznie, i tylko dla części startera przyłączającej się do matrycy (bez ogona).
- Wyniki przed zamówieniem starterów warto zweryfikować w Primer-BLAST.
