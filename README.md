# primer-design-tool

Projektowanie starterów PCR w R (base R + Shiny do aplikacji).

## Aplikacja (v0.4)
    Rscript -e 'shiny::runApp(".", launch.browser=TRUE)'

- projektowanie par starterów z sekwencji, FASTA lub numeru accession (NCBI),
- mapka par na matrycy i widok sekwencji z zaznaczonymi starterami,
- ogony 5′ z miejscami enzymów restrykcyjnych (klonowanie), kontrola cięć w produkcie,
- warunki reakcji (Na⁺, Mg²⁺, dNTP, stężenie startera) i orientacyjne Ta,
- wirtualny żel, kopiowanie sekwencji, eksport listy do zamówienia (CSV),
- zakładka „Sprawdź własne": Tm, GC, spinki, dimery i miejsca przyłączenia w matrycy.

## Skrypt
    Rscript run.R                  # przykładowa (losowa) sekwencja
    Rscript run.R moj_gen.fasta    # własny plik FASTA
    Rscript run.R NM_002046        # accession z NCBI (wymaga internetu)
    Rscript run.R NM_002046 NM_001357943   # z testem specyficzności (baza: FASTA lub accession po przecinku)

## Testy
    Rscript tests/test.R
    Rscript tests/test_v04.R
    Rscript tests/test_app.R

## Ograniczenia
- Specyficzność sprawdzana tylko w podanej bazie (to nie BLAST na całym genomie).
- Brak opcji ekson/intron i izoform (planowane w v0.5).
- Dimery i spinki oceniane uproszczoną metodą (ciągi komplementarnych zasad), nie termodynamicznie, i tylko dla części startera przyłączającej się do matrycy (bez ogona).
- Wyniki przed zamówieniem starterów warto zweryfikować w Primer-BLAST.
