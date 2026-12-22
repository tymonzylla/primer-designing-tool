# primer-design-tool

Projektowanie starterów PCR w R (base R, bez dodatkowych pakietów).

## Uruchomienie
    Rscript run.R                  # przykładowa (losowa) sekwencja
    Rscript run.R moj_gen.fasta    # własny plik FASTA
    Rscript run.R NM_002046        # accession z NCBI (wymaga internetu)

Test specyficzności (baza: plik FASTA lub accession po przecinku):

    Rscript run.R NM_002046 NM_001357943

Parametry w R:

    source("R/primer_design.R")
    zaprojektuj_startery("moj_gen.fasta", produkt = c(100, 300), tm_opt = 60, ile = 5)

## Testy
    Rscript tests/test.R

## Ograniczenia (wersja 0.1)
- Specyficzność sprawdzana tylko w podanej bazie (to nie BLAST na całym genomie).
- Brak opcji ekson/intron.
- Dimery i spinki oceniane uproszczoną metodą (ciągi komplementarnych zasad), nie termodynamicznie.
- Wyniki przed zamówieniem starterów warto zweryfikować w Primer-BLAST.
