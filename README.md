# primer-design-tool

Projektowanie starterów PCR w R (base R, bez dodatkowych pakietów).

## Uruchomienie
    Rscript run.R                  # przykładowa (losowa) sekwencja
    Rscript run.R moj_gen.fasta    # własny plik FASTA
    Rscript run.R NM_002046        # accession z NCBI (wymaga internetu)

Parametry w R:

    source("R/primer_design.R")
    zaprojektuj_startery("moj_gen.fasta", produkt = c(100, 300), tm_opt = 60, ile = 5)

## Testy
    Rscript tests/test.R

## Ograniczenia (wersja 0.1)
- Brak sprawdzania specyficzności (BLAST) i opcji ekson/intron.
- Dimery i spinki oceniane uproszczoną metodą (ciągi komplementarnych zasad), nie termodynamicznie.
- Wyniki przed zamówieniem starterów warto zweryfikować w Primer-BLAST.
