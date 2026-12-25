# Historia zmian

Format: co się zmieniło i **dlaczego**, bo samo „poprawiono błąd" nikomu nic nie mówi.

## 1.1.0 — 2026-12-25

### Dodane
- **Porównanie z Primer3** na 62 ludzkich genach (`benchmark/`). Przy identycznych
  ograniczeniach nasze pary mają istotnie słabsze struktury drugorzędowe niż pary Primer3
  w ustawieniach domyślnych (mediana różnicy +1,08 kcal/mol, p = 8,4 × 10⁻⁵), a wobec
  Primer3 z włączonymi wagami struktur wychodzi remis przy krótszym czasie.
- Energie struktur drugorzędowych wchodzą do oceny pary, nie tylko do jej odrzucania.
  Wcześniej oceny wielu par wychodziły identyczne i ranking nic nie mówił.
- Przycisk otwierający Primer-BLAST z wpisanymi starterami — kolejka pełnego BLAST
  w NCBI potrafi trwać dwie godziny.
- Wybór formatu CSV: pod polskiego Excela albo pod Excela angielskiego, R i Pythona.
- Ostrzeżenie, gdy produkt obejmuje nieznane zasady (N) w matrycy.
- Liczba granic eksonów w wyniku panelu wielu genów.

### Poprawione
- **Ogony 5′ nie były oceniane.** Każde miejsce restrykcyjne jest palindromem, więc ten sam
  enzym na obu starterach tworzy dimer z definicji — dla NotI −13,5 kcal/mol przy progu
  odrzucenia −9. Struktura całych starterów jest teraz liczona osobno.
- **Produkt identyczny z zamierzonym był przemilczany** w sprawdzaniu specyficzności.
  Paralog różniący się jedną zasadą był zgłaszany, a identyczny — groźniejszy, bo nie do
  odróżnienia na żelu — przechodził jako czysty.
- **Rysunek pokazywał inną strukturę niż liczba obok.** Na 400 losowych starterach
  rozbieżność w 40% przypadków.
- Ta wychodziła odwrócona („80,0–72,0") przy wysokim Tm i ujemna przy bardzo niskim.
- Komunikat o niedozwolonych znakach nie mówił, o które chodzi, ani nie rozpoznawał
  sekwencji białkowej.
- Wewnętrzne nazwy kolumn w eksporcie CSV.

### Usunięte
- `max_komplementarnosc` i `ma_hairpin` — po przejściu na termodynamikę były martwym kodem,
  a drugie kryterium oceny w repozytorium to proszenie się o pomyłkę.

## 1.0.0 — 2026-12-24

- Projektowanie starterów z nazwy genu, numeru accession albo wklejonej sekwencji.
- Tm metodą nearest-neighbor (SantaLucia 1998), zgodna z Biopythonem co do 0,00001 °C
  na 180 przypadkach.
- Dimery i spinki liczone termodynamicznie zamiast liczenia komplementarnych zasad.
- Wybór transkryptu MANE Select, wspólny dla wszystkich zakładek.
- Panel wielu genów ze wspólną temperaturą przyłączania.
- Skład mieszaniny i program termocyklera według protokołów NEB M0273 i M0491.
- Sprawdzanie specyficzności na podanych sekwencjach i przez BLAST.
- Wersja polska i angielska.
