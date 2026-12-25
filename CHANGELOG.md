# Changelog

Format: what changed and **why**, because "fixed a bug" on its own tells nobody anything.

## 1.1.0 — 2026-12-25

### Added
- **Comparison against Primer3** on 62 human genes (`benchmark/`). Under identical constraints,
  our pairs have significantly weaker secondary structures than Primer3's pairs at its default
  settings (median difference +1.08 kcal/mol, p = 8.4 × 10⁻⁵); against a Primer3 with structure
  weights switched on the result is a tie, reached in less time. See the README.
- English README; the Polish one moved to `README.pl.md`.
- Licence: GNU AGPL-3.0-or-later, plus `CITATION.cff` and this changelog. AGPL rather than a
  permissive licence because this is a web application: section 13 means a modified version run
  as a service must offer its users its source, so improvements stay available to the people
  who use the tool. The interface footer now links to the repository, as section 13 suggests.
- Secondary-structure energies now enter the pair score, not just the reject decision.
  Previously many pairs came out with identical scores and the ranking said nothing.
- A button that opens Primer-BLAST with the primers filled in — NCBI's full BLAST queue can
  take two hours.
- A CSV format choice: for Polish Excel, or for English Excel, R and Python.
- A warning when the product spans unknown bases (N) in the template.
- The number of exon boundaries in the multi-gene panel output.

### Fixed
- **5′ tails were never scored.** Every restriction site is a palindrome, so the same enzyme on
  both primers forms a dimer by definition — for NotI that is −13.5 kcal/mol against a rejection
  threshold of −9. The structure of the whole primers is now computed separately.
- **A product identical to the intended one was passed over silently** in the specificity check.
  A paralog differing by a single base was reported, while an identical one — more dangerous,
  because it cannot be told apart on a gel — passed as clean.
- **The drawing showed a different structure than the number beside it.** On 400 random primers
  the two disagreed in 40% of cases.
- Ta came out inverted ("80.0–72.0") at high Tm and negative at very low Tm.
- The invalid-character message did not say which characters were at fault, and did not
  recognise a protein sequence.
- Internal column names in the CSV export.

### Removed
- `max_komplementarnosc` and `ma_hairpin` — dead code after the move to thermodynamics, and
  a second scoring criterion sitting in the repository is asking for a mistake.

## 1.0.0 — 2026-12-24

- Primer design from a gene name, an accession or a pasted sequence.
- Tm by the nearest-neighbor method (SantaLucia 1998), agreeing with Biopython to 0.00001 °C
  on 180 cases.
- Dimers and hairpins computed thermodynamically instead of by counting complementary bases.
- MANE Select transcript choice, shared across every tab.
- Multi-gene panel with a shared annealing temperature.
- Reaction mix and cycling program from the NEB M0273 and M0491 protocols.
- Specificity checking against supplied sequences and via BLAST.
- Polish and English interface.
