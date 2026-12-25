# PCR Primer Designer

[![Tests](https://github.com/tymonzylla/primer-designing-tool/actions/workflows/testy.yml/badge.svg)](https://github.com/tymonzylla/primer-designing-tool/actions/workflows/testy.yml)
[![License: AGPL-3.0](https://img.shields.io/badge/license-AGPL--3.0-blue.svg)](LICENSE)
![Version](https://img.shields.io/badge/version-1.1.0-informational)

**Live app: https://tymonzylla-primer-designing-tool.share.connect.posit.cloud/**
No login, no installation.

*Ten plik to wersja angielska. Po polsku: [README.pl.md](README.pl.md).*

You type a gene name and get usable primer pairs: genomic-DNA avoidance, a computed annealing
temperature, a map, a sequence view and an order sheet. Written in plain R (base R + Shiny)
with no bioinformatics dependencies — the thermodynamics, the NCBI record parsing and the
design logic are all in this repository.

On 62 human genes under identical constraints, primers from this tool have significantly
weaker secondary structures than primers from Primer3 at its default settings — scored by
Primer3's own thermodynamic engine. Details and raw data:
[How it compares to Primer3](#how-it-compares-to-primer3).

![Screenshot of the app](docs/ekran.png)

## What it does

**Design.** Input is a gene name (`GAPDH`), an accession (`NM_002046`), a FASTA file or a
pasted sequence. Organisms covered: human, mouse, rat, zebrafish, fruit fly, *C. elegans*,
yeast, *E. coli* and *Arabidopsis*. Output is a map of pairs on the template, a sortable
comparison table and a card for the selected pair with a sequence view, a virtual gel and
a CSV order sheet.

**qPCR and exons.** Exon boundaries come from the NCBI record annotation (you can also enter
them by hand). Two modes: "exon boundary between the primers" (the pair will not work on gDNA)
and "primer spans an exon boundary". For single-exon genes the app says plainly that no pair
can distinguish cDNA from gDNA here, and suggests what to do instead.

**Isoforms.** Fetches every RefSeq transcript of the gene and reports in how many of them the
pair yields a product, and of what length. There is also a "only pairs that amplify every
isoform" mode.

**Multi-gene panel.** You enter a list of genes and get one pair per gene, chosen so the whole
set runs in a single program. Primer-BLAST and Primer3 design one pair at a time, so by
construction they cannot see the other genes in your set — the panel sees all of them at once:

- a shared annealing temperature for the whole plate (genes that cannot be reconciled with the rest are listed separately with the reason),
- **one gene's pair must not anneal to another listed gene's transcript.** The cDNA, with all its transcripts, goes into every well. A real example: in a GAPDH + ACTB + ACTG1 panel, most ACTB pairs also amplify ACTG1, because they are paralogs. The panel finds the one that does not and picks it without being asked,
- cross-dimers between primers of different genes — the panel avoids them when it can, but they yield to the point above. With one pair per well those primers never meet, so they are shown as information, not as an error.

The **multiplex** switch changes the rules to single-tube ones: freedom from cross-dimers
becomes a requirement, products must be distinguishable on a gel (the rule scales with length,
because gels separate logarithmically), and a gene that cannot be reconciled drops out of the
tube. Plus a gel drawing of the whole panel in one lane. Multiplex makes sense for ordinary
gel-read PCR — it will not work in SYBR Green qPCR, because the dye does not tell products apart.

**Specificity.** Two routes. Fast: you name genes (e.g. `ACTG1` while designing for ACTB) and
within seconds you know whether the pair amplifies them. Thorough: a real BLAST at NCBI, with
a choice of database and organism, background submission and retrieval by RID — the queue can
take hours, so there is also a link that opens the result on the NCBI site directly.

**Checking someone else's primers.** A separate tab: paste a pair from a paper or from the
freezer and get Tm, GC, hairpins, dimers (with a drawing of exactly where they anneal), 3′ end
stability, binding sites in the template and the product. BLAST works here the same way.

**Reaction mix and cycling calculator.** Component volumes per reaction and for a shared master
mix with overage, how much mix to pipette per tube, extension time computed from product
length. The annealing temperature and product length can be taken from the selected pair.

**Cloning.** 5′ tails with restriction sites, and a check of which enzymes cut inside the
product (once, several times or not at all).

**Other.** An explanation when nothing is found (which criterion eliminated the candidates and
what to relax), a phone-friendly layout, Polish and English.

## Where the numbers come from

So that they can be checked rather than taken on trust:

- **Melting temperature (Tm)** — nearest-neighbor model on the SantaLucia (1998) unified parameters, the same set as the Allawi and SantaLucia (1997) table. Initiation terms: ΔH = +0.1 kcal/mol and ΔS = −2.8 cal/(mol·K) for a G·C end, ΔH = +2.3 and ΔS = +4.1 for an A·T end. For self-complementary sequences, a symmetry correction of ΔS = −1.4 and the full strand concentration instead of C<sub>T</sub>/4. Salt correction: ΔS + 0.368·(N−1)·ln[Na⁺] (SantaLucia 1998). Magnesium and dNTPs are converted to equivalent sodium by von Ahsen et al. (2001): [Na⁺]<sub>eq</sub> = [Na⁺] + 120·√([Mg²⁺] − [dNTP]).
  **Independently verified:** `tests/test_termodynamika.R` compares our result with Biopython (`Bio.SeqUtils.MeltingTemp.Tm_NN`, `DNA_NN3` table, salt correction method 5) on 180 cases — the difference is 0.00000 °C. The reference values are in `tests/dane/tm_referencyjne.csv`.
  Note: IDT and NEB compute the magnesium correction with the newer Owczarzy et al. (2008) equation. Under typical PCR conditions the difference from ours averages half a degree (range −1.9 to +1.5 °C), so small discrepancies with their calculators are expected.
- **Ta (annealing temperature)** — rule of thumb: the lower of the two Tm values minus 5 °C. This is a starting point for a gradient, not a measurement. For proofreading polymerases, manufacturers give their own rule and their own Tm calculator (NEB recommends Tm + 3 °C for Q5) — the app says so explicitly once such a polymerase is selected.
- **3′ end stability** — the sum of ΔG(37 °C) = ΔH − T·ΔS over the last five nearest-neighbor pairs, from the same tables. Without end or salt corrections, because it serves to compare primers against each other rather than to report an absolute value.
- **Dimers and hairpins** — ΔG°(37 °C) by the nearest-neighbor method, from the same tables as Tm. For every possible alignment of two primers we search for the most stable arrangement of adjacent helices: stacking energies, helix initiation terms, the salt correction on entropy, penalties for gaps between helices and helix end terms. Hairpins additionally use the loop initiation table (SantaLucia and Hicks, 2004).
  Rejection thresholds: **−9 kcal/mol** for a dimer anywhere (the limit quoted by [IDT](https://eu.idtdna.com/pages/support/faqs/how-do-i-use-the-oligoanalyzer-tool-to-analyze-possible-hairpins-and-dimers-formed-by-my-oligo)), **−5 kcal/mol** for a dimer involving the 3′ end (because only that kind gets extended into a side product), and **−3 kcal/mol** for a hairpin — the last one is our own working value.
  **Independently verified:** `tests/test_termo_struktury.R` compares our result with Primer3's thermodynamic engine (`primer3-py`, `calc_heterodimer` / `calc_homodimer` / `calc_hairpin`) on 310 sequences: RMS 0.75 kcal/mol on heterodimers, 1.29 on homodimers and 0.55 on hairpins, with 93–97% agreement on the reject/accept decision itself. The reference values are in `tests/dane/termo_ref.csv`.
  What the model does not cover: full mismatch tables (Allawi and SantaLucia 1997–1998, Peyret 1999), bulges and coaxial stacking. Averaged constants calibrated against Primer3 stand in for them — hence the spread quoted above. It also does not cover non-Watson-Crick structures: poly-G comes out as ΔG = 0, because G does not pair with G, which is why runs of identical bases are checked separately.
- **Runs and repeats** — a run of 5 identical bases disqualifies a primer (like Primer3's default `PRIMER_MAX_POLY_X`); a dinucleotide repeat ≥ 4 times and ≥ 4 G or C bases among the last five raise a warning.
- **Reaction mix** — the defaults come straight from the manufacturer's protocols and every one of them can be checked there: Taq per [NEB M0273](https://www.neb.com/en/protocols/taq-dna-polymerase-with-standard-taq-buffer-m0273) (10× buffer, 1.5 mM Mg²⁺ at 1×, 0.2 µM primers, 1.25 U per 50 µl), proofreading polymerase per [NEB M0491](https://www.neb.com/en/protocols/pcr-using-q5-high-fidelity-dna-polymerase-m0491) (**5×** buffer, 2.0 mM Mg²⁺ at 1×, 0.5 µM primers, 1 U per 50 µl). Volumes: C₁V₁ = C₂V₂ for components given as a final concentration, V = amount / stock concentration for those given as an amount. Water makes up the reaction volume.
  The MgCl₂ row shows the **supplement above the magnesium already in the buffer**, computed from the Mg²⁺ concentration given in the reaction conditions — zero means the buffer is enough.
- **Extension time** — from product length: 60 s/kb for Taq, 30 s/kb for proofreading polymerases, rounded up to 5 s, never below 15 s. Step temperatures and times come from the same protocols. Other kits have other values; the app says so under the table.
- **Transcript choice** — when you give a gene name, we take the **MANE Select** transcript, the one NCBI and Ensembl jointly designate as the reference (NCBI records it in the KEYWORDS field of the GenBank record). This way every tab reports the same transcript. When a gene has no MANE Select — which includes non-coding genes — we take the first RefSeq variant and the app says so.

## How it compares to Primer3

Primer3 is a tool people have used and trusted for over twenty years, so that is what this has
to be measured against. The whole benchmark lives in `benchmark/` and can be reproduced:
`01_pobierz.R` downloads the transcripts, `02_nasze.R` and `03_primer3.py` design,
`04_raport.R` computes the results. Raw output is in `benchmark/WYNIK.txt`.

**Set:** 62 human genes (qPCR reference genes, oncology, immunology, neuro, metabolism,
differentiation, structural proteins), RefSeq transcripts from NCBI, 465–11,954 nt.
**Identical constraints on both sides:** primer 18–25 nt (opt. 20), Tm 57–63 °C (opt. 60),
GC 40–60%, product 100–300 bp, 50 mM Na⁺ + 1.5 mM Mg²⁺ + 0.6 mM dNTP, and for Primer3
additionally `PRIMER_TM_FORMULA=1` and `PRIMER_SALT_CORRECTIONS=1`, i.e. the same Tm model
as ours. Exon boundaries are **not** used, because Primer3 knows nothing about them — this
compares the selection engines themselves.

| | this engine | Primer3 (default) | Primer3 (structure weights on) |
|---|---|---|---|
| pair found | 62 / 62 | 62 / 62 | 62 / 62 |
| worst structure in the pair, median | **−4.41** | −5.65 | −4.47 |
| worst case | **−8.65** | −10.70 | −8.02 |
| pairs below the −9 kcal/mol threshold | **0 / 62** | 3 / 62 | 0 / 62 |
| time for 62 genes | 153 s | **1 s** | 243 s |

The structure energies in this table are computed by **Primer3**, not by us — our pairs are
judged by a tool people trust rather than by our own.

**What follows.** Against Primer3 at its default settings our pairs have significantly weaker
secondary structures: median difference +1.08 kcal/mol in our favour, paired Wilcoxon test
p = 8.4 × 10⁻⁵, better on 41 of 62 genes. The reason is specific: Primer3 computes structures
thermodynamically and **rejects** on thresholds, but the weights in its penalty function
(`PRIMER_WT_SELF_ANY_TH` and relatives) default to zero, so it does not **rank** on them.
This engine does both.

To check whether that is merely an artefact of the default settings, we repeated the comparison
against a Primer3 with those weights switched on. That gives a **tie** (median difference
0.00 kcal/mol, p = 0.94) — but the tuned Primer3 needs 243 s for it, i.e. **more than our 153 s**.
In other words: at comparable structural quality we are faster, and Primer3's hundredfold speed
advantage belongs to its default settings, which produce measurably worse pairs.

**Tm agreement.** On the same 620 primers, our `tm_nn` against Primer3's `oligotm`: mean error
−0.006 °C, RMS 0.033 °C, maximum 0.05 °C.

**Where Primer3 is better.** It has full mismatch tables, bulges and a template mispriming
model, none of which we have (see "Limitations"). The two tools almost never pick the same
amplicon (0 / 62 identical pairs, 23 / 62 overlapping) — with hundreds of valid solutions per
gene that is normal and does not mean either one is wrong.

**What this benchmark does not measure.** It does not test whether the primers work at the
bench — that needs a wet lab. It does not cover genome-wide specificity. It covers one task
profile (100–300 bp product) and one set of Primer3 weights, set to 1.0; other weights could
give a different trade-off between time and quality.

## Limitations

Written down deliberately, because a tool that does not say what it fails to check is more
dangerous than one that checks nothing:

- The fast specificity check covers only the genes or sequences you supply — it is not a genome-wide search. BLAST is for that.
- BLAST: a hit counts as a priming site when the alignment covers the primer's 3′ end and has at most 3 mismatches, and the product must contain both primers in full. The BLAST table does not report where the mismatches lie, so we do not check their distribution near the 3′ end — Primer-BLAST does this more thoroughly.
- NCBI's public BLAST queue can be slow: usually a dozen or so minutes, but over two hours has happened. The RID persists, so you can come back for the result later.
- Exons and isoforms require NCBI annotation, i.e. a gene name or an accession. For a pasted sequence, exon boundaries can be entered by hand.
- Single-exon genes (e.g. `SOX2`, `JUN`) have no exon boundary, so a genomic-DNA-avoiding pair **cannot** be designed for them. That is a limitation of biology, not of the tool; the app says so plainly and suggests DNase treatment and a no-reverse-transcriptase control.
- A primer counts as present in an isoform when it matches it exactly, with no mismatches.
- Dimers and hairpins are computed thermodynamically, but without mismatch tables and without bulges (see above).
  The engine **selects** primers by their template-binding part, because only that part governs annealing. When you add 5′ tails, the app computes the structure of the **whole** primers separately and warns if it is the tails that spoil the pair. This matters for cloning: every restriction site is a palindrome, so the same enzyme on both primers always forms a dimer — for NotI (GCGGCCGC) that comes to −13.5 kcal/mol.
- Non-Watson-Crick structures (G-quadruplexes, triplexes) are not modelled at all.
- The PCR calculator gives defaults from two NEB protocols and converts them to the chosen volume. If you use another manufacturer's kit, check its manual and correct the fields — all of them are editable.
- BLAST requires an e-mail address: NCBI demands one for use of the BLAST URL API and blocks IP addresses that submit without a contact.
- The panel only checks its own interior: the shared Ta, cross-dimers between primers, and annealing to the transcripts of the other listed genes. It does not cover the rest of the transcriptome. When no pair for a given gene is free of annealing to the others, the app takes the best one and says so in the table.
- Verify primers in Primer-BLAST before ordering them.

## Running it yourself

All you need is R and the `shiny` package; the rest is base R.

    Rscript -e 'install.packages("shiny")'
    Rscript -e 'shiny::runApp(".", launch.browser=TRUE)'

The engine also runs without the app:

    Rscript run.R                  # example (random) sequence
    Rscript run.R my_gene.fasta    # your own FASTA file
    Rscript run.R NM_002046        # NCBI accession (needs internet)
    Rscript run.R NM_002046 NM_001357943   # with a specificity check

## Tests

    Rscript tests/test.R                 # engine: candidates, pairs, specificity
    Rscript tests/test_v04.R             # tails, enzymes, analysis of your own primers
    Rscript tests/test_app.R             # app server logic
    Rscript tests/test_v05.R             # exons and isoforms (NCBI mock)
    Rscript tests/test_blast.R           # BLAST module (mock + a real NCBI response)
    Rscript tests/test_pcr.R             # reaction mix and cycling calculator
    Rscript tests/test_diagnostyka.R     # explaining why no pairs were found
    Rscript tests/test_dimery.R          # dimer and hairpin drawings
    Rscript tests/test_panel.R           # multi-gene panel (NCBI mock)
    Rscript tests/test_termodynamika.R   # Tm against an independent reference (Biopython)
    Rscript tests/test_odpornosc.R       # 54 odd inputs: none may crash the app
    Rscript tests/test_teksty.R          # dictionary completeness and consistency
    Rscript tests/test_ncbi_na_zywo.R    # live NCBI, needs internet

The offline suites run automatically on GitHub on every change to `main` and on every pull
request (Actions tab). The live-NCBI test is run by hand, so as not to load their servers.

## A note on the source language

The code, its comments and the commit history are in Polish; the user interface and this README
are bilingual. Every user-facing string lives in `R/teksty.R` with both language versions side
by side, so adding or changing interface text needs no Polish: a new string is one entry
(`pl` and `en`), called as `tlumacz("key")`. `tests/test_teksty.R` enforces that no key is left
untranslated, that `%s` / `%d` placeholders match across both versions and that no unused keys
accumulate in the dictionary.

Identifiers you will meet most often: `starter` = primer, `para` = pair, `matryca` = template,
`spinka` = hairpin, `zlacze` = junction/boundary, `produkt` = product, `ogon` = tail,
`zakres` = range, `kara` = penalty, `wynik` = result, `teksty` = strings.

## License

GNU Affero General Public License v3.0 or later ([LICENSE](LICENSE)). You may use, study,
modify and redistribute this, including commercially. The condition is that derivative works
stay under the same licence — and, because section 13 covers network use, that includes running
a modified version as a web service: its users must be able to get its source. The intent is
simple, and the same one Primer3 has had since 1996: improvements to this tool stay available
to the people who use it.

To cite it, see [CITATION.cff](CITATION.cff).
