"""Projektuje startery Primer3 na tych samych matrycach i tych samych ograniczeniach,
a potem ocenia OBA zestawy par narzedziami termodynamicznymi Primer3.

Dzieki temu nasze pary sa sadzone kryteriami narzedzia, ktore ludzie juz maja i ktoremu ufaja,
a nie naszymi wlasnymi. To jest sens tego porownania.
"""
import csv, json, sys, time
import primer3

SOLE = dict(mv_conc=50, dv_conc=1.5, dntp_conc=0.6, dna_conc=50)
GLOBAL = {
    'PRIMER_OPT_SIZE': 20, 'PRIMER_MIN_SIZE': 18, 'PRIMER_MAX_SIZE': 25,
    'PRIMER_OPT_TM': 60.0, 'PRIMER_MIN_TM': 57.0, 'PRIMER_MAX_TM': 63.0,
    'PRIMER_MIN_GC': 40.0, 'PRIMER_MAX_GC': 60.0,
    'PRIMER_PRODUCT_SIZE_RANGE': [[100, 300]],
    'PRIMER_SALT_MONOVALENT': 50.0, 'PRIMER_SALT_DIVALENT': 1.5,
    'PRIMER_DNTP_CONC': 0.6, 'PRIMER_DNA_CONC': 50.0,
    'PRIMER_TM_FORMULA': 1,          # SantaLucia 1998, czyli to samo co u nas
    'PRIMER_SALT_CORRECTIONS': 1,    # poprawka na sol tez SantaLucia 1998
    'PRIMER_NUM_RETURN': 5,
}
csv.field_size_limit(10**7)

geny = list(csv.DictReader(open('benchmark/geny.csv', encoding='utf-8')))
nasze = list(csv.DictReader(open('benchmark/nasze.csv', encoding='utf-8')))

# --- 1. Primer3 projektuje ---------------------------------------------------------------
out, czasy, znalezione = [], {}, 0
for g in geny:
    t0 = time.time()
    try:
        r = primer3.design_primers({'SEQUENCE_ID': g['gen'],
                                    'SEQUENCE_TEMPLATE': g['sekwencja']}, GLOBAL)
    except Exception as e:
        r = {}
        print('  blad dla', g['gen'], e, file=sys.stderr)
    czasy[g['gen']] = time.time() - t0
    n = r.get('PRIMER_PAIR_NUM_RETURNED', 0)
    if n:
        znalezione += 1
    for j in range(n):
        out.append({'gen': g['gen'], 'nr': j + 1,
                    'forward': r['PRIMER_LEFT_%d_SEQUENCE' % j],
                    'reverse': r['PRIMER_RIGHT_%d_SEQUENCE' % j],
                    'tm_f': round(r['PRIMER_LEFT_%d_TM' % j], 2),
                    'tm_r': round(r['PRIMER_RIGHT_%d_TM' % j], 2),
                    'produkt_pz': r['PRIMER_PAIR_%d_PRODUCT_SIZE' % j],
                    'start_f': r['PRIMER_LEFT_%d' % j][0] + 1,
                    'koniec_r': r['PRIMER_RIGHT_%d' % j][0] + 1,
                    'czas_s': round(czasy[g['gen']], 3)})
    if not n:
        out.append({'gen': g['gen'], 'nr': '', 'forward': '', 'reverse': '', 'tm_f': '',
                    'tm_r': '', 'produkt_pz': '', 'start_f': '', 'koniec_r': '',
                    'czas_s': round(czasy[g['gen']], 3)})

with open('benchmark/primer3.csv', 'w', newline='', encoding='utf-8') as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
print('Primer3: para znaleziona dla %d z %d genow, laczny czas %.1f s (mediana %.2f s/gen)'
      % (znalezione, len(geny), sum(czasy.values()),
         sorted(czasy.values())[len(czasy)//2]))

# --- 2. Primer3 ocenia OBA zestawy --------------------------------------------------------
def ocen(f, r):
    if not f or not r:
        return None
    return {
        'tm_f_p3': round(primer3.calc_tm(f, **SOLE, tm_method='santalucia',
                                         salt_corrections_method='santalucia'), 2),
        'tm_r_p3': round(primer3.calc_tm(r, **SOLE, tm_method='santalucia',
                                         salt_corrections_method='santalucia'), 2),
        'spinka_f': round(primer3.calc_hairpin(f, **SOLE).dg / 1000, 2),
        'spinka_r': round(primer3.calc_hairpin(r, **SOLE).dg / 1000, 2),
        'self_f': round(primer3.calc_homodimer(f, **SOLE).dg / 1000, 2),
        'self_r': round(primer3.calc_homodimer(r, **SOLE).dg / 1000, 2),
        'dimer_fr': round(primer3.calc_heterodimer(f, r, **SOLE).dg / 1000, 2),
        'koniec_fr': round(primer3.calc_end_stability(f, r, **SOLE).dg / 1000, 2),
    }

for nazwa, dane in (('nasze', nasze), ('primer3', out)):
    wiersze = []
    for p in dane:
        o = ocen(p.get('forward'), p.get('reverse'))
        if o is None:
            continue
        o.update(gen=p['gen'], nr=p['nr'], zrodlo=nazwa)
        wiersze.append(o)
    tryb = 'w' if nazwa == 'nasze' else 'a'
    with open('benchmark/ocena_p3.csv', tryb, newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=['zrodlo', 'gen', 'nr', 'tm_f_p3', 'tm_r_p3',
                                           'spinka_f', 'spinka_r', 'self_f', 'self_r',
                                           'dimer_fr', 'koniec_fr'])
        if tryb == 'w':
            w.writeheader()
        w.writerows(wiersze)
    print('ocenione przez Primer3: %-8s %d par' % (nazwa, len(wiersze)))
