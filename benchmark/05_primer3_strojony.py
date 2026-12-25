"""Czy nasza przewaga na strukturach bierze sie z lepszego doboru, czy tylko z tego,
ze Primer3 domyslnie ich nie wazy w rankingu?

Primer3 liczy struktury termodynamicznie i odrzuca po progach, ale wagi w funkcji kary
(PRIMER_WT_SELF_ANY_TH i pokrewne) maja domyslnie 0 - czyli nie szereguje po nich.
Wlaczamy je i powtarzamy. Jesli strojony Primer3 nas dogoni, przewaga byla artefaktem
ustawien domyslnych i tak trzeba to napisac.
"""
import csv, time, primer3
csv.field_size_limit(10**7)

SOLE = dict(mv_conc=50, dv_conc=1.5, dntp_conc=0.6, dna_conc=50)
BAZA = {
    'PRIMER_OPT_SIZE': 20, 'PRIMER_MIN_SIZE': 18, 'PRIMER_MAX_SIZE': 25,
    'PRIMER_OPT_TM': 60.0, 'PRIMER_MIN_TM': 57.0, 'PRIMER_MAX_TM': 63.0,
    'PRIMER_MIN_GC': 40.0, 'PRIMER_MAX_GC': 60.0,
    'PRIMER_PRODUCT_SIZE_RANGE': [[100, 300]],
    'PRIMER_SALT_MONOVALENT': 50.0, 'PRIMER_SALT_DIVALENT': 1.5,
    'PRIMER_DNTP_CONC': 0.6, 'PRIMER_DNA_CONC': 50.0,
    'PRIMER_TM_FORMULA': 1, 'PRIMER_SALT_CORRECTIONS': 1, 'PRIMER_NUM_RETURN': 1,
}
STROJONE = dict(BAZA, **{
    'PRIMER_WT_SELF_ANY_TH': 1.0, 'PRIMER_WT_SELF_END_TH': 1.0,
    'PRIMER_WT_HAIRPIN_TH': 1.0,
    'PRIMER_PAIR_WT_COMPL_ANY_TH': 1.0, 'PRIMER_PAIR_WT_COMPL_END_TH': 1.0,
})

def najgorsza(f, r):
    return min(primer3.calc_hairpin(f, **SOLE).dg, primer3.calc_hairpin(r, **SOLE).dg,
               primer3.calc_homodimer(f, **SOLE).dg, primer3.calc_homodimer(r, **SOLE).dg,
               primer3.calc_heterodimer(f, r, **SOLE).dg) / 1000

geny = list(csv.DictReader(open('benchmark/geny.csv', encoding='utf-8')))
wyniki, per_gen = {}, {}
for nazwa, ust in (('domyslny', BAZA), ('strojony', STROJONE)):
    wart, t0 = [], time.time()
    per_gen[nazwa] = {}
    for g in geny:
        r = primer3.design_primers({'SEQUENCE_ID': g['gen'],
                                    'SEQUENCE_TEMPLATE': g['sekwencja']}, ust)
        if r.get('PRIMER_PAIR_NUM_RETURNED', 0):
            v = najgorsza(r['PRIMER_LEFT_0_SEQUENCE'], r['PRIMER_RIGHT_0_SEQUENCE'])
            wart.append(v); per_gen[nazwa][g['gen']] = v
    wyniki[nazwa] = (wart, time.time() - t0)

# nasze, policzone tym samym narzedziem
nasze = [p for p in csv.DictReader(open('benchmark/nasze.csv', encoding='utf-8'))
         if p['nr'] == '1']
per_gen['nasze'] = {p['gen']: najgorsza(p['forward'], p['reverse']) for p in nasze}
wyniki['nasze'] = (list(per_gen['nasze'].values()), None)

# zapis po genach, zeby R mogl zrobic test na parach
with open('benchmark/struktury.csv', 'w', newline='', encoding='utf-8') as fh:
    w = csv.writer(fh); w.writerow(['gen', 'nasze', 'p3_domyslny', 'p3_strojony'])
    for g in geny:
        n = g['gen']
        w.writerow([n, per_gen['nasze'].get(n, ''), per_gen['domyslny'].get(n, ''),
                    per_gen['strojony'].get(n, '')])
with open('benchmark/czasy.csv', 'w', newline='', encoding='utf-8') as fh:
    w = csv.writer(fh); w.writerow(['wariant', 'czas_s'])
    w.writerow(['p3_domyslny', round(wyniki['domyslny'][1], 2)])
    w.writerow(['p3_strojony', round(wyniki['strojony'][1], 2)])

print('Najgorsza struktura w pierwszej parze, kcal/mol (liczy Primer3):')
print('%-24s %6s %8s %8s %8s %6s' % ('', 'n', 'mediana', 'srednia', 'minimum', '<= -9'))
for k in ('nasze', 'domyslny', 'strojony'):
    v, t = wyniki[k]
    v2 = sorted(v)
    etyk = {'nasze': 'nasz silnik', 'domyslny': 'Primer3 domyslny',
            'strojony': 'Primer3 z wagami struktur'}[k]
    print('%-24s %6d %8.2f %8.2f %8.2f %6d%s' % (etyk, len(v), v2[len(v2)//2],
          sum(v)/len(v), min(v), sum(1 for x in v if x <= -9),
          '' if t is None else '   (%.1f s)' % t))
