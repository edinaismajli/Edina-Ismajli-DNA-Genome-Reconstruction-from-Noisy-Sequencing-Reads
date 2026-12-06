# Rezultatet e eksperimenteve

Gjeneruar me `python3 experiments.py` (606 s). Të dhënat janë të simuluara: gjenom i rastësishëm me mutacione, reads rreth 150 baza me gabime sekuencimi, gjysma në vargun tjetër, 2% dublikata dhe mbulim që ndryshon. Kohët varen nga kompjuteri.

## Shkallëzueshmëria (mbulim 30x, gabim 1%)

| Reads | Gjenomi | Çifte të krahasuara | Të gjitha çiftet | Koha (s) | Memoria (MB) | Contigs | Edit distance | F1 mutacionet |
|---|---|---|---|---|---|---|---|---|
| 510 | 2500 | 6722 | 124750 | 2.4 | 19 | 1 | 2 | 1.000 |
| 1021 | 5000 | 14044 | 499500 | 4.6 | 25 | 1 | 11 | 1.000 |
| 2032 | 10000 | 31313 | 1997001 | 9.7 | 37 | 1 | 10 | 1.000 |
| 4090 | 20000 | 60456 | 8002000 | 19.4 | 60 | 1 | 8 | 1.000 |
| 8174 | 40000 | 115394 | 31996000 | 37.1 | 105 | 1 | 10 | 1.000 |
| 16335 | 80000 | 233148 | 128024001 | 76.9 | 196 | 1 | 6 | 1.000 |

Eksponenti i kohës (katrorët më të vegjël mbi log-log): 1.01 (1 = linear, 2 = kuadratik). Memoria është maksimumi i programit deri në atë rresht.

## Indeksi i k-mer-ave kundrejt krahasimit të të gjitha çifteve

| Reads | Metoda | Çifte të krahasuara | Koha e mbivendosjeve (s) | Contigs | Edit distance |
|---|---|---|---|---|---|
| 202 | indeks | 2757 | 0.33 | 1 | 3 |
| 202 | naive | 19900 | 0.82 | 1 | 3 |
| 409 | indeks | 5812 | 0.72 | 1 | 9 |
| 409 | naive | 79800 | 2.59 | 1 | 9 |
| 815 | indeks | 11681 | 1.52 | 1 | 5 |
| 815 | naive | 319600 | 8.98 | 1 | 5 |
| 1637 | indeks | 23344 | 3.05 | 1 | 18 |
| 1637 | naive | 1279200 | 33.85 | 1 | 18 |

Eksponenti i kohës: naive 1.78, me indeks 1.07.

## Rruga e Hamiltonit: greedy kundrejt provimit të të gjitha renditjeve

| Reads | Renditje të provuara | Koha e plotë (s) | Koha greedy (s) | Mbivendosja (e plotë / greedy) |
|---|---|---|---|---|
| 4 | 24 | 0.000 | 0.0000 | 420 / 420 |
| 5 | 120 | 0.000 | 0.0000 | 560 / 560 |
| 6 | 720 | 0.000 | 0.0000 | 700 / 700 |
| 7 | 5040 | 0.002 | 0.0001 | 840 / 840 |
| 8 | 40320 | 0.018 | 0.0001 | 980 / 980 |
| 9 | 362880 | 0.163 | 0.0001 | 1120 / 1120 |

Renditjet rriten si n! (faktoriel): çdo read shtesë i shumëzon me n.

## Rruga e Hamiltonit (greedy) kundrejt rrugës së Eulerit (De Bruijn), 10 kb

| Gabimi | Metoda | Contigs | Gjenomi % | Edit distance | F1 | Koha (s) |
|---|---|---|---|---|---|---|
| 0% | greedy | 1 | 99.90 | 10 | 1.000 | 2.9 |
| 0% | debruijn | 1 | 99.81 | 19 | 1.000 | 2.3 |
| 1% | greedy | 1 | 99.98 | 5 | 1.000 | 9.4 |
| 1% | debruijn | 2 | 99.51 | 76 | 0.960 | 4.8 |
| 3% | greedy | 1 | 99.97 | 4 | 1.000 | 14.9 |
| 3% | debruijn | 13 | 95.72 | 598 | 0.952 | 7.0 |

## Gabimet e sekuencimit: parametra automatikë kundrejt k = 15 dhe pragut 0.10, 10 kb

| Gabimi | Parametrat | k | Pragu | Contigs | Edit distance | F1 |
|---|---|---|---|---|---|---|
| 0% | auto | 15 | 0.10 | 1 | 12 | 1.000 |
| 0% | fiks | 15 | 0.10 | 1 | 12 | 1.000 |
| 1% | auto | 15 | 0.10 | 1 | 7 | 1.000 |
| 1% | fiks | 15 | 0.10 | 1 | 7 | 1.000 |
| 3% | auto | 13 | 0.15 | 1 | 2 | 1.000 |
| 3% | fiks | 15 | 0.10 | 6 | 911 | 0.917 |
| 5% | auto | 11 | 0.24 | 1 | 6 | 1.000 |
| 5% | fiks | 15 | 0.10 | 111 | 25793 | 0.369 |
| 8% | auto | 11 | 0.30 | 18 | 3165 | 0.522 |
| 8% | fiks | 15 | 0.10 | 322 | 80078 | 0.103 |

## Mbulimi (10 kb, gabim 1%)

| Mbulimi | Reads | Contigs | Gjenomi % | Edit distance | Recall |
|---|---|---|---|---|---|
| 5x | 346 | 9 | 98.06 | 349 | 0.818 |
| 8x | 544 | 2 | 99.26 | 75 | 1.000 |
| 10x | 683 | 2 | 98.99 | 102 | 0.909 |
| 15x | 1021 | 1 | 99.87 | 13 | 1.000 |
| 20x | 1359 | 1 | 99.86 | 14 | 1.000 |
| 30x | 2048 | 1 | 99.94 | 6 | 1.000 |

## Rajonet e përsëritura (20 kb, sekuenca me 1000 baza e kopjuar disa herë)

| Kopjet | Contigs | Gjenomi % | Bashkime të gabuara | F1 |
|---|---|---|---|---|
| 0 | 1 | 99.96 | 0 | 1.000 |
| 3 | 4 | 91.73 | 1 | 0.826 |
| 5 | 5 | 85.13 | 0 | 0.857 |

## Gjatësia e k-mer-it (10 kb, gabim 3%, pragu 0.15)

| k | Çifte të krahasuara | Contigs | Edit distance | Koha (s) |
|---|---|---|---|---|
| 11 | 30793 | 1 | 22 | 15.4 |
| 13 | 28224 | 1 | 22 | 14.9 |
| 15 | 26743 | 2 | 190 | 14.9 |
| 19 | 23610 | 5 | 736 | 14.3 |
| 23 | 20009 | 23 | 3938 | 13.9 |

## Mbivendosja minimale (10 kb, mbulim 10x, gabim 1%)

| min_overlap | Mbivendosje | Contigs | Gjenomi % | Edit distance |
|---|---|---|---|---|
| 20 | 2823 | 1 | 99.76 | 24 |
| 30 | 2667 | 1 | 99.76 | 24 |
| 60 | 2080 | 1 | 99.76 | 24 |
| 100 | 1229 | 21 | 99.50 | 1680 |

