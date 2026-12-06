# Rindërtimi i ADN-së nga reads me zhurmë (versioni Python për fillestarë)

Ky program e rindërton një sekuencë të ADN-së nga shumë copa të shkurtra (reads) që janë të parenditura, kanë gabime leximi dhe ndonjëherë janë lexuar nga vargu tjetër i ADN-së. Është shkruar për dikë që sapo ka filluar me algoritmet: kodi është i shkurtër (rreth 1500 rreshta pa testet dhe eksperimentet), çdo funksion bën një gjë dhe çdo hap ka komente në shqip.

- **Gjuha**: Python 3.6 ose më i ri, pa asnjë librari shtesë.
- **Temat e lëndës** që përdoren: relacionet e rekurencës, renditja (merge sort), algoritmet numerike, kompleksiteti, grafet, rruga e Hamiltonit dhe rruga e Eulerit.

## Si ta nisësh

```
python3 main.py examples/sample_reads.fasta
python3 tests.py
```

E para rindërton shembullin me 5 reads (rezultati: një sekuencë me 207 baza, te `output/contigs.fasta`). E dyta ekzekuton 16 testet (rreth 10 sekonda).

Një shembull më i madh, me të dhëna të simuluara:

```
python3 simulate.py data/sim --length 20000 --error-rate 0.01
python3 main.py data/sim/reads.fastq -r data/sim/reference.fasta -o output
python3 evaluate.py data/sim/genome.fasta output/contigs.fasta data/sim/mutations_truth.tsv output/mutations.tsv
```

Rindërtimi zgjat rreth 20 sekonda dhe duhet të japë një contig të vetëm dhe të gjitha mutacionet e vërteta (rreth 20). Në Windows shkruaj `python` ose `py` në vend të `python3`.

## Fjalorth

| Fjala | Kuptimi |
|---|---|
| bazë | një "shkronjë" e ADN-së: A, C, G ose T |
| read | një copë e shkurtër e lexuar nga makina e sekuencimit (këtu rreth 150 baza) |
| reverse-complement | vargu tjetër i ADN-së: lexohet nga fundi dhe A↔T, C↔G; p.sh. ACGTT → AACGT |
| k-mer | një copë me k baza; p.sh. k-mer-at me 3 baza të ACGTC janë ACG, CGT, GTC |
| mbivendosje | fundi i një read-i përputhet me fillimin e një tjetri |
| contig | një pjesë e rindërtuar e gjenomit |
| mbulim (coverage) | sa reads e mbulojnë mesatarisht çdo bazë (p.sh. 30x) |
| mutacion | ndryshim i vërtetë ndaj sekuencës reference: zëvendësim (SNP), inserim (INS) ose fshirje (DEL) |
| edit distance | numri më i vogël i zëvendësimeve, inserimeve dhe fshirjeve që e kthejnë një sekuencë në tjetrën |
| cilësia Phred (Q) | sa e sigurt është një bazë: gabim me probabilitet 10^(−Q/10), p.sh. Q = 30 → 1 gabim në 1000 |

## Ideja

Mendo një fjali të shkruar shumë herë në shirita letre, të prera në copa në vende të rastësishme; disa copa kanë gabime shtypi dhe disa janë të kthyera përmbys. Për ta rindërtuar fjalinë kërkojmë copat që mbivendosen ("…shkruar në shi" dhe "në shirita letre…") dhe i lidhim me radhë. Kur shumë copa e mbulojnë të njëjtin vend, një gabim shtypi në njërën prej tyre del në pakicë dhe korrigjohet.

## Hapat e programit

Të gjithë hapat janë te funksioni `assemble` në `main.py`.

| Hapi | Çfarë bëhet | Skedari, funksioni | Tema |
|---|---|---|---|
| 1 | Leximi i reads | `dna_utils.py`, `read_sequences` | – |
| 2 | Heqja e dublikatave (edhe kur njëra është në vargun tjetër) | `main.py`, `assemble` | bashkësi (set) |
| 3 | Të gjitha reads kthehen në të njëjtin drejtim | `graph.py`, `orient_reads` | graf, BFS, ngjyrosje me 2 ngjyra |
| 4 | Indeksi i k-mer-ave dhe kandidatët | `overlap.py`, `build_index`, `count_shifts`, `best_shifts` | hashing (fjalor) |
| 5 | Kontrolli i mbivendosjeve | `overlap.py`, `find_overlaps`, `compare_reads`, `align` | programim dinamik, rekurencë |
| 6 | Rruga e Hamiltonit (greedy, ose e plotë për pak reads) | `graph.py`, `greedy_paths`, `exact_path` | rruga e Hamiltonit, merge sort |
| 6b | Ose: grafi De Bruijn dhe rruga e Eulerit | `debruijn.py`, `debruijn_assemble`, `hierholzer` | rruga e Eulerit |
| 7 | Korrigjimi i gabimeve me votim | `consensus.py`, `polish` | votim i shumicës |
| 8 | Mutacionet ndaj reference-s | `variants.py`, `call_mutations` | programim dinamik |
| 9 | Vlerësimi ndaj origjinalit | `evaluate.py`, `evaluate`, `compare_mutations` | metrikat |

## Shembull hap pas hapi: 5 reads

`examples/sample_reads.fasta` ka 5 reads me nga 80 baza. `read_2` ka një gabim, `read_4` është lexuar nga vargu tjetër.

1. **Orientimi**: `read_4` ndan k-mer-a me të tjerët vetëm pasi kthehet në reverse-complement, prandaj BFS i jep ngjyrë tjetër dhe kthehet (raporti: "te kthyera (RC): 1").
2. **Indeksi**: nga 10 çifte të mundshme krahasohen vetëm 5, ato që kanë k-mer-a të përbashkët.
3. **Mbivendosjet** (brinjët e grafit): read_1 → read_2 (40 baza, 1 gabim), read_2 → read_3 (40), read_3 → read_4 (40), read_4 → read_5 (73), read_3 → read_5 (33).
4. **Greedy**: brinjët renditen sipas gjatësisë: 73, 40, 40, 40, 33. Pranohen me radhë; brinja 33 refuzohet sepse read_3 ka tashmë pasardhës. Rruga: read_1 → read_2 → read_3 → read_4 → read_5.
5. **Sekuenca**: 80 + 40 + 40 + 40 + 7 = **207 baza** (5 × 80 baza minus mbivendosjet 40 + 40 + 40 + 73 = 193).
6. **Rruga e plotë** (`python3 main.py examples/sample_reads.fasta --method exact`): provohen të gjitha 5! = 120 renditjet; më e mira ka po ato 193 baza mbivendosje, pra e njëjta rrugë.

## Algoritmet

### a. Indeksi i k-mer-ave dhe kandidatët (`overlap.py`)

Krahasimi i çdo çifti reads kërkon n(n − 1)/2 krahasime: me 16 mijë reads rreth 128 milionë. Prandaj ndërtojmë një **indeks**: një fjalor (dict) i Python-it ku çelësi është një k-mer dhe vlera është lista e vendeve ku shfaqet (read-i, pozicioni). Fjalori është tabelë hash, prandaj gjetja e një k-mer-i kushton mesatarisht O(1).

- `build_index`: ruan çdo k-mer të 4-t të çdo read-i (për k = 11 çdo të 2-tin), që indeksi të zërë më pak memorie; read-i që kërkohet përdor të gjithë k-mer-at e vet. Dy reads me një pjesë të përbashkët pa gabime me ≥ k + 3 baza ndajnë patjetër një k-mer të ruajtur.
- `remove_repeats`: heq k-mer-at që shfaqen shumë herë (më shumë se 10 × mediana, të paktën 20); ata vijnë nga përsëritjet dhe japin kandidatë të rremë.
- `count_shifts`: për çdo k-mer të read-it gjen ku shfaqet në reads e tjera dhe llogarit **zhvendosjen** = pozicioni këtu − pozicioni atje. Nëse dy reads mbivendosen vërtet, shumë k-mer-a japin të njëjtën zhvendosje.
- `best_shifts`: për çdo read tjetër merr zhvendosjen me më shumë vota. Me të paktën 2 vota çifti bëhet **kandidat**; vetëm kandidatët kontrollohen në hapin b.

### b. Kontrolli i mbivendosjes (`overlap.py`)

- `compare_reads`: zhvendosja na thotë cilat baza duhet të përputhen. Krahasojmë bazë për bazë (koha O(L)). Nëse ka pak ndryshime, mjafton: këto janë zëvendësime.
- Nëse ka shumë ndryshime, ka gjasë të ketë një inserim ose fshirje, dhe përdorim **programimin dinamik** (`align`). Pikët: +1 për përputhje, −1 për çdo gabim. Relacioni i rekurencës:

  ```
  S[i][j] = max( S[i-1][j-1] + (+1 nëse a[i-1] == b[j-1], përndryshe -1),
                 S[i-1][j] - 1,        # baza a[i-1] mungon në b
                 S[i][j-1] - 1 )       # baza b[j-1] mungon në a
  ```

  Rreshtimi mund të fillojë dhe të mbarojë në skajet e tabelës pa kosto, prandaj gjen mbivendosjen e fundit të njërit read me fillimin e tjetrit. Llogariten vetëm qelizat afër diagonales së pritur (një "brez" me gjerësi 2·6 + 1), prandaj koha është O(L · 13) në vend të O(L²). Në fund ndjekim drejtimet mbrapsht (traceback) dhe marrim rreshtimin.
- Mbivendosja pranohet nëse ka të paktën `min_overlap` baza (30) dhe gabimet janë ≤ pragu × gjatësia.
- Nëse njëri read rreshtohet i tëri, ai është **brenda** tjetrit: nuk sjell sekuencë të re, prandaj nuk hyn në graf (por përdoret në votim).
- `edit_distance` është forma klasike e së njëjtës ide: D[i][j] = min(D[i−1][j] + 1, D[i][j−1] + 1, D[i−1][j−1] + c), me c = 0 për baza të njëjta dhe 1 për të ndryshme. Koha O(m·n), hapësira O(n) (ruhen vetëm dy rreshta).

### c. Grafi (`graph.py`)

- **Orientimi** (`orient_reads`): dy reads me ≥ 3 k-mer-a të përbashkët lidhen me një brinjë "i njëjti drejtim" ose "drejtim i kundërt". **BFS** (kërkimi në gjerësi) i jep çdo read-i ngjyrë 0 ose 1: fqinji merr të njëjtën ngjyrë ose tjetrën, sipas brinjës (ngjyrosje me 2 ngjyra). Reads me ngjyrë 1 kthehen në reverse-complement. Koha O(n + E).
- **Grafi i mbivendosjeve**: nyje = read, brinjë e drejtuar a → b = "fundi i a përputhet me fillimin e b", me peshë = gjatësia e mbivendosjes (`Edge`).

### d. Rindërtimi (`graph.py`, `debruijn.py`)

- **Rruga e Hamiltonit**: rruga që kalon nga çdo read një herë dhe ka mbivendosjen totale më të madhe jep sekuencën më të shkurtër që i përmban të gjitha reads. Problemi është NP-i vështirë.
  - `greedy_paths` (parazgjedhur): brinjët renditen me **merge sort** nga më e gjata; pranohen me radhë kur burimi s'ka ende pasardhës, caku s'ka ende paraardhës dhe nuk krijohet cikël. Për ciklin mbajmë fillimin dhe fundin e çdo zinxhiri, kështu kontrolli kushton O(1). Koha O(E log E). Nuk garanton zgjidhjen më të mirë (testi `test_greedy_is_not_always_optimal`: greedy 13, optimumi 18).
  - `exact_path` (`--method exact`, deri në 9 reads): provon **të gjitha renditjet** e reads (n! renditje) dhe zgjedh më të mirën. Kështu shihet pse problemi është i vështirë: 9 reads kanë 362 880 renditje, 20 reads mbi 2·10^18.
- **Rruga e Eulerit** (`--method debruijn`): çdo k-mer (k = 25) bëhet brinjë nga 24 bazat e para te 24 bazat e fundit; gjenomi kalon nga çdo brinjë një herë. Sipas teoremës së Eulerit kjo rrugë ekziston kur çdo nyje ka po aq hyrje sa dalje (përveç fillimit dhe fundit). **Hierholzer** (`hierholzer`) e gjen me një stivë në kohë O(E). K-mer-at me gabime shfaqen rrallë dhe hiqen: pragu zgjidhet te "lugina" e histogramit të frekuencave (`choose_min_count`). Dallimi: rruga e Hamiltonit (çdo nyje një herë) është NP-i vështirë, rruga e Eulerit (çdo brinjë një herë) zgjidhet shpejt.
- Sekuenca e rrugës (`spell`): read-i i parë + pjesa e çdo read-i pas mbivendosjes.

### e. Korrigjimi i gabimeve dhe mutacionet (`consensus.py`, `variants.py`)

- **Votimi** (`polish`): çdo read vendoset në contig (me k-mer-a dhe, nëse duhet, programim dinamik). Për çdo pozicion numërohen votat për A, C, G, T dhe fshirje; fiton më e shpeshta. Me cilësi, vota ka peshë Q/10, që bazat e pasigurta të peshojnë më pak. Bëhen 2 raunde.
- **Gabim apo mutacion?** Me 1% gabime, në një pozicion me 30 reads pritet vetëm 0.3 reads me gabim, ndërsa një mutacion i vërtetë gjendet në të 30 reads. Votimi i heq gabimet dhe i ruan mutacionet. Kur aleli i dytë ka ≥ 25% të votave dhe të paktën 3 reads, vendi shënohet si "me dy alele" (p.sh. heterozigot).
- **Mutacionet** (`call_mutations`): contig-u rreshtohet me reference-n në copa me 1000 baza (me programim dinamik); çdo ndryshim bëhet SNP, INS ose DEL. Sa reads e mbështesin vendos filtrin: `PASS` (≥ 70%), `Mixed` (30–70%), `LowSupport` (< 30%), `LowDepth` (< 3 reads).

### Zgjedhja automatike e parametrave (sfida d)

Nëse skedari ka cilësi (FASTQ), norma e gabimit e vlerësohet si mesatarja e 10^(−Q/10). Dy reads me gabime e kanë rreth 2e ndryshime në mbivendosje; pragu merret 5e (me rezervë), mes 0.10 dhe 0.30. Me më shumë gabime merret k më i vogël: k = 15 për e < 2%, 13 për e < 4%, përndryshe 11. Pa cilësi: k = 15 dhe pragu 0.15.

## Input-i dhe output-i

**Input**: FASTA, FASTQ (me cilësi), tekst (një sekuencë për rresht) ose tabelë me kolonën `sequence` (si `human_data.txt` nga Kaggle). Parametrat: `--min-overlap` (30), `-k` (automatik), `--error-rate` (automatik), `-r` reference, `--method greedy|exact|debruijn`, `--naive`.

**Output** te dosja `output/`:

| Skedari | Përmbajtja |
|---|---|
| `contigs.fasta` | sekuenca e rindërtuar |
| `mutations.tsv` | mutacionet (vetëm me `-r`): pozicioni, tipi, REF, ALT, reads që mbulojnë vendin, reads që e mbështesin, filtri |
| `report.txt` | statistikat: reads të përdorura, dublikatat, çiftet e krahasuara, mbivendosjet dhe cilësia mesatare e tyre, gjatësia, koha e çdo hapi, memoria |
| `mixed_sites.tsv` | vendet me dy alele |

Memoria matet me modulin `resource`, që ekziston vetëm në Linux dhe Mac; në Windows rreshti i memories nuk shfaqet.

## Metrikat (`evaluate.py`)

| Metrika | Si llogaritet |
|---|---|
| Edit distance dhe saktësia | contigs rreshtohen me origjinalin; numërohen ndryshimet në rreshtim, bazat e origjinalit që mungojnë dhe bazat e tepërta; saktësia = 1 − edit distance / gjatësia |
| Mutacionet e gjetura saktë | thirrjet PASS dhe Mixed që përputhen me mutacionet e vërteta; precision, recall, F1 |
| Reads të përfshira | read-i rreshtohet të paktën 50% në rezultat |
| Pjesa e gjenomit, N50, bashkime të gabuara | pjesa e origjinalit e mbuluar nga contigs; N50 = gjatësia L ku contigs ≥ L mbulojnë gjysmën e totalit; bashkim i gabuar = kërcim > 1000 baza brenda një contig-u |
| Koha, memoria, çiftet e krahasuara | raporti i `main.py` |

## Kompleksiteti

n reads, L gjatësia e një read-i (rreth 150), N = n·L baza, E brinjë, c kandidatë për read.

| Hapi | Koha | Hapësira |
|---|---|---|
| Dublikatat (bashkësi) | O(N) | O(N) |
| Indeksi (fjalor) | O(N) | O(N) |
| Kandidatët | O(N) gjetje në fjalor | O(c) për read |
| Mbivendosjet | O(n·c·L) (krahasimi bazë për bazë), O(L·13) kur duhet programimi dinamik | O(L·13) |
| Krahasimi naiv (për krahasim) | O(n²·L) | O(N) |
| Orientimi (BFS) | O(N + n + E) | O(n + E) |
| Rruga greedy | O(E log E) (merge sort) | O(n + E) |
| Rruga e plotë | O(n! · n) | O(n) |
| De Bruijn + Hierholzer | O(N) | O(N) |
| Votimi | O(N) për raund | O(gjatësia e gjenomit) |

Me mbulim të njëjtë, çdo read ka afërsisht të njëjtin numër kandidatësh (rreth 14), prandaj koha totale rritet afërsisht **linearisht** me numrin e reads.

## Rezultatet

`python3 experiments.py` (rreth 10 minuta; `--quick` rreth 3.5 minuta) krijon të dhëna të simuluara, i rindërton, i vlerëson dhe shkruan tabelat te `experiments/results.md` dhe `experiments/*.csv`. Kohët më poshtë janë matur në një server Linux; në një laptop mund të jenë pak më të ndryshme.

**Shkallëzueshmëria** (mbulim 30x, 1% gabime):

| Reads | Gjenomi | Çifte të krahasuara / të gjitha | Koha | Memoria | Contigs | Edit distance | F1 mutacionet |
|---|---|---|---|---|---|---|---|
| 510 | 2.5 kb | 6722 / 124750 | 2.4 s | 19 MB | 1 | 2 | 1.000 |
| 2032 | 10 kb | 31313 / 1997001 | 9.7 s | 37 MB | 1 | 10 | 1.000 |
| 8174 | 40 kb | 115394 / 31996000 | 37.1 s | 105 MB | 1 | 10 | 1.000 |
| 16335 | 80 kb | 233148 / 128024001 | 76.9 s | 196 MB | 1 | 6 | 1.000 |

Reads rriten 32 herë dhe koha 32 herë: eksponenti i matur (katrorët më të vegjël mbi log(koha) dhe log(reads)) është **1.01**, pra rritje lineare. Në çdo madhësi del një contig i vetëm dhe të gjitha mutacionet gjenden.

**Indeksi kundrejt krahasimit të të gjitha çifteve** (`--naive`: çdo çift krahasohet me k-mer-at e tij):

| Reads | Çifte (indeks / naive) | Koha e mbivendosjeve (indeks / naive) |
|---|---|---|
| 202 | 2757 / 19900 | 0.33 / 0.82 s |
| 409 | 5812 / 79800 | 0.72 / 2.59 s |
| 815 | 11681 / 319600 | 1.52 / 8.98 s |
| 1637 | 23344 / 1279200 | 3.05 / 33.85 s |

Me indeks koha rritet me eksponent 1.07, me metodën naive me 1.78 (afër 2, kuadratike) dhe me 1637 reads është 11 herë më e ngadaltë. Rezultati (contigs, edit distance) është i njëjtë.

**Rruga e Hamiltonit, të gjitha renditjet kundrejt greedy** (graf i dendur): 4 reads → 24 renditje, 7 → 5040, 9 → 362880 (0.16 s), ndërsa greedy merr rreth 0.0001 s. Renditjet rriten si n!. Në këto të dhëna greedy gjen të njëjtën mbivendosje totale si zgjidhja më e mirë.

**Hamilton kundrejt Eulerit** (10 kb): pa gabime të dyja metodat japin 1 contig (De Bruijn 2.3 s, greedy 2.9 s). Me 1% gabime De Bruijn jep 2 contigs, me 3% 13 contigs, ndërsa greedy mbetet 1 contig: çdo gabim prish deri në 25 k-mer-a dhe rruga e Eulerit ndërpritet.

**Gabimet e sekuencimit** (10 kb, parametra automatikë kundrejt k = 15 dhe pragut 0.10):

| Gabimi | Automatikë: k / pragu / contigs / F1 | Fiks: contigs / F1 |
|---|---|---|
| 1% | 15 / 0.10 / 1 / 1.000 | 1 / 1.000 |
| 3% | 13 / 0.15 / 1 / 1.000 | 6 / 0.917 |
| 5% | 11 / 0.24 / 1 / 1.000 | 111 / 0.369 |
| 8% | 11 / 0.30 / 18 / 0.522 | 322 / 0.103 |

**Parametrat e tjerë** (10 kb):
- Gjatësia e k-mer-it (3% gabime, pragu 0.15): k = 11 ose 13 → 1 contig, k = 15 → 2, k = 19 → 5, k = 23 → 23. K-mer-at e gjatë rrallë janë pa gabim.
- Mbivendosja minimale (mbulim 10x): 20, 30 ose 60 → 1 contig; 100 → 21 contigs.
- Mbulimi: 5x → 9 contigs, 8x dhe 10x → 2, nga 15x → 1 contig.
- Përsëritjet (20 kb, sekuenca me 1000 baza e kopjuar): pa kopje 1 contig; 3 kopje 4 contigs dhe 1 bashkim i gabuar; 5 kopje 5 contigs dhe 85% e gjenomit.

## Kërkesat dhe sfidat

| Kërkesa / sfida | Ku dhe si |
|---|---|
| 1. Zbulimi efikas i mbivendosjeve | `find_overlaps`: vetëm kandidatët nga indeksi; krahasim i shpejtë bazë për bazë, programim dinamik vetëm kur duhet |
| 2. Indeksimi | `build_index`: fjalor k-mer → vendet (k-mer hashing) |
| 3. Grafi i mbivendosjeve | `Edge` me peshë = gjatësia e mbivendosjes; orientimi me BFS |
| 4. Rindërtimi nga grafi | rruga e Hamiltonit (greedy ose e plotë), rruga e Eulerit (De Bruijn) |
| 5. Gabimet | edit distance / programim dinamik në mbivendosje; votim i shumicës |
| 6. Mutacionet | `call_mutations`: SNP, INS, DEL me mbështetjen nga reads |
| 7. Shkallëzueshmëria | `experiments.py`: 510 → 16335 reads, eksponenti 1.01 |
| a. Shmangia e O(n²) | 233148 nga 128 milionë çifte krahasohen (0.18%) |
| b. Gabime kundrejt mutacioneve | votimi dhe filtrat sipas pjesës së reads që e mbështet |
| c. Graf i madh | dublikatat dhe reads brenda të tjerave hiqen para grafit |
| d. Zgjedhja e k dhe pragut | automatikisht nga cilësitë; tabelat e gabimeve dhe të k-së |
| e. Përsëritjet | rindërtimi ndalet aty ku grafi ka disa rrugë; kufizim i pranuar |
| f. Saktësia kundrejt kohës | greedy (shpejt) kundrejt rrugës së plotë (n!); De Bruijn më i shpejtë, por më pak tolerant |
| g. Nga mijëra në dhjetëra mijëra reads | rritje lineare (16 mijë reads në rreth 77 s) |

## Kufizimet

- Python është shumë më i ngadaltë se C++: 16 mijë reads kërkojnë rreth 77 s. Për qindra mijëra reads duhet versioni C++.
- Rezultatet janë me të dhëna të simuluara. `human_data.txt` i Kaggle ka sekuenca të veçanta, jo reads; mund të përdoret si reference për simulatorin: `python3 simulate.py data/kaggle_sim --reference data/kaggle/human_data.txt --length 20000`.
- Me 8% gabime rindërtimi copëtohet (18 contigs).
- Përsëritjet më të gjata se reads nuk zgjidhen.
- Rruga e plotë provohet vetëm deri në 9 reads (n! renditje).
- Memoria nuk matet në Windows.

## Testet

`python3 tests.py` ekzekuton 16 teste (rreth 10 s). Çdo algoritëm krahasohet me një version të thjeshtë ose me një rezultat të njohur:

- merge sort me `sorted`; mediana, katrorët më të vegjël, Phred;
- edit distance me rekurencën pa programim dinamik; `align` me tabelën e plotë;
- indeksi gjen read-in dhe zhvendosjen e saktë; mbivendosjet me indeks dhe ato naive janë të njëjta;
- orientimi, greedy dhe rruga e plotë në një gjenom të njohur; një graf ku greedy nuk është optimal (13 kundrejt 18);
- De Bruijn me reads pa gabime jep gjenomin e plotë;
- votimi korrigjon 6 gabime të futura në një contig;
- SNP, INS dhe DEL ndaj reference-s; metrikat e vlerësimit; simulatori; leximi i skedarëve;
- shembulli me 5 reads (207 baza) dhe një rindërtim i plotë me të dhëna të simuluara.

## Deklarata për përdorimin e AI

Ky version në Python u shkrua me ndihmën e asistentit AI Kiro në dhjetor 2026, si version më i thjeshtë i projektit në C++. Numrat në këtë dokument janë matur me `experiments.py`.


## Test shkallëzueshmërie deri në rreth 200 mijë reads

Për të matur vetëm shkallëzueshmërinë, ekzekuto:

```
python experiments.py --scalability-only
```

Ky opsion shton gjenome 200,000, 500,000 dhe 1,000,000 baza. Me mbulim 30x dhe reads rreth 150 baza, gjenomi 1,000,000 baza krijon afërsisht 200,000 reads. Rezultatet ruhen veçmas te `experiments/scalability_large_results.md` dhe `experiments/scalability_large.csv`; tabelat e vjetra nuk mbishkruhen. Ky është test i vërtetë dhe mund të marrë shumë kohë e memorie. Në Windows, ky version nuk raporton memorien maksimale.
