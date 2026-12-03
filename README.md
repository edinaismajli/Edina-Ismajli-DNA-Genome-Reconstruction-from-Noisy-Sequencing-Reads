# DNA Genome Reconstruction from Noisy Sequencing Reads

Rindërtimi i një sekuence të panjohur të ADN-së nga shumë reads të shkurtra, të parenditura dhe me gabime (zëvendësime, inserime, fshirje). Reads mund të jenë të dyfishta, në orientimin reverse-complement dhe me mbulim të ndryshëm. Projekt për lëndën **Dizajni dhe Analiza e Algoritmeve**, në C++17 pa librari të jashtme.

## Përmbledhje

Programi `dna_assembler`:

1. gjen mbivendosjet mes reads me një indeks k-mer (minimizer-a kanonikë) dhe programim dinamik në brez (banded), pa krahasuar të gjitha çiftet;
2. ndërton grafin e mbivendosjeve, e thjeshton dhe nxjerr contigs si rrugë pa degëzime (unitig) ose me strategji greedy;
3. korrigjon gabimet e sekuencimit me konsensus të peshuar me cilësitë Phred;
4. raporton mutacionet (SNP, inserime, fshirje) ndaj një reference, me mbështetjen nga reads.

Ka edhe simulator të të dhënave me të vërtetën e njohur (`simulate`) dhe vlerësim (`evaluate`): edit distance, saktësia, pjesa e gjenomit e rindërtuar, mutacionet e gjetura saktë.

Rezultatet kryesore, të matura me `experiments/run_experiments.py` (të dhëna sintetike, AMD EPYC 9354, 16 thread-e):

| Matja | Rezultati |
|---|---|
| 407881 reads (gjenom 2 Mb, mbulim 30x, 1% gabime) | 27.3 s, 1139 MB (1.11 GB) memorie maksimale, 1 contig, edit distance 5, 2349 nga 2349 mutacione të gjetura |
| Krahasime kandidate | 10.8 milionë nga 160 miliardë çifte të mundshme (0.0068%) |
| Rritja nga 1021 në 407881 reads | koha rritet linearisht (eksponenti log-log 1.00 për ≥ 5000 reads, 0.97 për të gjitha); krahasimi naiv i të gjitha çifteve rritet në mënyrë kuadratike (2.03) |
| Indeksi kundrejt krahasimit naiv (2041 reads) | 76.6 herë më pak krahasime, faza e mbivendosjeve 912 herë më e shpejtë, i njëjti rezultat |
| Gabime sekuencimi 0–5% (gjenom 100 kb) | 1–3 contigs, F1 e mutacioneve 0.992–1.000 |
| 16 thread-e | 12.1 herë më shpejt se 1 thread, rezultat identik |

## Kërkesat dhe ku plotësohen

| Kërkesa | Ku | Si |
|---|---|---|
| 1. Zbulimi efikas i mbivendosjeve | `overlap_graph.cpp` (`findOverlaps`), `overlap.cpp` (`overlapAlign`) | kandidatët nga indeksi verifikohen me DP mbivendosjeje në brez rreth diagonales së pritur |
| 2. Indeksimi për të shmangur krahasimet e panevojshme | `kmer_index.cpp` (`MinimizerIndex`) | k-mer hashing me minimizer-a kanonikë dhe indeks i invertuar hash → (read, pozicion, drejtim) |
| 3. Grafi i mbivendosjeve | `overlap_graph.cpp` (`OverlapGraph`) | nyje = read × orientim, brinjë të peshuara; heqja e përmbajtjeve, reduktimi tranzitiv, flluskat, majat |
| 4. Rindërtimi nga grafi | `OverlapGraph::unitigPaths`, `OverlapGraph::greedyPaths`, `assembler.cpp` | rrugë pa degëzime (unitig) ose greedy me union-find |
| 5. Gabimet me krahasim të përafërt | `overlap.cpp`, `mapper.cpp`, `consensus.cpp` | edit distance në brez me prag gabimi, konsensus i peshuar, Landau–Vishkin në vlerësim |
| 6. Mutacionet dhe variacionet | `variants.cpp` | rreshtim contig → reference, SNP/INS/DEL me mbështetje nga reads, TSV dhe VCF |
| 7. Shkallëzueshmëria | `experiments/run_experiments.py`, `experiments/results/` | 1021 → 407881 reads, krahasim me metodën naive, thread-e, parametra |

Pikat a–e të algoritmit përshkruhen te seksioni *Algoritmi*, input-i dhe output-i te seksionet përkatëse, metrikat te *Vlerësimi dhe metrikat* dhe sfidat a–g te *Sfidat*.

## Struktura e projektit

| Skedari | Përmbajtja |
|---|---|
| `main.cpp` | komandat `assemble`, `simulate`, `evaluate` dhe mënyra e vjetër me argumente pozicionale |
| `read_parser.*` | leximi i FASTA, FASTQ (me cilësi), tekstit dhe TSV (p.sh. `human_data.txt`) |
| `dna_utils.*` | kodimi i bazave, reverse-complement, hash, gjenerator i numrave të rastësishëm, `parallelFor` |
| `kmer_index.*` | minimizer-at dhe indeksi i invertuar |
| `overlap.*` | DP: mbivendosje në brez, rreshtim me traceback, Gotoh, Landau–Vishkin, edit distance klasik |
| `overlap_graph.*` | kandidatët, mbivendosjet, grafi, thjeshtimi, unitig dhe greedy |
| `mapper.*` | hartëzimi i reads në contigs dhe i contigs në reference (zinxhirë anchor-ash) |
| `consensus.*` | pileup, konsensusi, mbështetja për çdo bazë, vendet e përziera |
| `variants.*` | variantet, normalizimi majtas, TSV/VCF |
| `assembler.*` | rrjedha e plotë dhe raporti (tekst, JSON, GFA) |
| `simulator.*` | të dhëna sintetike me të vërtetën e njohur |
| `evaluate.*` | metrikat ndaj sekuencës origjinale |
| `output.*`, `stats.*` | shkrimi i skedarëve, koha, memoria, JSON |
| `Algorithms.*` | kërkimi linear (pikënisja e thjeshtë) |
| `tests.cpp` | 21 teste (rreth 42600 kontrolle) |
| `experiments/` | skripti i eksperimenteve dhe rezultatet (CSV, Markdown, PNG) |
| `examples/sample_reads.fasta` | shembulli i vogël me 5 reads |

## Ndërtimi dhe ekzekutimi

Kërkon një kompajler C++17 dhe CMake ≥ 3.12. U provua me GCC 8.5 dhe Clang 22 në Linux; kodi dhe `CMakeLists.txt` janë shkruar edhe për MSVC, por nuk u ndërtuan në Windows.

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release -j
cd build && ctest --output-on-failure
```

Në Visual Studio hape dosjen si projekt CMake (rekomandohet) ose `DNA Genome Reconstruction.sln`; projekti `.vcxproj` përmban të gjithë skedarët `.cpp` të programit, por jo testet. Programi del te `build/dna_assembler` (Linux) ose `build/Release/dna_assembler.exe` (Windows).

### Shembull i plotë

```
# 1) të dhëna sintetike: gjenom 100 kb, mbulim 30x, 1% gabime sekuencimi, mutacione
./build/dna_assembler simulate -o data/sim --genome-length 100000 --coverage 30 --error-rate 0.01 --seed 1

# 2) rindërtimi dhe mutacionet ndaj reference-s
./build/dna_assembler assemble -i data/sim/reads.fastq -r data/sim/reference.fasta -o output

# 3) vlerësimi ndaj sekuencës origjinale
./build/dna_assembler evaluate --truth data/sim/genome.fasta --assembly output/contigs.fasta \
    --reference data/sim/reference.fasta \
    --truth-variants data/sim/variants_truth.tsv --variants output/variants.tsv
```

Rezultati në kompjuterin e testimit: 20392 reads → 1 contig me 99993 baza, 1.2 s dhe 97 MB memorie; edit distance 20 ndaj origjinalit me 100013 baza (mungojnë bazat e skajeve, që mbulohen nga pak reads) dhe 115 nga 115 mutacione të gjetura (precision = recall = 1).

### Shembulli i vogël (mënyra e vjetër)

```
./build/dna_assembler examples/sample_reads.fasta 30 5 0.15 output_sample.fasta
```

Argumentet janë mbivendosja minimale, k, norma e gabimit dhe skedari i daljes. Pesë reads 80-bazëshe (njëra me një zëvendësim, njëra në reverse-complement) japin një contig me 207 baza; zëvendësimi i `read_2` nuk shfaqet në rezultat. Në projektin e Visual Studio këto argumente janë vendosur tashmë si argumente të programit.

### Opsionet kryesore të `assemble`

| Opsioni | Parazgjedhur | Kuptimi |
|---|---|---|
| `-i FILE` | – | reads (mund të jepet disa herë) |
| `-r FILE` | – | reference për mutacionet dhe `scaffold.fasta` |
| `-o DIR` | `output` | direktoria e rezultateve |
| `-k N` | 13 (automatik me FASTQ) | gjatësia e k-mer-it (5–31) |
| `-w N` | 5 (automatik me FASTQ) | dritarja e minimizer-ave; 1 = të gjithë k-mer-at |
| `--min-overlap N` | 30 | gjatësia minimale e mbivendosjes |
| `--error-rate X` | 0.15 (automatik me FASTQ) | pjesa maksimale e gabimeve në një mbivendosje |
| `--no-auto` | – | mos i zgjidh k, w dhe error_rate nga cilësitë |
| `--naive` | – | krahaso të gjitha çiftet (për krahasim) |
| `--layout unitig\|greedy` | `unitig` | algoritmi i rindërtimit |
| `--polish-rounds N` | 2 | raundet e konsensusit |
| `--no-qualities` | – | konsensus me pesha të barabarta |
| `--min-contig-reads N` | 2 | contigs me më pak reads hidhen |
| `--min-depth N`, `--pass-fraction X` | 3, 0.7 | filtrat e varianteve |
| `--threads N` | 0 = të gjitha | numri i thread-eve |
| `--gfa`, `--overlaps` | – | shkruaj grafin dhe mbivendosjet |

`dna_assembler --help` jep listën e plotë, edhe për `simulate` dhe `evaluate`.

### Dataset-i Kaggle

Burimi i zgjedhur në versionin e parë është [Human DNA Sequences në Kaggle](https://www.kaggle.com/datasets/sooryaprakash12/human-dna-sequences?select=human_data.txt) (`human_data.txt`, kolonat `sequence` dhe `class`). Këto janë sekuenca të veçanta për klasifikim, jo reads të një gjenomi, prandaj përdoren si reference nga e cila krijohen reads sintetike:

```
./build/dna_assembler simulate --reference data/kaggle/human_data.txt --ref-select longest -o data/kaggle_sim
python3 experiments/run_experiments.py --only kaggle --kaggle data/kaggle/human_data.txt
```

`--ref-select` pranon `longest`, `first`, `all` (të gjitha sekuencat e bashkuara) ose `index:N`. Skedari mbahet lokalisht te `data/kaggle/` dhe përjashtohet nga Git. Ai nuk ishte i disponueshëm në kompjuterin ku u bënë eksperimentet, prandaj rezultatet më poshtë janë vetëm me gjenome sintetike; leximi i formatit TSV dhe `--reference` u provuan me një skedar me të njëjtin format. Kur përdoret, në raportin e lëndës duhen shënuar emri, burimi, madhësia dhe licenca e dataset-it sipas faqes në Kaggle.

## Input-i

- **Reads**: FASTA (edhe me shumë rreshta për sekuencë), FASTQ, tekst (një sekuencë për rresht) ose TSV me kolonën `sequence`; formati njihet nga rreshti i parë. Gjatësitë mund të ndryshojnë. Shkronjat e vogla pranohen, `U` → `T`, kodet IUPAC → `N`, karakteret e tjera hiqen; rekordet bosh dhe rekordet FASTQ me cilësi të gabuar hidhen me paralajmërim.
- **Cilësitë** (opsionale): Phred+33 nga FASTQ. Përdoren për zgjedhjen automatike të parametrave dhe për peshat e konsensusit.
- **Parametrat**: `--min-overlap`, `--error-rate`, `-k` (dhe `-w` e pragjet e tjera); në mënyrën e vjetër si argumente pozicionale.

**Zgjedhja automatike e parametrave** (kur hyrja ka cilësi dhe përdoruesi nuk i ka vendosur vetë): norma e gabimit vlerësohet si mesatarja e p = 10^(−Q/10). Në një mbivendosje mes dy reads pritet rreth 2p gabime, prandaj pragu = 2p + 3.5·√(2p/100), i kufizuar në [0.10, 0.30]. Për p < 2% merret k = 15, w = 5; për p < 4% k = 13, w = 5; përndryshe k = 11, w = 2 (k-mer-at e shkurtër dhe të dendur kanë më shumë gjasa të jenë pa gabim).

| Vetia e dataset-it | Trajtimi | Simulimi |
|---|---|---|
| Gabime sekuencimi | DP me prag gabimi; konsensus | `--error-rate` |
| Reads të dyfishta | hash i sekuencës kanonike (edhe dublikatat në reverse-complement) dhe krahasim i saktë; dublikatat nuk hyjnë në graf dhe konsensus | `--duplicate-rate` |
| Inserime/fshirje | gap-e në çdo DP; konsensusi voton edhe inserimet dhe fshirjet | `--error-indel-fraction`, `--indel-rate` |
| Mutacione | variantet ndaj reference-s; vendet e përziera për SNP heterozigote | `--snp-rate`, `--indel-rate`, `--het-fraction` |
| Reverse-complement | minimizer-at kanonikë japin orientimin relativ; çdo read ka dy nyje në graf | `--rc-fraction` |
| Mbulim i ndryshëm | pragje që nuk varen nga mbulimi (≥ 2 minimizer-a, ≥ 2 reads për contig), heqja e majave dhe flluskave; raportohen bazat me mbulim < 3 | `--coverage`, `--coverage-variation` |
| Gjatësi të ndryshme | përmbajtjet trajtohen veçmas; brezi i DP varet nga gjatësia | `--read-length-sd`, `--min-read-length`, `--max-read-length` |
| Baza të panjohura `N` | k-mer-at me `N` anashkalohen; `N` nuk përputhet në DP | `--n-rate` |

Simulatori përdor cilësi të kalibruara: çdo bazë merr Q nga një shpërndarje e mirë (rreth Q35) ose e dobët (rreth Q7) dhe është gabim me probabilitet 10^(−Q/10).

## Output-i

`assemble -o DIR` shkruan:

| Skedari | Përmbajtja |
|---|---|
| `contigs.fasta` | sekuenca e rindërtuar (contigs, më i gjati i pari; në header gjatësia dhe numri i reads) |
| `scaffold.fasta` | me reference: contigs të renditur e të orientuar sipas reference-s, zbrazëtirat me `N` |
| `variants.tsv`, `variants.vcf` | mutacionet/variacionet e gjetura |
| `mixed_sites.tsv` | vendet me dy alele (SNP heterozigote ose kopje të përsëritjeve) |
| `report.txt` | raporti i statistikave (shtypet edhe në konsolë) |
| `stats.json` | të gjitha statistikat në JSON |
| `graph.gfa`, `overlaps.tsv` | me `--gfa` dhe `--overlaps` |

| Statistika e kërkuar | Në `report.txt` | Në `stats.json` |
|---|---|---|
| Reads të përdorura | Reads te lexuara / unike / dublikata / te permbajtura / ne graf / te perfshira | `reads.*` |
| Mbivendosje të gjetura | Mbivendosje te gjetura (fundore, permbajtje), Krahasime kandidate | `overlaps.found`, `overlaps.candidate_comparisons` |
| Cilësia mesatare e mbivendosjeve | Gjatesia / cilesia mesatare (identiteti), Mbivendosje ne layout | `overlaps.mean_identity`, `overlaps.mean_length` |
| Gjatësia e rindërtimit | Gjatesia totale / me e gjata / N50 | `assembly.total_length`, `assembly.n50` |
| Koha e ekzekutimit | koha e çdo faze dhe totali | `time.*` |
| Memoria | memoria maksimale (peak RSS), RSS pas çdo faze, madhësia e indeksit | `memory.*` |

Pjesë nga raporti i shembullit 100 kb:

```
-- Mbivendosjet --
Krahasime kandidate (DP):          529970 nga 399980000 cifte te mundshme (0.13%)
Mbivendosje te gjetura:            503849 (fundore 429699, permbajtje 74150)
Gjatesia / cilesia mesatare:       90.5 baza / identitet 98.07%
-- Rezultati --
Contigs:                           1 (te hedhur 0)
Gjatesia totale / me e gjata / N50: 99993 / 99993 / 99993
Koha totale:                       1.233 s
Memoria maksimale (peak RSS):      97.30 MB
```

Raporti i mutacioneve (`variants.tsv`):

```
#chrom     pos  type  ref  alt  length  depth  support  fraction  filter  contig    contig_pos
reference  175  SNP   A    G    1       15     15       1.000     PASS    contig_1  99834
```

`pos` është 1-based: për SNP dhe DEL baza e parë e prekur, për INS baza pas së cilës futet inserimi. `depth` = reads që mbulojnë vendin, `support` = reads që kanë alelin e rindërtimit, `fraction` = support / depth. Filtrat: `PASS` (fraction ≥ 0.7), `Mixed` (0.3–0.7, p.sh. heterozigot), `LowSupport` (< 0.3), `LowDepth` (mbulim < 3). `variants.vcf` është VCF 4.2: për indel-et përfshihet edhe baza para tyre (baza ankore), siç e kërkon formati.

## Algoritmi

### a. Indeksimi dhe gjenerimi i kandidatëve

1. Çdo k-mer kodohet me 2 bit për bazë dhe merret forma kanonike `min(k-mer, reverse-complement)`. Kështu një read dhe reverse-complement-i i tij kanë të njëjtët k-mer-a, dhe nga drejtimet e dy përputhjeve del orientimi relativ i reads.
2. **Minimizer-at (w, k)**: në çdo dritare me w k-mer-a të njëpasnjëshëm mbahet ai me hash-in më të vogël (hash i kthyeshëm si te minimap2). Dy reads që ndajnë një pjesë pa gabim me ≥ w + k − 1 baza ndajnë të paktën një minimizer. Me deque monoton kostoja është O(1) e amortizuar për k-mer dhe mbahen rreth 2/(w + 1) e k-mer-ave.
3. **Indeksi i invertuar**: çiftet (hash, read, pozicion, drejtim) renditen (256 kova sipas bitëve të lartë dhe renditje paralele brenda kovave) dhe ruhen si listë për çdo hash, me tabelë hash me adresim të hapur për kërkim O(1).
4. **K-mer-at e përsëritur** japin shumë kandidatë të rremë, prandaj minimizer-at me frekuencë mbi një prag anashkalohen. Pragu automatik është max(32, 10 × mediana e frekuencave), pra rritet me mbulimin: në eksperimentet doli 32 me mbulim 3x, 240–280 me 30x dhe 1% gabime, 680 me 80x (gabimet e ulin, sepse k-mer-at me gabime janë të rrallë).
5. **Kandidatët**: për read-in i kërkohet çdo minimizer i tij dhe merren vetëm reads j > i (çdo çift vetëm një herë). Çdo përputhje jep orientimin dhe zhvendosjen (diagonalen) e pritur. Përputhjet grupohen sipas (j, orientim) brenda një dritareje zhvendosjesh me gjerësi 8 + ⌈e · L / 2⌉; grupi më i madh bëhet kandidat nëse ka ≥ 2 minimizer-a. Për çdo çift kryhet kështu më së shumti një DP për orientim, vetëm rreth diagonales së duhur.

### b. Mbivendosja e përafërt

- **DP i mbivendosjes** (semi-global): fillimi falas në rreshtin ose kolonën e parë, fundi në rreshtin ose kolonën e fundit; +1 për përputhje, −1 për zëvendësim, inserim ose fshirje; zgjidhet rruga me pikë maksimale dhe pastaj me më pak gabime. Kjo është edit distance me skajet e lira, që gjen si mbivendosjet prefiks–sufiks, ashtu edhe përmbajtjet.
- **Brezi**: llogariten vetëm diagonalet [c − b, c + b] rreth zhvendosjes c të kandidatit, me b = gjysma e shpërndarjes së përputhjeve + 8 + ⌈e · L / 4⌉. Kostoja është O(L · b) në vend të O(L²): mesatarisht 2050 qeliza për krahasim kundrejt rreth 22900 për DP të plotë. Llogaritja ndalet herët kur gabimet minimale të një rreshti kalojnë kufirin.
- Mbivendosja pranohet nëse gjatësia ≥ `min_overlap` dhe gabimet ≤ ⌊e · gjatësia⌋. Klasifikohet si mbivendosje fundore (fundi i njërit read = fillimi i tjetrit), përmbajtje (njëri read rreshtohet i tëri) ose pothuajse përmbajtje (varje ≤ 3 baza).
- Për hartëzimin e reads dhe të contigs përdoren variante të të njëjtit DP me traceback (`alignScored`, `alignBanded`) dhe Gotoh me gap afin (`alignGlobalAffine`); skajet e rreshtimeve të gjata zgjaten me X-drop.

### c. Grafi i mbivendosjeve

- Para grafit hiqen dublikatat dhe reads e përmbajtura në reads të tjera: ato nuk shtojnë sekuencë të re, por përdoren përsëri në konsensus. Te 407881 reads mbetën 75331 reads në graf (nga 399978 unike).
- **Nyjet**: çdo read ka dy nyje, 2r (forward) dhe 2r + 1 (reverse-complement). Çdo mbivendosje fundore jep brinjën u → v dhe binjaken v̄ → ū (graf i dyanshëm, *bidirected*). **Pesha** e brinjës përbëhet nga gjatësia e mbivendosjes, gabimet dhe pikët; ruhet edhe zhvendosja për ndërtimin e sekuencës.
- **Thjeshtimi**:
  1. *reduktimi tranzitiv* (Myers 2005): nëse ekzistojnë u → v → w dhe u → w me zhvendosje të përputhshme, brinja u → w është e tepërt dhe hiqet;
  2. *flluskat*: u → {a, b} → w, ku a dhe b mbulojnë të njëjtin vend, por mbivendosja mes tyre nuk u gjet për shkak të gabimeve; hiqet read-i më i shkurtër;
  3. *brinjët e dobëta*: nga një nyje me ≥ 2 dalje hiqen brinjët më të shkurtra se 0.7 × më e gjata;
  4. *majat* (tips): degë pa vazhdim me ≤ 2 reads.
- Nyjet që mbeten me më shumë se një dalje numërohen si **degëzime** (shenjë e përsëritjeve) dhe raportohen.
- Një brinjë zë 28 bajt. Te 407881 reads grafi kishte 833292 brinjë, 150658 pas thjeshtimit, 47 MB memorie dhe u përpunua në 0.55 s.

### d. Rindërtimi

- **Unitig** (parazgjedhur): contigs janë rrugët maksimale pa degëzime. Në një degëzim (përsëritje) contig-u ndalet në vend që të hamendësojë vazhdimin, prandaj në eksperimentet me përsëritje nuk pati asnjë bashkim të gabuar.
- **Greedy** (`--layout greedy`): mbivendosjet renditen sipas pikëve dhe pranohen me radhë nëse skajet përkatëse të reads janë ende të lira dhe reads janë në komponentë të ndryshëm (union-find, pa cikle). Ky layout kalon edhe nëpër përsëritje: contigs dalin pak më të gjata, por në eksperimentet me përsëritje pati 1–2 bashkime të gabuara.
- Sekuenca e contig-ut: read-i i parë dhe pastaj, për çdo hap, pjesa e read-it të radhës pas mbivendosjes. Contigs me më pak se 2 reads hidhen. Kur jepet reference, `scaffold.fasta` i rendit contigs sipas saj.

### e. Korrigjimi i gabimeve dhe zbulimi i variacioneve

**Konsensusi** (2 raunde):

1. Çdo read (pa dublikatat) hartëzohet në contigs: minimizer-a → diagonale → DP në brez me traceback.
2. Për çdo bazë të contig-ut mblidhen peshat e A, C, G, T dhe të fshirjes (pileup). Pesha e një baze me cilësi Q është log10(3(1 − p)/p), me p = 10^(−Q/10): logaritmi i raportit të gjasave (likelihood ratio) që baza është e saktë kundrejt një gabimi. Q kufizohet në 1–40 dhe pesha minimale është 0.05. Pa cilësi pesha është 1.
3. Baza e re është aleli me peshën më të madhe (fshirja e heq bazën). Inserimet grupohen sipas vendit dhe bazave; peshat e inserimeve me të njëjtën gjatësi brenda ±2 bazave bashkohen (gabimet afër homopolimerëve i zhvendosin) dhe inserimi pranohet nëse ka mbi 50% të peshës së reads që e kalojnë vendin.
4. Pas raundit të fundit ruhen për çdo bazë thellësia, mbështetja dhe aleli i dytë. Vendet ku aleli i dytë ka ≥ 25% të reads (dhe ≥ 3 reads) shënohen si **vende të përziera**.

**Gabim sekuencimi apo mutacion?** Gabimet e sekuencimit janë të rastësishme dhe të pavarura në çdo read: me 1% gabime një bazë e caktuar është e gabuar mesatarisht në 0.3 nga 30 reads, ndërsa një mutacion i vërtetë gjendet në të gjitha reads e atij vendi. Prandaj konsensusi i heq gabimet dhe i ruan mutacionet. Pjesa e reads që e mbështet alelin (`fraction`) e dallon mutacionin homozigot (afër 1), SNP-në heterozigote (afër 0.5) dhe zhurmën (afër 0).

**Variantet** (kur jepet reference):

1. Contig → reference: minimizer-at e përbashkët janë anchor-a dhe me programim dinamik gjendet zinxhiri më i mirë, f(i) = max(k, max_j f(j) + min(Δq, Δt, k) − β(|Δq − Δt|)), me β(g) = 0.01·k·g + 0.5·log2 g (si te minimap2). Zbrazëtirat mes anchor-ave rreshtohen me Gotoh (zëvendësim 4, hapje gap 4, zgjatje 2 për bazë). Me kosto njësie një fshirje 4-bazëshe ka të njëjtën kosto si disa fshirje të vogla; me gap afin ajo paraqitet si një ngjarje e vetme. Skajet zgjaten me X-drop.
2. Çdo zëvendësim në rreshtim bëhet SNP, çdo bllok inserimesh INS dhe çdo bllok fshirjesh DEL; indel-et zhvendosen sa më majtas (paraqitja kanonike).
3. Mbështetja merret nga pileup-i final dhe vendos filtrin; vendet e përziera brenda rreshtimit raportohen si SNP `Mixed`.

## Vlerësimi dhe metrikat

`evaluate` e krahason rindërtimin me sekuencën origjinale (te simulimi `genome.fasta` = reference + mutacionet):

| Metrika | Si llogaritet |
|---|---|
| Saktësia e rindërtimit | 1 − ED / gjatësia e origjinalit; identiteti = përputhje / kolona të rreshtuara |
| Edit distance | i saktë me Landau–Vishkin, O((n + m) · D): contigs renditen e orientohen sipas vendit në origjinal, bashkohen dhe krahasohen me origjinalin; mbi 20000 jepet vlerësimi nga rreshtimi (≈) |
| Mutacionet e gjetura saktë | përputhje e saktë (pozicion, tip, REF, ALT pas normalizimit) me `variants_truth.tsv`; precision, recall, F1 |
| Reads të përfshira | read-i rreshtohet të paktën 50% në contigs finale |
| Pjesa e gjenomit, N50/NG50, misassemblies | bashkimi i intervaleve të rreshtuara; misassembly = kërcim > 1000 bp, ndryshim drejtimi ose sekuence brenda një contig-u |
| Koha, memoria, krahasimet kandidate | `stats.json` i `assemble` |

Krahasimi bëhet me origjinalin dhe jo me reference-n, sepse reference-a ndryshon nga origjinali pikërisht te mutacionet, që rindërtimi duhet t'i ruajë.

## Analiza e kompleksitetit

Shënimet: n reads, L gjatësia mesatare, N = n · L baza, G gjatësia e gjenomit, c = N / G mbulimi, M ≈ 2N / (w + 1) minimizer-a, b gjerësia e brezit, E numri i mbivendosjeve (≈ n · c), D edit distance, h = 64 paraardhës të provuar në zinxhir.

| Faza | Koha | Memoria |
|---|---|---|
| Leximi, dublikatat | O(N + n log n) | O(N) |
| Minimizer-at | O(N) | O(M) |
| Indeksi | O(M log M) | O(M) |
| Kandidatët | O(M · c) përputhje | O(c) për read |
| DP i mbivendosjeve | O(n · c · L · b) | O(b) për thread |
| Krahasimi naiv (për krahasim) | O(n² · L²) | O(L) |
| Grafi dhe reduktimi tranzitiv | O(E log E + Σ d(u) · d(v)) | O(E) |
| Unitig / greedy | O(n + E) / O(E log E) | O(n + E) |
| Konsensusi (për raund) | O(n · (c · L / w + L · b)) | O(G + N) |
| Variantet | O(G / w · h + Σ zbrazëtira · brez) | O(G) |
| Edit distance (Landau–Vishkin) | O((n + m) · D) | O(D) |

Me mbulim dhe gjatësi reads të fiksuara, c, L dhe b janë konstante, prandaj e gjithë rrjedha është afërsisht lineare në n (përveç renditjeve O(n log n)). Në eksperimente bëhen 25–27 krahasime DP për read në çdo madhësi dhe eksponenti i matur i kohës është 1.00 (për ≥ 5000 reads). Rasti më i keq mbetet kuadratik, p.sh. sekuenca me kompleksitet të ulët ku shumë reads ndajnë të njëjtët k-mer-a; filtri i k-mer-ave të përsëritur e kufizon numrin e kandidatëve në këto raste.

## Eksperimentet

`python3 experiments/run_experiments.py` (rreth 8 minuta me 16 thread-e; `--quick` rreth 2.5 minuta; në Windows `py` ose `python`) krijon të dhënat, ekzekuton `assemble` dhe `evaluate` dhe shkruan `experiments/results/`: CSV për çdo eksperiment, `results.md` me të gjitha tabelat dhe grafikë PNG. Të dhënat janë sintetike: gjenom i rastësishëm me mutacione (SNP 0.1%, indel 0.02%), reads 150 ± 30 bp, 30% e gabimeve janë inserime/fshirje, 50% e reads në reverse-complement, 2% dublikata, mbulim që ndryshon ±50% çdo 2 kb. Kohët janë matur në AMD EPYC 9354 (16 thread-e), GCC 8.5 me `-O3`.

### Shkallëzueshmëria (kërkesa 7, sfidat a dhe g)

| Reads | Gjenomi | Koha (s) | Mbivendosjet (s) | Peak RSS (MB) | Krahasime DP | % e çifteve | Contigs | Edit distance | F1 |
|---|---|---|---|---|---|---|---|---|---|
| 1021 | 5 kb | 0.08 | 0.05 | 10.1 | 25316 | 2.53 | 1 | 9 | 1.000 |
| 5105 | 25 kb | 0.33 | 0.22 | 29.4 | 133190 | 0.53 | 1 | 13 | 1.000 |
| 20408 | 100 kb | 1.33 | 0.89 | 103.5 | 545038 | 0.14 | 1 | 3 | 1.000 |
| 51002 | 250 kb | 3.26 | 2.16 | 247.8 | 1343349 | 0.054 | 1 | 2 | 1.000 |
| 102052 | 500 kb | 6.38 | 4.14 | 456.2 | 2697486 | 0.027 | 1 | 13 | 0.999 |
| 203962 | 1 Mb | 13.04 | 8.28 | 674.6 | 5389853 | 0.013 | 1 | 12 | 1.000 |
| 407881 | 2 Mb | 27.30 | 17.85 | 1139.4 | 10837069 | 0.0068 | 1 | 5 | 1.000 |

Koha dhe numri i krahasimeve rriten linearisht: eksponenti log-log, i llogaritur për ≥ 5000 reads, është 1.00 për të dyja (0.97 dhe 1.01 me të gjitha pikat); memoria rritet pak më ngadalë (0.84). Në çdo madhësi del 1 contig dhe të paktën 99.99% e reads përfshihen. Edit distance-i vjen kryesisht nga bazat e skajeve të gjenomit që nuk mbulohen nga reads (p.sh. 5 nga 1999993 baza), jo nga gabime brenda contig-ut. Faza më e kushtueshme është gjetja e mbivendosjeve (65% e kohës), pastaj konsensusi (28%).

![Shkallëzueshmëria](experiments/results/scalability.png)

### Indeksi kundrejt krahasimit naiv (sfida a)

| Reads | Krahasime DP (indeks / naive) | Qeliza DP (indeks / naive) | Koha e mbivendosjeve në s (indeks / naive) |
|---|---|---|---|
| 256 | 6395 / 62250 | 13.2 M / 1.39 G | 0.013 / 1.25 |
| 514 | 12848 / 249500 | 26.4 M / 5.58 G | 0.020 / 4.86 |
| 1023 | 27943 / 997002 | 58.4 M / 23.2 G | 0.045 / 21.7 |
| 2041 | 52222 / 3998000 | 107.2 M / 91.6 G | 0.090 / 82.2 |

Koha e metodës naive rritet me eksponent 2.03 (kuadratik), ajo me indeks linearisht. Me 2041 reads indeksi bën 76.6 herë më pak krahasime dhe 855 herë më pak qeliza DP, faza e mbivendosjeve është 912 herë më e shpejtë dhe contigs janë identikë në të katër madhësitë. Indeksi gjen 98.5% të mbivendosjeve që gjen metoda naive; ato që mungojnë janë të shkurtra (mediana 35 bp; vetëm 16 nga 37879 mbivendosje ≥ 60 bp).

### Gabimet e sekuencimit dhe zgjedhja e parametrave (sfidat b dhe d)

Gjenom 100 kb, 30x; "auto" = parametrat e zgjedhur nga cilësitë, "fiks" = k 15, w 5, prag 0.10.

| Gabimi | Parametrat | k / w / pragu | Contigs | Edit distance | F1 e mutacioneve |
|---|---|---|---|---|---|
| 0–2% | auto dhe fiks | 15 / 5 / 0.10–0.107 | 1 | 9–27 | 1.000 |
| 3% | auto | 13 / 5 / 0.141 | 3 | 360 | 1.000 |
| 3% | fiks | 15 / 5 / 0.100 | 47 | 7162 | 0.992 |
| 5% | auto | 11 / 2 / 0.205 | 1 | 13 | 0.992 |
| 5% | fiks | 15 / 5 / 0.100 | 650 | ≈103417 | 0.617 |
| 8% | auto | 11 / 2 / 0.290 | 16 | 2199 | 0.881 |
| 8% | fiks | 15 / 5 / 0.100 | 1677 | ≈351409 | 0.178 |
| 10% | auto | 11 / 2 / 0.300 | 168 | ≈26101 | 0.496 |
| 10% | fiks | 15 / 5 / 0.100 | 1680 | ≈355278 | 0.108 |

Me gabime deri në 5% rindërtimi mbetet pothuajse i plotë kur parametrat përshtaten me normën e gabimit. Me parametra fiks, k = 15 dhe pragu 0.10 humbasin shumë mbivendosje të vërteta dhe grafi copëtohet. 10% gabime janë kufiri i kësaj qasjeje me reads 150 bp: pragu arrin kufirin 0.30 dhe edhe k = 11 nuk mjafton.

- **Pragu i gabimit** (3% gabime, k 13, w 5): 0.04 → 1287 contigs, 0.06 → 686, 0.08 → 269, 0.10 → 43, 0.12–0.30 → 2 contigs (edit distance 103); koha rritet nga 1.27 s në 1.73 s. Për këto të dhëna (seed 600, gabimi i vlerësuar nga cilësitë 2.89%) pragu automatik do të ishte 0.142.
- **k dhe w** (3% gabime, prag 0.15): k ≤ 13 me w ≤ 5 jep 1 contig; k = 15, w = 5 jep 3; k = 19, w = 5 jep 41; k = 23, w = 10 jep 376, sepse k-mer-at e gjatë rrallë janë pa gabim. Një w më i madh e ul memorien e indeksit (k = 13: 44.1 MB me w = 1, 9.2 MB me w = 10), por me w = 10 edhe k = 13 jep 4 contigs.
- **Mbivendosja minimale** (12x, 1% gabime): 20 → 7 contigs, 30 → 8, 50 → 15, 75 → 43, 100 → 148, 125 → 407. Me mbulim të ulët një prag i lartë humbet mbivendosjet e nevojshme për të lidhur reads.

![Gabimet](experiments/results/errors.png)

### Rajonet e përsëritura (sfida e)

Gjenom 200 kb me 10 kopje të një sekuence:

| Përsëritjet | Unitig: contigs / gjenomi % / misassemblies | Greedy: contigs / gjenomi % / misassemblies |
|---|---|---|
| pa përsëritje | 2 / 100.00 / 0 | 2 / 100.00 / 0 |
| 10 × 300 bp | 12 / 99.91 / 0 | 10 / 99.91 / 2 |
| 10 × 1000 bp | 12 / 96.76 / 0 | 10 / 97.12 / 1 |
| 10 × 2000 bp | 12 / 92.31 / 0 | 11 / 93.16 / 1 |
| 10 × 2000 bp, divergjencë 1% | 12 / 92.33 / 0 | 10 / 93.26 / 1 |
| 10 × 2000 bp, divergjencë 5% | 94 / 98.31 / 0 | 18 / 97.89 / 0 |
| 10 × 5000 bp | 12 / 78.79 / 0 | 10 / 81.12 / 1 |

Kur një përsëritje është më e gjatë se reads, asnjë read nuk tregon se cila kopje vazhdon ku: grafi ka degëzime dhe disa rindërtime të mundshme. Unitig-u ndalet te degëzimet: me 10 kopje × 2000 bp del 11 contigs unikë (9.9–28.2 kb) dhe 1 contig me 1996 baza për përsëritjen e bashkuar, pa asnjë bashkim të gabuar. Greedy kalon nëpër përsëritje dhe bën 1–2 bashkime të gabuara kur kopjet janë identike ose ndryshojnë 1%. Kopjet e bashkuara shfaqen vetëm një herë, prandaj pjesa e gjenomit bie afërsisht me 9 × gjatësinë e përsëritjes.

Kur kopjet ndryshojnë 5% mes tyre, ndryshimi i tyre i ngjan gabimeve të reads:

| Të dhënat | Pragu 0.10 | Pragu 0.08 | Pragu 0.06 |
|---|---|---|---|
| përsëritje 10 × 2000 bp me divergjencë 5% | 94 contigs, F1 0.605 | 98 contigs, F1 0.701 | 55 contigs, F1 0.940 |
| pa përsëritje, 1% gabime | 1 contig, F1 1.000 | 1 contig, F1 1.000 | 7 contigs, F1 1.000 |
| pa përsëritje, 2% gabime | 1 contig, F1 1.000 | 22 contigs, F1 1.000 | 207 contigs, F1 0.963 |

Me prag 0.10 kopjet bashkohen sikur të ishin gabime dhe dalin shumë variante të rreme; me prag 0.06 kopjet ndahen, por i njëjti prag copëton të dhënat pa përsëritje me 2% gabime. Asnjë prag nuk i zgjidh të dyja rastet: dallimi i dy kopjeve që ndryshojnë 5% nga reads me 2–3% gabime kërkon informacion që reads 150 bp nuk e kanë (reads më të gjata ose paired-end). Programi e zgjedh pragun sipas normës së gabimit të reads.

### Mbulimi

| Mbulimi | Contigs | NG50 | Gjenomi % | Recall i mutacioneve | Reads të përfshira % |
|---|---|---|---|---|---|
| 3.1x | 145 | 629 | 87.10 | 0.585 | 97.65 |
| 5.1x | 77 | 2481 | 98.23 | 0.821 | 99.74 |
| 8.2x | 16 | 9048 | 99.92 | 0.974 | 100.00 |
| 10.2x | 14 | 16168 | 99.87 | 0.991 | 100.00 |
| 15.3x | 2 | 72399 | 99.99 | 1.000 | 100.00 |
| 20.4x – 81.7x | 1 | 99981–100004 | 99.98–100.00 | 1.000 | 100.00 |

Me mbulim të ulët disa vende nuk kanë reads ose kanë vetëm 1–2: mbivendosjet nuk mjaftojnë për t'i lidhur reads dhe konsensusi nuk mund t'i korrigjojë gabimet. Nga 15x rindërtimi është pothuajse i plotë.

![Mbulimi](experiments/results/coverage.png)

### Mutacionet heterozigote dhe cilësitë

- **SNP heterozigote** (aleli gjendet vetëm në gjysmën e reads): u gjetën 45 nga 46, 99 nga 100 dhe 184 nga 187, me precision ≥ 0.995; raportohen me filtrin `Mixed`.
- **Cilësitë Phred në konsensus** (`--no-qualities` çaktivizon vetëm peshat; zgjedhja automatike e parametrave mbetet): F1 0.991 me pesha / 0.996 pa pesha për 3% gabime, 0.955 / 0.963 për 5%, 0.885 / 0.869 për 8%. Nuk ka përmirësim të qartë, sepse me 30x shumica e bazave të sakta është e qartë edhe pa pesha. Në këto eksperimente përfitimi kryesor i cilësive është zgjedhja e parametrave (tabela e gabimeve).

### Paralelizimi (sfidat f dhe g)

Gjenom 250 kb, 51002 reads: 1 thread 35.8 s, 2 → 18.8 s, 4 → 9.6 s, 8 → 5.1 s, 16 → 2.96 s (12.1 herë më shpejt). Rezultati është identik për çdo numër thread-esh, sepse çdo read përpunohet në mënyrë të pavarur dhe rezultatet renditen para përdorimit.

## Sfidat

| Sfida | Zgjidhja | Dëshmia |
|---|---|---|
| a. Shmangia e kostos O(n²) | indeks minimizer-ash; vetëm çiftet me ≥ 2 minimizer-a të përbashkët në të njëjtën diagonale; DP vetëm në brez | 0.0068% e çifteve te 407881 reads; eksponenti 1.00 kundrejt 2.03 për metodën naive |
| b. Gabimet e sekuencimit kundrejt mutacioneve | konsensus nga të gjitha reads, pesha sipas cilësisë, mbështetja për çdo variant (PASS / Mixed / LowSupport / LowDepth) | F1 1.000 deri në 3% gabime, 0.992 në 5%; SNP heterozigote 99 nga 100 |
| c. Graf shumë i madh | heqja e dublikatave dhe e përmbajtjeve (81% e reads unike), reduktim tranzitiv, brinjë 28 bajt | 75331 reads në graf nga 407881; 150658 brinjë, 47 MB, 0.55 s |
| d. Zgjedhja e k dhe e pragjeve | zgjedhje automatike nga cilësitë; eksperimente me k, w, pragun dhe mbivendosjen minimale | 5% gabime: 1 contig me parametra automatikë kundrejt 650 me parametra fiks |
| e. Rajonet e përsëritura | unitig ndalet te degëzimet; filtër i k-mer-ave të përsëritur; degëzimet dhe vendet e përziera raportohen | 0 misassemblies me unitig në të gjitha konfigurimet; greedy 1–2 kur ka përsëritje identike ose me divergjencë 1% |
| f. Saktësia kundrejt kohës dhe memories | w (madhësia e indeksit), pragu (qeliza DP), raundet e konsensusit, thread-et | k 13: indeksi 44.1 → 9.2 MB nga w 1 → 10; pragu 0.12 → 0.30: 1.27 → 1.73 s |
| g. Nga mijëra në qindra mijëra reads | algoritme lineare, paralelizëm deterministik, përpunim i mbivendosjeve në copa | 1021 → 407881 reads: 0.08 → 27.3 s, memoria maksimale 1139 MB |

## Kufizimet

- Rezultatet janë me të dhëna sintetike. `human_data.txt` nuk ishte i disponueshëm gjatë eksperimenteve dhe nuk është koleksion reads, por sekuenca të veçanta.
- U provuan reads të shkurtra (150 bp) me deri në 10% gabime; 10% është kufiri i qasjes aktuale. Reads të gjata me 10–15% gabime (Nanopore, PacBio) nuk u provuan.
- Përsëritjet më të gjata se reads nuk zgjidhen (mungon informacioni paired-end ose reads të gjata): contigs ndalen te përsëritjet dhe kopjet bashkohen në një.
- Konsensusi jep një sekuencë të vetme (alelin e shumicës). SNP heterozigote raportohen si `Mixed`, por indel-et heterozigote nuk u simuluan.
- Variantet kërkojnë reference; variantet afër skajeve të contigs ose në zbrazëtira humbasin.
- Të gjitha reads dhe mbivendosjet mbahen në memorie (rreth 1.1 GB për 408 mijë reads); për gjenome shumë të mëdha (p.sh. gjenomi njerëzor, 3 Gb) do të duhej përpunim në disk.
- Edit distance-i i saktë llogaritet deri në 20000; mbi të jepet vlerësimi nga rreshtimi (≈).
- Ndërtimi u provua në Linux (GCC 8.5, Clang 22); projekti i Visual Studio u përditësua, por nuk u ndërtua në Windows.

## Testet

`dna_tests` (21 teste, rreth 42600 kontrolle, rreth 4 s) krahason çdo algoritëm me një version të thjeshtë ose me rezultatin e njohur:

- DP i mbivendosjes, Gotoh, Landau–Vishkin dhe rreshtimi global ndaj DP-së së plotë, në mijëra raste të rastësishme;
- minimizer-at ndaj reverse-complement-it, indeksi ndaj kërkimit linear, mbivendosjet me indeks ndaj metodës naive;
- reduktimi tranzitiv, unitig-u dhe greedy-ja në një gjenom të njohur;
- konsensusi (korrigjon 12 gabime të futura në një draft), normalizimi i varianteve dhe VCF;
- metrikat e vlerësimit (edit distance, misassembly), simulatori;
- rrjedha e plotë (1 contig, precision dhe recall ≥ 0.95), determinizmi me 1 dhe 8 thread-e dhe shembulli me 5 reads.

## Lidhja me temat e lëndës

- **Hashing**: kodim 2-bitësh, hash i kthyeshëm, tabelë hash me adresim të hapur, hash i sekuencave për dublikatat.
- **Renditja dhe kërkimi**: renditje me kova dhe paralele, kërkim binar (`lower_bound`) në listat e indeksit, kërkimi linear si pikënisje.
- **Programimi dinamik**: edit distance (klasik, në brez, me skaje të lira), Gotoh, zinxhirët e anchor-ave, Landau–Vishkin.
- **Grafet**: graf i dyanshëm, reduktim tranzitiv, rrugë maksimale pa degëzime, union-find.
- **Strategjitë greedy**: layout-i greedy dhe zgjedhja e kandidatëve.
- **Analiza e kompleksitetit**: O(·) për çdo fazë dhe eksponentët e matur (1.00 kundrejt 2.03).
- **Paralelizmi**: `parallelFor` me ndarje dinamike të punës dhe rezultate deterministe.

## Deklarata për përdorimin e AI

Ky version i projektit (kodi, testet, skripti i eksperimenteve dhe teksti i këtij README-je) u zhvillua me ndihmën e asistentit AI Kiro në dhjetor 2026, duke u nisur nga versioni i parë i projektit. Numrat në këtë dokument janë matur me programin dhe skripti i eksperimenteve i riprodhon.

## Referencat

- Li, H. (2016). Minimap and miniasm: fast mapping and de novo assembly for noisy long sequences. *Bioinformatics*, 32(14), 2103–2110.
- Li, H. (2018). Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics*, 34(18), 3094–3100.
- Roberts, M., Hayes, W., Hunt, B. R., Mount, S. M., Yorke, J. A. (2004). Reducing storage requirements for biological sequence comparison. *Bioinformatics*, 20(18), 3363–3369.
- Myers, E. W. (2005). The fragment assembly string graph. *Bioinformatics*, 21(suppl. 2), ii79–ii85.
- Landau, G. M., Vishkin, U. (1989). Fast parallel and serial approximate string matching. *Journal of Algorithms*, 10(2), 157–169.
- Ukkonen, E. (1985). Algorithms for approximate string matching. *Information and Control*, 64(1–3), 100–118.
- Needleman, S. B., Wunsch, C. D. (1970). A general method applicable to the search for similarities in the amino acid sequence of two proteins. *Journal of Molecular Biology*, 48(3), 443–453.
- Gotoh, O. (1982). An improved algorithm for matching biological sequences. *Journal of Molecular Biology*, 162(3), 705–708.
- Zhang, Z., Schwartz, S., Wagner, L., Miller, W. (2000). A greedy algorithm for aligning DNA sequences. *Journal of Computational Biology*, 7(1–2), 203–214.
- Tan, A., Abecasis, G. R., Kang, H. M. (2015). Unified representation of genetic variants. *Bioinformatics*, 31(13), 2202–2204.
- Blackman, D., Vigna, S. (2021). Scrambled linear pseudorandom number generators. *ACM Transactions on Mathematical Software*, 47(4).
- Human DNA Sequences (Kaggle): https://www.kaggle.com/datasets/sooryaprakash12/human-dna-sequences
