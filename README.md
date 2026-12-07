# Rindërtimi i ADN-së nga Reads me Zhurmë

## Përshkrimi

Ky projekt merr si input shumë reads të shkurtra ADN-je në formatin FASTA ose FASTQ dhe përpiqet t’i bashkojë në sekuenca më të gjata. Reads-at mund të jenë të parenditur, të kenë gabime ose të jenë lexuar nga drejtimi i kundërt.

Programi është shkruar në Python dhe përdor bibliotekat standarde të Python-it. Ai kërkon mbivendosjet mes reads-ave, krijon një graf, ndërton contigs dhe përdor konsensusin për t’i korrigjuar gabimet. Kur i jepet edhe një reference, raporton ndryshimet ndaj saj.

## Si punon

1. Lexon reads-at dhe largon dublikatat e sakta.
2. Përdor k-mer-a për të gjetur reads që mund të mbivendosen, pa krahasuar çdo çift të mundshëm.
3. Kontrollon kandidatët me përputhje të përafërt dhe programim dinamik për të toleruar zëvendësime, inserime dhe fshirje.
4. Krijon graf me brinjë të drejtuara për mbivendosjet. Metoda greedy i vlerëson brinjët sipas gjatësisë dhe gabimeve.
5. Bashkon reads-at në contigs dhe përdor votat e reads-ave për të korrigjuar bazat.
6. Me reference, raporton mutacione të mundshme si SNP, inserime dhe fshirje.

Ekzistojnë edhe dy mënyra alternative: `exact`, që përdor programim dinamik deri në 16 reads, dhe `debruijn`, që përdor graf De Bruijn dhe rrugën e Eulerit.

## Inputi

Inputi kryesor është një skedar me reads, për shembull:

- `data/sim/reads.fastq` — reads të krijuara nga simuluesi i projektit. Skedari i përdorur në provën e fundit kishte 203,986 reads.
- `data/kaggle/reads.fastq` — reads nga dataset-i i Kaggle. Skedari i përdorur më herët kishte 6,000 reads.

Për zbulimin e mutacioneve duhet dhënë edhe skedari i reference-s.

## Ekzekutimi në Windows

Nga folderi kryesor i projektit, komanda për simulimin është:

```powershell
py .\main.py .\data\sim\reads.fastq -r .\data\sim\reference.fasta --min-overlap 30 -o .\output\sim
```

Për inputin e Kaggle:

```powershell
py .\main.py .\data\kaggle\reads.fastq --min-overlap 30 -o .\output\kaggle
```

Parametrat kryesorë:

- `--min-overlap` cakton mbivendosjen minimale mes reads-ave.
- `-k` cakton gjatësinë e k-mer-it; nëse lihet bosh, programi e zgjedh automatikisht.
- `--error-rate` cakton gabimin maksimal të lejuar; nëse lihet bosh, vlerësohet automatikisht kur ka cilësi FASTQ.
- `-r` jep skedarin reference për zbulimin e mutacioneve.
- `-o` cakton folderin ku ruhen rezultatet.
- `--method` zgjedh `greedy`, `exact` ose `debruijn`.

## Rezultatet

Programi i ruan rezultatet në folderin e zgjedhur me `-o`:

- `contigs.fasta` — sekuencat e rindërtuara.
- `report.txt` — statistikat e ekzekutimit.
- `mixed_sites.tsv` — pozicione ku shfaqen disa alele.
- `mutations.tsv` — mutacionet ndaj reference-s, kur jepet `-r`.

Në ekzekutimin e fundit me 203,986 reads, programi përfundoi për rreth 16 minuta. Raporti tregoi 15 contigs, 100% të reads-ave të përfshira, mbulim reference prej 999,970 nga 1,000,000 baza dhe 1,227 mutacione të raportuara, prej të cilave 1,180 me filtrin `PASS`. Kjo tregon mbulim të lartë, por rindërtimi mbeti i ndarë në disa contigs.

Për ta krahasuar rindërtimin me gjenomin e njohur, përdoret veçmas programi i vlerësimit:

```powershell
py .\evaluate.py .\data\sim\genome.fasta .\output\sim\contigs.fasta .\data\sim\variants_truth.tsv .\output\sim\mutations.tsv
```

Ky vlerësim llogarit metrika si edit distance, identiteti i sekuencës dhe saktësia e zbulimit të mutacioneve.

## Shkallëzueshmëria

Skedari `experiments.py` përmban eksperimente me madhësi të ndryshme të gjenomit. Për ta ekzekutuar pjesën e shkallëzueshmërisë:

```powershell
py .\experiments.py --scalability-only
```

Ky eksperiment krijon reads të simuluara dhe mund të zgjasë shumë, sidomos për madhësitë më të mëdha. Rezultatet duhet të gjenerohen përsëri pas ndryshimeve të fundit në kod, para se të përdoren si rezultate përfundimtare.

## Kufizimet

Rajonet e përsëritura që janë më të gjata se reads-at mund të jenë të paqarta dhe të prodhojnë disa contigs. Rezultatet varen nga mbulimi, gabimet dhe parametrat e inputit. Mutacionet ndaj një reference nuk mund të raportohen pa dhënë skedarin reference.
