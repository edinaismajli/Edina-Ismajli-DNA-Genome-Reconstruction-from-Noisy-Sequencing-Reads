# Rindërtimi i ADN-së nga Reads me Zhurmë

## Përshkrimi

Ky projekt rindërton sekuenca të ADN-së nga reads të shkurtra dhe të parenditura. Reads-at mund të kenë gabime ose të jenë lexuar në orientim të kundërt. Programi është shkruar në Python dhe mund të lexojë skedarë FASTA ose FASTQ.

## Si punon

1. Lexon reads-at dhe heq dublikatat e sakta.
2. Përdor indeksimin me k-mer për të gjetur reads që mund të mbivendosen, pa krahasuar çdo çift.
3. Verifikon kandidatët me përputhje të përafërt për të toleruar gabime, inserime dhe fshirje.
4. Ndërton graf të mbivendosjeve dhe përdor metodën greedy për të zgjedhur lidhjet.
5. Bashkon reads-at në contigs dhe përdor konsensusin për t’i korrigjuar bazat.
6. Kur jepet një reference, krahason montimin me të dhe raporton variante të mundshme.

Programi ka edhe metodat `exact` dhe `debruijn`. Metoda `exact` kufizohet në 16 reads; për montime më të mëdha përdoret `greedy`.

## Të dhënat

Prova kryesore përdor reads-at e krijuara nga simuluesi i projektit:

- `data/sim/reads.fastq` — 203,986 reads, gjithsej 30,583,770 baza.
- `data/sim/reference.fasta` — sekuenca reference për krahasim dhe zbulim variantesh.
- `data/sim/genome.fasta` dhe `data/sim/variants_truth.tsv` — përdoren për vlerësimin e saktësisë.

`data/kaggle/reads.fastq` ka 6,000 reads dhe shërben si provë e shpejtë. Ky input dha 729 contigs dhe përfshiu 27.3% të reads-ave, prandaj nuk përdoret si rezultat kryesor i rindërtimit të gjenomit.

## Ekzekutimi në Windows

Hape PowerShell në folderin kryesor të projektit dhe ekzekuto:

```powershell
py .\main.py .\data\sim\reads.fastq -r .\data\sim\reference.fasta --min-overlap 30 -o .\output\sim
```

Prova kryesore me 203,986 reads zgjati rreth 16 minuta në kompjuterin ku u ekzekutua. Koha ndryshon sipas kompjuterit.

Prova e shpejtë me Kaggle mund të niset kështu:

```powershell
py .\main.py .\data\kaggle\reads.fastq --min-overlap 30 -o .\output\kaggle
```

Parametrat kryesorë:

- `--min-overlap` cakton gjatësinë minimale të mbivendosjes.
- `-k` cakton madhësinë e k-mer-it; nëse lihet bosh, zgjidhet automatikisht.
- `--error-rate` cakton normën maksimale të gabimit; nëse lihet bosh, vlerësohet automatikisht kur FASTQ ka cilësi.
- `-r` jep skedarin reference.
- `-o` cakton folderin e rezultateve.
- `--method` zgjedh `greedy`, `exact` ose `debruijn`.

## Rezultatet e verifikuara

Montimi i simulimit u krahasua me gjenomin origjinal me `evaluate.py`:

| Matja | Rezultati |
|---|---:|
| Reads hyrëse | 203,986 |
| Contigs | 15 |
| Gjatësia totale e montimit | 1,003,391 baza |
| Gjenomi i mbuluar | 100.00% |
| Identiteti i sekuencës | 99.9951% |
| Edit distance | 3,507 |
| Saktësia sipas edit distance | 99.6493% |
| Bashkime të gabuara të gjetura | 0 |
| F1 për zbulimin e varianteve | 0.997 |
| Koha e ekzekutimit | 966.90 sekonda (rreth 16 minuta) |

Montimi mbulon gjenomin, por rezulton në 15 contigs dhe jo në një sekuencë të vetme. Për zbulimin e varianteve, vlerësimi gjeti 1,180 variante të sakta; precision ishte 0.994 dhe recall 0.999.

Për ta përsëritur vlerësimin:

```powershell
py .\evaluate.py .\data\sim\genome.fasta .\output\sim\contigs.fasta .\data\sim\variants_truth.tsv .\output\sim\mutations.tsv
```

Programi ruan `contigs.fasta`, `report.txt` dhe `mixed_sites.tsv` në folderin e dhënë me `-o`. Kur përdoret reference, ruan edhe `mutations.tsv`.

## Shkallëzueshmëria

Skripti Python `experiments.py` mund të krijojë prova me madhësi të ndryshme të të dhënave:

```powershell
py .\experiments.py --scalability-only
```

Provat më të mëdha mund të zgjasin. Skedarët e vjetër te `experiments/results` janë krijuar nga versioni C++ dhe nuk paraqiten këtu si matje të versionit Python.

## Kufizimet

Rajonet e përsëritura mund të krijojnë paqartësi dhe të ndajnë montimin në disa contigs. Saktësia varet nga mbulimi, cilësia e reads-ave dhe parametrat. Variantet mund të krahasohen vetëm kur jepet një reference.
