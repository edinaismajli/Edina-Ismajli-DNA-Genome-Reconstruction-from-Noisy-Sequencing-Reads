#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Eksperimentet e projektit (kërkesa 7 dhe metrikat e detyrës).

Çdo eksperiment: simulate -> assemble (me reference) -> evaluate. Metrikat merren nga
stats.json (koha, memoria, krahasimet kandidate, mbivendosjet, ...) dhe nga vlerësimi
(edit distance, saktësia, pjesa e gjenomit, misassemblies, variantet).

Përdorimi:
    python3 experiments/run_experiments.py                # të gjitha eksperimentet
    python3 experiments/run_experiments.py --quick        # version i shkurtër (~1-2 min)
    python3 experiments/run_experiments.py --only scalability,naive
    python3 experiments/run_experiments.py --kaggle data/kaggle/human_data.txt

Rezultatet: experiments/results/*.csv, results.md dhe grafikë PNG (nëse ka matplotlib).
Kërkon vetëm bibliotekën standarde të Python 3.6+.
"""

import argparse
import csv
import hashlib
import io
import json
import math
import os
import platform
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

ALL_EXPERIMENTS = [
    "scalability", "naive", "kw", "minoverlap", "errors", "threshold", "divergence", "repeats",
    "coverage", "qualities", "heterozygous", "threads", "kaggle",
]


# ----------------------------------------------------------------------------- ndihmës

def find_binary(explicit):
    if explicit:
        return explicit
    candidates = [
        os.path.join(ROOT, "build", "dna_assembler"),
        os.path.join(ROOT, "build", "dna_assembler.exe"),
        os.path.join(ROOT, "build", "Release", "dna_assembler.exe"),
        os.path.join(ROOT, "x64", "Release", "dna_assembler.exe"),
        os.path.join(ROOT, "out", "build", "x64-Release", "dna_assembler.exe"),
    ]
    for path in candidates:
        if os.path.isfile(path):
            return path
    sys.exit("Nuk u gjet dna_assembler. Ndertoje me: cmake -S . -B build && cmake --build build --config Release")


def run(command):
    process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    out, err = process.communicate()
    if process.returncode != 0:
        raise RuntimeError("Komanda deshtoi (%d): %s\n%s\n%s" % (process.returncode, " ".join(command), out, err))
    return out


def flatten(data, prefix=""):
    flat = {}
    for key, value in data.items():
        name = prefix + key
        if isinstance(value, dict):
            flat.update(flatten(value, name + "."))
        elif isinstance(value, list):
            continue
        else:
            flat[name] = value
    return flat


def option_list(options):
    args = []
    for key, value in options.items():
        if value is True:
            args.append("--" + key)
        elif value is False or value is None:
            continue
        else:
            args.extend(["--" + key, str(value)])
    return args


def md5_of(path):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


class Runner(object):
    def __init__(self, binary, work, threads, keep):
        self.binary = binary
        self.work = work
        self.threads = threads
        self.keep = keep
        self.simulations = {}
        self.counter = 0
        if not os.path.isdir(work):
            os.makedirs(work)

    def simulate(self, sim):
        key = json.dumps(sim, sort_keys=True)
        if key in self.simulations:
            return self.simulations[key]
        directory = os.path.join(self.work, "sim_%s" % hashlib.md5(key.encode("utf-8")).hexdigest()[:10])
        if not os.path.isfile(os.path.join(directory, "simulation.json")):
            run([self.binary, "simulate", "-o", directory] + option_list(sim))
        with io.open(os.path.join(directory, "simulation.json"), encoding="utf-8") as handle:
            info = json.load(handle)
        reads = os.path.join(directory, "reads.fasta" if sim.get("no-qualities") else "reads.fastq")
        entry = {"dir": directory, "info": info, "reads": reads}
        self.simulations[key] = entry
        return entry

    def measure(self, experiment, label, sim, assemble_args, extra=None):
        dataset = self.simulate(sim)
        self.counter += 1
        out = os.path.join(self.work, "run_%04d" % self.counter)
        args = [self.binary, "assemble", "-i", dataset["reads"], "-r", os.path.join(dataset["dir"], "reference.fasta"),
                "-o", out, "--quiet"]
        if "--threads" not in assemble_args and self.threads:
            args += ["--threads", str(self.threads)]
        started = time.time()
        run(args + list(assemble_args))
        wall = time.time() - started
        with io.open(os.path.join(out, "stats.json"), encoding="utf-8") as handle:
            stats = flatten(json.load(handle))
        evaluation_json = os.path.join(out, "evaluation.json")
        run([self.binary, "evaluate", "--truth", os.path.join(dataset["dir"], "genome.fasta"),
             "--assembly", os.path.join(out, "contigs.fasta"),
             "--reference", os.path.join(dataset["dir"], "reference.fasta"),
             "--truth-variants", os.path.join(dataset["dir"], "variants_truth.tsv"),
             "--variants", os.path.join(out, "variants.tsv"), "--json", evaluation_json])
        with io.open(evaluation_json, encoding="utf-8") as handle:
            evaluation = flatten(json.load(handle), "eval.")
        row = {"experiment": experiment, "label": label, "wall_seconds": round(wall, 3),
               "contigs_md5": md5_of(os.path.join(out, "contigs.fasta"))}
        row.update(flatten(dataset["info"], "sim."))
        row.update(stats)
        row.update(evaluation)
        if extra:
            row.update(extra)
        if not self.keep:
            shutil.rmtree(out, ignore_errors=True)
        print("  %-14s %-34s %7.2f s  contigs=%-4s ED=%-7s F1=%.3f" % (
            experiment, label, row.get("time.total_seconds", wall), row.get("assembly.contigs"),
            row.get("eval.edit_distance"), row.get("eval.variants.f1", 0.0)))
        sys.stdout.flush()
        return row


# ----------------------------------------------------------------------- eksperimentet

def base_sim(length, error=0.01, seed=1, **more):
    sim = {"genome-length": length, "coverage": 30, "error-rate": error, "seed": seed}
    for key, value in more.items():
        sim[key.replace("_", "-")] = value
    return sim


def exp_scalability(runner, quick):
    # 30x me reads 150 bp: reads ~ gjatësia / 5 -> nga 1 mijë deri në 400 mijë reads.
    sizes = [5000, 25000, 100000, 250000] if quick else [5000, 25000, 100000, 250000, 500000, 1000000, 2000000]
    rows = []
    for index, size in enumerate(sizes):
        rows.append(runner.measure("scalability", "%d bp" % size, base_sim(size, seed=100 + index), []))
    return rows


def exp_naive(runner, quick):
    sizes = [1250, 2500, 5000] if quick else [1250, 2500, 5000, 10000]
    rows = []
    for index, size in enumerate(sizes):
        sim = base_sim(size, seed=200 + index)
        rows.append(runner.measure("naive", "%d bp indeks" % size, sim, [], {"method": "indeks"}))
        rows.append(runner.measure("naive", "%d bp naive" % size, sim, ["--naive"], {"method": "naive"}))
    return rows


def exp_kw(runner, quick):
    sim = base_sim(100000, error=0.03, seed=300)
    ks = [11, 13, 15, 19] if quick else [11, 13, 15, 17, 19, 23]
    ws = [1, 5] if quick else [1, 3, 5, 10]
    rows = []
    for k in ks:
        for w in ws:
            rows.append(runner.measure("kw", "k=%d w=%d" % (k, w), sim, ["-k", str(k), "-w", str(w), "--error-rate", "0.15"]))
    return rows


def exp_minoverlap(runner, quick):
    sim = base_sim(100000, error=0.01, seed=400)
    sim["coverage"] = 12
    values = [20, 50, 100] if quick else [20, 30, 50, 75, 100, 125]
    return [runner.measure("minoverlap", "min_overlap=%d" % v, sim, ["--min-overlap", str(v)]) for v in values]


def exp_errors(runner, quick):
    rates = [0.0, 0.01, 0.03, 0.05] if quick else [0.0, 0.005, 0.01, 0.02, 0.03, 0.05, 0.08, 0.10]
    rows = []
    for index, rate in enumerate(rates):
        sim = base_sim(100000, error=rate, seed=500 + index)
        rows.append(runner.measure("errors", "e=%.3f auto" % rate, sim, [], {"mode": "auto"}))
        rows.append(runner.measure("errors", "e=%.3f fiks" % rate, sim,
                                   ["-k", "15", "-w", "5", "--error-rate", "0.10", "--no-auto"], {"mode": "fiks"}))
    return rows


def exp_threshold(runner, quick):
    sim = base_sim(100000, error=0.03, seed=600)
    values = [0.06, 0.10, 0.15, 0.25] if quick else [0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.20, 0.25, 0.30]
    return [runner.measure("threshold", "error_rate=%.2f" % v, sim, ["-k", "13", "-w", "5", "--error-rate", str(v)])
            for v in values]


def exp_divergence(runner, quick):
    # Kopjet e një përsëritjeje që ndryshojnë 5% duken si mbivendosje me gabime: pragu i
    # gabimit vendos nëse ato ndahen (mutacion/variant) apo bashkohen (zhurmë).
    datasets = [
        ("perseritje 10x2000 div 0.05", base_sim(200000, seed=705, repeats=10, repeat_length=2000, repeat_divergence=0.05)),
        ("pa perseritje, gabim 1%", base_sim(100000, error=0.01, seed=502)),
        ("pa perseritje, gabim 2%", base_sim(100000, error=0.02, seed=503)),
    ]
    thresholds = [0.10, 0.06] if quick else [0.10, 0.08, 0.06]
    rows = []
    for label, sim in datasets:
        for value in thresholds:
            rows.append(runner.measure("divergence", "%s, prag %.2f" % (label, value), sim, ["--error-rate", str(value)],
                                       {"dataset": label}))
    return rows


def exp_repeats(runner, quick):
    configs = [(0, 0, 0.0), (10, 1000, 0.0), (10, 2000, 0.01)] if quick else [
        (0, 0, 0.0), (10, 300, 0.0), (10, 1000, 0.0), (10, 2000, 0.0), (10, 2000, 0.01), (10, 2000, 0.05),
        (10, 5000, 0.0)]
    rows = []
    for index, (count, length, divergence) in enumerate(configs):
        sim = base_sim(200000, seed=700 + index, repeats=count, repeat_length=max(length, 1),
                       repeat_divergence=divergence)
        label = "pa perseritje" if count == 0 else "%dx%d bp div %.2f" % (count, length, divergence)
        extra = {"repeat_count": count, "repeat_length": length, "repeat_divergence": divergence}
        for layout in ["unitig", "greedy"]:
            values = dict(extra)
            values["layout_mode"] = layout
            rows.append(runner.measure("repeats", "%s %s" % (label, layout), sim, ["--layout", layout], values))
    return rows


def exp_coverage(runner, quick):
    values = [5, 10, 20, 40] if quick else [3, 5, 8, 10, 15, 20, 30, 50, 80]
    rows = []
    for index, value in enumerate(values):
        sim = base_sim(100000, seed=800 + index)
        sim["coverage"] = value
        rows.append(runner.measure("coverage", "%dx" % value, sim, []))
    return rows


def exp_qualities(runner, quick):
    rates = [0.05] if quick else [0.03, 0.05, 0.08]
    rows = []
    for index, rate in enumerate(rates):
        sim = base_sim(100000, error=rate, seed=900 + index)
        rows.append(runner.measure("qualities", "e=%.2f me cilesi" % rate, sim, [], {"consensus_qualities": "po"}))
        rows.append(runner.measure("qualities", "e=%.2f pa cilesi" % rate, sim, ["--no-qualities"],
                                   {"consensus_qualities": "jo"}))
    return rows


def exp_heterozygous(runner, quick):
    values = [0.0, 0.5] if quick else [0.0, 0.25, 0.5, 1.0]
    rows = []
    for index, value in enumerate(values):
        sim = base_sim(100000, seed=1000 + index, snp_rate=0.002, het_fraction=value)
        rows.append(runner.measure("heterozygous", "het=%.2f" % value, sim, [], {"het_fraction": value}))
    return rows


def exp_threads(runner, quick):
    sim = base_sim(100000 if quick else 250000, seed=1100)
    cpus = os.cpu_count() or 1
    counts = [t for t in [1, 2, 4, 8, 16, 32] if t <= cpus]
    rows = [runner.measure("threads", "threads=%d" % t, sim, ["--threads", str(t)], {"threads_used": t}) for t in counts]
    base = rows[0]["time.total_seconds"]
    for row in rows:
        row["speedup"] = round(base / row["time.total_seconds"], 2) if row["time.total_seconds"] > 0 else 0
        row["same_output"] = "po" if row["contigs_md5"] == rows[0]["contigs_md5"] else "jo"
    return rows


def exp_kaggle(runner, quick, path, select_all):
    if not path or not os.path.isfile(path):
        print("  kaggle: skedari nuk u gjet (%s), eksperimenti u kalua" % path)
        return []
    rows = []
    sim = base_sim(0, seed=1200, reference=os.path.abspath(path), ref_select="longest")
    rows.append(runner.measure("kaggle", "human_data.txt (me e gjata)", sim, [], {"kaggle_select": "longest"}))
    if select_all:
        sim = base_sim(0, seed=1201, reference=os.path.abspath(path), ref_select="all")
        sim["coverage"] = 15
        rows.append(runner.measure("kaggle", "human_data.txt (te gjitha)", sim, [], {"kaggle_select": "all"}))
    return rows


# ------------------------------------------------------------------------ raportimi

def mb(value):
    return "%.1f" % (float(value) / (1024.0 * 1024.0))


def pct(value):
    return "%.2f" % (100.0 * float(value))


def ed(row):
    # Edit distance i saktë; nëse kalon kufirin e llogaritjes së saktë, vlerësimi nga rreshtimi.
    value = row["eval.edit_distance"]
    if value is None or value < 0:
        return u"≈%s" % row["eval.edit_distance_estimate"]
    return value


def fmt(value, digits=3):
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        value = float(value)
        if value != value:
            return "-"
        return ("%." + str(digits) + "f") % value
    return str(value)


COLUMNS = {
    "scalability": [
        ("Reads", lambda r: r["reads.input"]),
        ("Gjenomi (bp)", lambda r: r["sim.genome_length"]),
        ("Krahasime DP", lambda r: r["overlaps.candidate_comparisons"]),
        ("Te gjitha ciftet", lambda r: r["overlaps.all_pairs"]),
        ("% e cifteve", lambda r: "%.4f" % (100.0 * r["overlaps.candidate_comparisons"] / max(1, r["overlaps.all_pairs"]))),
        ("Mbivendosje", lambda r: r["overlaps.found"]),
        ("Koha (s)", lambda r: fmt(r["time.total_seconds"], 2)),
        ("Mbivendosjet (s)", lambda r: fmt(r["time.indeksim_mbivendosje_seconds"], 2)),
        ("Konsensusi (s)", lambda r: fmt(r["time.konsensus_seconds"], 2)),
        ("Peak RSS (MB)", lambda r: mb(r["memory.peak_rss_bytes"])),
        ("Contigs", lambda r: r["assembly.contigs"]),
        ("NG50", lambda r: r["eval.ng50"]),
        ("Gjenomi i mbuluar %", lambda r: pct(r["eval.genome_fraction"])),
        ("Edit distance", ed),
        ("Saktesia %", lambda r: "%.4f" % (100.0 * r["eval.accuracy"])),
        ("F1 variante", lambda r: fmt(r["eval.variants.f1"])),
        ("Reads te perfshira %", lambda r: pct(r["reads.incorporated_fraction"])),
    ],
    "naive": [
        ("Reads", lambda r: r["reads.input"]),
        ("Metoda", lambda r: r["method"]),
        ("Krahasime DP", lambda r: r["overlaps.candidate_comparisons"]),
        ("Qeliza DP", lambda r: r["overlaps.dp_cells"]),
        ("Mbivendosje", lambda r: r["overlaps.found"]),
        ("Koha e mbivendosjeve (s)", lambda r: fmt(r["overlaps.overlap_seconds"] + r["overlaps.index_seconds"], 3)),
        ("Koha totale (s)", lambda r: fmt(r["time.total_seconds"], 3)),
        ("Peak RSS (MB)", lambda r: mb(r["memory.peak_rss_bytes"])),
        ("Contigs", lambda r: r["assembly.contigs"]),
        ("Edit distance", ed),
    ],
    "kw": [
        ("k", lambda r: r["parameters.k"]),
        ("w", lambda r: r["parameters.w"]),
        ("Minimizer", lambda r: r["overlaps.index_minimizers"]),
        ("Indeksi (MB)", lambda r: mb(r["overlaps.index_memory_bytes"])),
        ("Krahasime DP", lambda r: r["overlaps.candidate_comparisons"]),
        ("Mbivendosje", lambda r: r["overlaps.found"]),
        ("Koha (s)", lambda r: fmt(r["time.total_seconds"], 2)),
        ("Contigs", lambda r: r["assembly.contigs"]),
        ("NG50", lambda r: r["eval.ng50"]),
        ("Edit distance", ed),
        ("F1", lambda r: fmt(r["eval.variants.f1"])),
    ],
    "minoverlap": [
        ("min_overlap", lambda r: r["parameters.min_overlap"]),
        ("Mbivendosje", lambda r: r["overlaps.found"]),
        ("Contigs", lambda r: r["assembly.contigs"]),
        ("NG50", lambda r: r["eval.ng50"]),
        ("Gjenomi i mbuluar %", lambda r: pct(r["eval.genome_fraction"])),
        ("Edit distance", ed),
        ("F1", lambda r: fmt(r["eval.variants.f1"])),
    ],
    "errors": [
        ("Gabimi i sekuencimit %", lambda r: "%.1f" % (100.0 * r["sim.error_rate"])),
        ("Parametrat", lambda r: r["mode"]),
        ("k", lambda r: r["parameters.k"]),
        ("w", lambda r: r["parameters.w"]),
        ("Pragu", lambda r: fmt(r["parameters.error_rate"], 3)),
        ("Contigs", lambda r: r["assembly.contigs"]),
        ("NG50", lambda r: r["eval.ng50"]),
        ("Identiteti %", lambda r: "%.4f" % (100.0 * r["eval.identity"])),
        ("Edit distance", ed),
        ("Korrigjime", lambda r: r["assembly.corrections"]),
        ("Precision", lambda r: fmt(r["eval.variants.precision"])),
        ("Recall", lambda r: fmt(r["eval.variants.recall"])),
        ("F1", lambda r: fmt(r["eval.variants.f1"])),
        ("Koha (s)", lambda r: fmt(r["time.total_seconds"], 2)),
    ],
    "threshold": [
        ("error_rate", lambda r: fmt(r["parameters.error_rate"], 2)),
        ("Mbivendosje", lambda r: r["overlaps.found"]),
        ("Identiteti mesatar %", lambda r: pct(r["overlaps.mean_identity"])),
        ("Nyje me degezim", lambda r: r["graph.branch_nodes"]),
        ("Contigs", lambda r: r["assembly.contigs"]),
        ("NG50", lambda r: r["eval.ng50"]),
        ("Edit distance", ed),
        ("Koha (s)", lambda r: fmt(r["time.total_seconds"], 2)),
    ],
    "divergence": [
        ("Te dhenat", lambda r: r["dataset"]),
        ("error_rate", lambda r: fmt(r["parameters.error_rate"], 2)),
        ("Nyje me degezim", lambda r: r["graph.branch_nodes"]),
        ("Contigs", lambda r: r["assembly.contigs"]),
        ("NG50", lambda r: r["eval.ng50"]),
        ("Gjenomi i mbuluar %", lambda r: pct(r["eval.genome_fraction"])),
        ("Misassemblies", lambda r: r["eval.misassemblies"]),
        ("Precision", lambda r: fmt(r["eval.variants.precision"])),
        ("Recall", lambda r: fmt(r["eval.variants.recall"])),
        ("F1", lambda r: fmt(r["eval.variants.f1"])),
    ],
    "repeats": [
        ("Perseritjet", lambda r: "-" if r["repeat_count"] == 0 else "%dx%d" % (r["repeat_count"], r["repeat_length"])),
        ("Divergjenca", lambda r: fmt(r["repeat_divergence"], 2)),
        ("Layout", lambda r: r["layout_mode"]),
        ("Nyje me degezim", lambda r: r["graph.branch_nodes"]),
        ("Contigs", lambda r: r["assembly.contigs"]),
        ("NG50", lambda r: r["eval.ng50"]),
        ("Gjenomi i mbuluar %", lambda r: pct(r["eval.genome_fraction"])),
        ("Misassemblies", lambda r: r["eval.misassemblies"]),
        ("Identiteti %", lambda r: "%.4f" % (100.0 * r["eval.identity"])),
        ("F1", lambda r: fmt(r["eval.variants.f1"])),
    ],
    "coverage": [
        ("Mbulimi", lambda r: "%.1fx" % r["sim.coverage"]),
        ("Reads", lambda r: r["reads.input"]),
        ("Contigs", lambda r: r["assembly.contigs"]),
        ("NG50", lambda r: r["eval.ng50"]),
        ("Gjenomi i mbuluar %", lambda r: pct(r["eval.genome_fraction"])),
        ("Edit distance", ed),
        ("Recall", lambda r: fmt(r["eval.variants.recall"])),
        ("F1", lambda r: fmt(r["eval.variants.f1"])),
        ("Reads te perfshira %", lambda r: pct(r["reads.incorporated_fraction"])),
    ],
    "qualities": [
        ("Gabimi %", lambda r: "%.0f" % (100.0 * r["sim.error_rate"])),
        ("Cilesite ne konsensus", lambda r: r["consensus_qualities"]),
        ("Identiteti %", lambda r: "%.4f" % (100.0 * r["eval.identity"])),
        ("Edit distance", ed),
        ("Precision", lambda r: fmt(r["eval.variants.precision"])),
        ("Recall", lambda r: fmt(r["eval.variants.recall"])),
        ("F1", lambda r: fmt(r["eval.variants.f1"])),
    ],
    "heterozygous": [
        ("Pjesa heterozigote", lambda r: fmt(r["het_fraction"], 2)),
        ("SNP heterozigote", lambda r: r["eval.variants.truth_het"]),
        ("Te gjetura", lambda r: r["eval.variants.tp_het"]),
        ("Vende te perziera", lambda r: r["assembly.mixed_sites"]),
        ("Precision", lambda r: fmt(r["eval.variants.precision"])),
        ("Recall", lambda r: fmt(r["eval.variants.recall"])),
        ("F1", lambda r: fmt(r["eval.variants.f1"])),
        ("Edit distance", ed),
    ],
    "threads": [
        ("Thread-e", lambda r: r["threads_used"]),
        ("Koha (s)", lambda r: fmt(r["time.total_seconds"], 2)),
        ("Pershpejtimi", lambda r: fmt(r["speedup"], 2)),
        ("Peak RSS (MB)", lambda r: mb(r["memory.peak_rss_bytes"])),
        ("I njejti rezultat", lambda r: r["same_output"]),
    ],
    "kaggle": [
        ("Burimi", lambda r: r["label"]),
        ("Gjenomi (bp)", lambda r: r["sim.genome_length"]),
        ("Reads", lambda r: r["reads.input"]),
        ("Contigs", lambda r: r["assembly.contigs"]),
        ("NG50", lambda r: r["eval.ng50"]),
        ("Gjenomi i mbuluar %", lambda r: pct(r["eval.genome_fraction"])),
        ("Edit distance", ed),
        ("F1", lambda r: fmt(r["eval.variants.f1"])),
    ],
}

TITLES = {
    "scalability": "Shkallëzueshmëria (30x, gabim 1%, reads 150 bp)",
    "naive": "Indeksi i minimizer-ave kundrejt krahasimit naiv të të gjitha çifteve",
    "kw": "Ndikimi i k dhe w (100 kb, gabim 3%, error_rate 0.15)",
    "minoverlap": "Ndikimi i mbivendosjes minimale (100 kb, 12x, gabim 1%)",
    "errors": "Norma e gabimit të sekuencimit: parametra automatikë kundrejt parametrave fiks (k15 w5 0.10)",
    "threshold": "Pragu i gabimit në mbivendosje (100 kb, gabim 3%, k13 w5)",
    "divergence": "Kopje të përsëritjes me divergjencë 5% kundrejt gabimeve të leximit: zgjedhja e pragut",
    "repeats": "Rajonet e përsëritura (200 kb, 10 kopje), unitig kundrejt greedy",
    "coverage": "Mbulimi (100 kb, gabim 1%)",
    "qualities": "Konsensusi me dhe pa cilësi Phred (100 kb)",
    "heterozygous": "SNP heterozigote (100 kb, 0.2% SNP)",
    "threads": "Paralelizimi (thread-e)",
    "kaggle": "Reference nga human_data.txt (Kaggle)",
}


def slope(xs, ys):
    points = [(math.log(x), math.log(y)) for x, y in zip(xs, ys) if x > 0 and y > 0]
    if len(points) < 2:
        return float("nan")
    mx = sum(p[0] for p in points) / len(points)
    my = sum(p[1] for p in points) / len(points)
    num = sum((p[0] - mx) * (p[1] - my) for p in points)
    den = sum((p[0] - mx) ** 2 for p in points)
    return num / den if den > 0 else float("nan")


def summaries(results):
    lines = []
    rows = results.get("scalability", [])
    big = [r for r in rows if r["reads.input"] >= 5000]
    if len(big) >= 2:
        reads = [r["reads.input"] for r in big]
        lines.append("- Eksponenti i kohës totale (log-log, reads >= 5000): %.2f; i krahasimeve DP: %.2f; "
                     "i memories: %.2f (1 = linear, 2 = kuadratik)." % (
                         slope(reads, [r["time.total_seconds"] for r in big]),
                         slope(reads, [r["overlaps.candidate_comparisons"] for r in big]),
                         slope(reads, [r["memory.peak_rss_bytes"] for r in big])))
        last = rows[-1]
        lines.append("- Në madhësinë më të madhe (%d reads) krahasohen %.4f%% e çifteve (%d nga %d)." % (
            last["reads.input"], 100.0 * last["overlaps.candidate_comparisons"] / max(1, last["overlaps.all_pairs"]),
            last["overlaps.candidate_comparisons"], last["overlaps.all_pairs"]))
    rows = results.get("naive", [])
    if rows:
        indexed = [r for r in rows if r["method"] == "indeks"]
        naive = [r for r in rows if r["method"] == "naive"]
        if indexed and naive:
            a, b = indexed[-1], naive[-1]
            ta = a["overlaps.overlap_seconds"] + a["overlaps.index_seconds"]
            tb = b["overlaps.overlap_seconds"] + b["overlaps.index_seconds"]
            lines.append("- Me %d reads, indeksi bën %.1fx më pak krahasime DP dhe faza e mbivendosjeve është "
                         "%.0fx më e shpejtë se krahasimi naiv; eksponenti i kohës naive: %.2f." % (
                             a["reads.input"], float(b["overlaps.candidate_comparisons"]) / max(1, a["overlaps.candidate_comparisons"]),
                             tb / ta if ta > 0 else float("nan"),
                             slope([r["reads.input"] for r in naive],
                                   [r["overlaps.overlap_seconds"] + r["overlaps.index_seconds"] for r in naive])))
    rows = results.get("threads", [])
    if rows:
        lines.append("- Përshpejtimi me %d thread-e: %.2fx; rezultati është i njëjtë për çdo numër thread-esh: %s." % (
            rows[-1]["threads_used"], rows[-1]["speedup"], "po" if all(r["same_output"] == "po" for r in rows) else "jo"))
    return lines


def parse_value(text):
    if text in ("True", "False"):
        return text == "True"
    for convert in (int, float):
        try:
            return convert(text)
        except ValueError:
            pass
    return text


def load_csv(path):
    with io.open(path, encoding="utf-8", newline="") as handle:
        return [dict((key, parse_value(value)) for key, value in row.items()) for row in csv.DictReader(handle)]


def write_results(results, results_dir, meta):
    if not os.path.isdir(results_dir):
        os.makedirs(results_dir)
    for name, rows in results.items():
        if not rows:
            continue
        keys = sorted(set(k for row in rows for k in row.keys()))
        first = ["experiment", "label"]
        keys = first + [k for k in keys if k not in first]
        with io.open(os.path.join(results_dir, name + ".csv"), "w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=keys, extrasaction="ignore")
            writer.writeheader()
            for row in rows:
                writer.writerow(row)
    out = io.StringIO()
    out.write(u"# Rezultatet e eksperimenteve\n\n")
    out.write(u"Gjeneruar nga `experiments/run_experiments.py` më %s. Të ekzekutuara në këtë thirrje: %s (%.0f s)" % (
        meta["date"], ", ".join(meta["ran"]) or "-", meta["seconds"]))
    if meta.get("loaded"):
        out.write(u"; të marra nga CSV-të ekzistuese: %s" % ", ".join(meta["loaded"]))
    out.write(u".\n\n")
    out.write(u"Kompjuteri: %s, %s bërthama logjike, Python %s. Programi: `%s` me %s thread-e.\n\n" % (
        meta["platform"], meta["cpus"], meta["python"], meta["binary"], meta["threads"]))
    out.write(u"Të dhënat janë sintetike (`dna_assembler simulate`): gjenom i rastësishëm + mutacione (SNP, "
              u"inserime, fshirje), reads 150±30 bp me gabime sekuencimi (30% indel), 50% reverse-complement, "
              u"2% dublikata, mbulim i ndryshueshëm ±50% për segmente 2 kb dhe cilësi Phred të kalibruara. "
              u"Kohët varen nga kompjuteri; numrat e tjerë janë deterministë për të njëjtin seed.\n\n")
    lines = summaries(results)
    if lines:
        out.write(u"## Përmbledhje\n\n" + u"\n".join(lines) + u"\n\n")
    for name in ALL_EXPERIMENTS:
        rows = results.get(name) or []
        if not rows:
            continue
        columns = COLUMNS[name]
        out.write(u"## %s\n\n" % TITLES[name])
        out.write(u"| " + u" | ".join(c[0] for c in columns) + u" |\n")
        out.write(u"|" + u"|".join(u"---" for _ in columns) + u"|\n")
        for row in rows:
            cells = []
            for _, getter in columns:
                try:
                    cells.append(u"%s" % getter(row))
                except (KeyError, TypeError, ValueError, ZeroDivisionError):
                    cells.append(u"-")
            out.write(u"| " + u" | ".join(cells) + u" |\n")
        out.write(u"\n")
        if os.path.isfile(os.path.join(results_dir, name + ".png")):
            out.write(u"![%s](%s.png)\n\n" % (name, name))
    with io.open(os.path.join(results_dir, "results.md"), "w", encoding="utf-8") as handle:
        handle.write(out.getvalue())


def make_plots(results, results_dir):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib mungon: grafiket nuk u krijuan (tabelat jane te plota).")
        return

    def save(fig, name):
        fig.tight_layout()
        fig.savefig(os.path.join(results_dir, name + ".png"), dpi=110)
        plt.close(fig)

    rows = results.get("scalability") or []
    if rows:
        reads = [r["reads.input"] for r in rows]
        fig, axes = plt.subplots(1, 3, figsize=(14, 4))
        axes[0].loglog(reads, [r["time.total_seconds"] for r in rows], "o-", label="koha totale")
        axes[0].loglog(reads, [r["time.indeksim_mbivendosje_seconds"] for r in rows], "s--", label="indeksi + mbivendosjet")
        axes[0].loglog(reads, [r["time.konsensus_seconds"] for r in rows], "^--", label="konsensusi")
        naive = [r for r in results.get("naive") or [] if r["method"] == "naive"]
        if naive:
            axes[0].loglog([r["reads.input"] for r in naive], [r["time.total_seconds"] for r in naive], "x:", label="naive O(n^2)")
        axes[0].set_xlabel("reads")
        axes[0].set_ylabel("sekonda")
        axes[0].legend(fontsize=8)
        axes[0].set_title("Koha")
        axes[1].loglog(reads, [r["overlaps.candidate_comparisons"] for r in rows], "o-", label="krahasime DP (indeksi)")
        axes[1].loglog(reads, [r["overlaps.all_pairs"] for r in rows], "k:", label="te gjitha ciftet n(n-1)")
        axes[1].set_xlabel("reads")
        axes[1].legend(fontsize=8)
        axes[1].set_title("Krahasimet kandidate")
        axes[2].loglog(reads, [r["memory.peak_rss_bytes"] / 1048576.0 for r in rows], "o-")
        axes[2].set_xlabel("reads")
        axes[2].set_ylabel("MB")
        axes[2].set_title("Memoria maksimale (peak RSS)")
        save(fig, "scalability")

    rows = results.get("naive") or []
    if rows:
        fig, ax = plt.subplots(figsize=(6, 4))
        for method, marker in [("indeks", "o-"), ("naive", "x--")]:
            subset = [r for r in rows if r["method"] == method]
            ax.loglog([r["reads.input"] for r in subset],
                      [r["overlaps.overlap_seconds"] + r["overlaps.index_seconds"] for r in subset], marker, label=method)
        ax.set_xlabel("reads")
        ax.set_ylabel("sekonda (faza e mbivendosjeve)")
        ax.legend()
        save(fig, "naive")

    rows = results.get("kw") or []
    if rows:
        fig, axes = plt.subplots(1, 2, figsize=(11, 4))
        for w in sorted(set(r["parameters.w"] for r in rows)):
            subset = [r for r in rows if r["parameters.w"] == w]
            axes[0].plot([r["parameters.k"] for r in subset], [r["time.total_seconds"] for r in subset], "o-", label="w=%d" % w)
            axes[1].plot([r["parameters.k"] for r in subset], [r["assembly.contigs"] for r in subset], "o-", label="w=%d" % w)
        axes[0].set_xlabel("k")
        axes[0].set_ylabel("koha (s)")
        axes[1].set_xlabel("k")
        axes[1].set_ylabel("contigs")
        axes[1].set_yscale("log")
        axes[0].legend()
        save(fig, "kw")

    rows = results.get("errors") or []
    if rows:
        fig, axes = plt.subplots(1, 2, figsize=(11, 4))
        for mode, marker in [("auto", "o-"), ("fiks", "x--")]:
            subset = [r for r in rows if r["mode"] == mode]
            rates = [100 * r["sim.error_rate"] for r in subset]
            axes[0].plot(rates, [max(1, r["assembly.contigs"]) for r in subset], marker, label=mode)
            axes[1].plot(rates, [r["eval.variants.f1"] for r in subset], marker, label=mode)
        axes[0].set_yscale("log")
        axes[0].set_xlabel("gabimi i sekuencimit (%)")
        axes[0].set_ylabel("contigs")
        axes[1].set_xlabel("gabimi i sekuencimit (%)")
        axes[1].set_ylabel("F1 e varianteve")
        axes[0].legend()
        save(fig, "errors")

    rows = results.get("coverage") or []
    if rows:
        fig, axes = plt.subplots(1, 2, figsize=(11, 4))
        cov = [r["sim.coverage"] for r in rows]
        axes[0].plot(cov, [r["eval.ng50"] for r in rows], "o-")
        axes[0].set_xlabel("mbulimi (x)")
        axes[0].set_ylabel("NG50 (bp)")
        axes[1].plot(cov, [100 * r["eval.genome_fraction"] for r in rows], "o-", label="gjenomi i mbuluar %")
        axes[1].plot(cov, [100 * r["eval.variants.recall"] for r in rows], "s--", label="recall i varianteve %")
        axes[1].set_xlabel("mbulimi (x)")
        axes[1].legend()
        save(fig, "coverage")

    rows = results.get("repeats") or []
    if rows:
        fig, ax = plt.subplots(figsize=(8, 4))
        labels = []
        for layout, offset in [("unitig", -0.2), ("greedy", 0.2)]:
            subset = [r for r in rows if r["layout_mode"] == layout]
            ax.bar([i + offset for i in range(len(subset))], [r["assembly.contigs"] for r in subset], 0.4, label=layout)
            labels = ["-" if r["repeat_count"] == 0 else "%dx%d\ndiv %.2f" % (r["repeat_count"], r["repeat_length"], r["repeat_divergence"]) for r in subset]
        ax.set_xticks(range(len(labels)))
        ax.set_xticklabels(labels, fontsize=8)
        ax.set_ylabel("contigs")
        ax.legend()
        save(fig, "repeats")


def main():
    parser = argparse.ArgumentParser(description="Eksperimentet e rindertimit te ADN-se")
    parser.add_argument("--bin", help="rruga e dna_assembler")
    parser.add_argument("--only", help="lista e eksperimenteve me presje: " + ",".join(ALL_EXPERIMENTS))
    parser.add_argument("--quick", action="store_true", help="madhesi me te vogla (~1-2 min)")
    parser.add_argument("--threads", type=int, default=0, help="thread-e per assemble (0 = te gjitha)")
    parser.add_argument("--work", default=os.path.join(HERE, "work"))
    parser.add_argument("--results", default=os.path.join(HERE, "results"))
    parser.add_argument("--keep-work", action="store_true", help="mos i fshi te dhenat e perkohshme")
    parser.add_argument("--kaggle", default=os.path.join(ROOT, "data", "kaggle", "human_data.txt"))
    parser.add_argument("--kaggle-all", action="store_true", help="edhe te gjitha sekuencat e human_data.txt (e madhe)")
    args = parser.parse_args()

    selected = ALL_EXPERIMENTS if not args.only else [x.strip() for x in args.only.split(",") if x.strip()]
    unknown = [x for x in selected if x not in ALL_EXPERIMENTS]
    if unknown:
        sys.exit("Eksperiment i panjohur: " + ", ".join(unknown))
    binary = find_binary(args.bin)
    runner = Runner(binary, args.work, args.threads, args.keep_work)
    started = time.time()
    results = {}
    functions = {
        "scalability": exp_scalability, "naive": exp_naive, "kw": exp_kw, "minoverlap": exp_minoverlap,
        "errors": exp_errors, "threshold": exp_threshold, "repeats": exp_repeats, "coverage": exp_coverage,
        "qualities": exp_qualities, "heterozygous": exp_heterozygous, "threads": exp_threads,
        "divergence": exp_divergence,
    }
    for name in selected:
        print("== %s" % name)
        sys.stdout.flush()
        if name == "kaggle":
            results[name] = exp_kaggle(runner, args.quick, args.kaggle, args.kaggle_all)
        else:
            results[name] = functions[name](runner, args.quick)
    meta = {
        "date": time.strftime("%Y-%m-%d %H:%M"),
        "seconds": time.time() - started,
        "platform": platform.platform(),
        "cpus": os.cpu_count(),
        "python": platform.python_version(),
        "binary": os.path.relpath(binary, ROOT),
        "threads": args.threads if args.threads else "te gjitha",
    }
    if not os.path.isdir(args.results):
        os.makedirs(args.results)
    # Eksperimentet që nuk u ekzekutuan tani merren nga CSV-të ekzistuese (raport i plotë).
    meta["ran"] = [name for name in selected if results.get(name)]
    meta["loaded"] = []
    for name in ALL_EXPERIMENTS:
        path = os.path.join(args.results, name + ".csv")
        if not results.get(name) and os.path.isfile(path):
            results[name] = load_csv(path)
            meta["loaded"].append(name)
    make_plots(results, args.results)
    write_results(results, args.results, meta)
    if not args.keep_work:
        shutil.rmtree(args.work, ignore_errors=True)
    print("Rezultatet: %s (%.0f s)" % (os.path.join(args.results, "results.md"), meta["seconds"]))


if __name__ == "__main__":
    main()
