#!/usr/bin/env python3
"""
search_sat_db.py — Search a satellite repeat database against a genome.

Outputs:
  {out}_hits.bed     — raw BLAST hits: chrom start end sat_id pident
  {out}_windows.bed  — windowed coverage: chrom start end sat_id n_hits cov_bp cov_frac

Use the windowed BED as an overlay track in plot_entropy.R.

Requirements: blastn, makeblastdb (NCBI BLAST+)
Python: standard library only
"""

import argparse
import gzip
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path


# ── CLI ───────────────────────────────────────────────────────────────────────

def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("-d", "--db",         required=True, help="Satellite DB FASTA from build_sat_db.py")
    p.add_argument("-f", "--fasta",      required=True, help="Genome FASTA to search (plain or .gz)")
    p.add_argument("-o", "--out",        required=True, help="Output prefix (e.g. drChaAngu1)")
    p.add_argument("-w", "--window",     type=int, default=100_000, help="Window size for coverage summary [100000]")
    p.add_argument("--identity",         type=float, default=0.80,  help="Min BLAST identity [0.80]")
    p.add_argument("--min-aln-frac",     type=float, default=0.50,  help="Min alignment / monomer length [0.50]")
    p.add_argument("--threads",          type=int,   default=4,     help="BLAST threads [4]")
    p.add_argument("--blastn",           default="blastn",          help="Path to blastn [blastn]")
    p.add_argument("--makeblastdb",      default="makeblastdb",     help="Path to makeblastdb [makeblastdb]")
    return p.parse_args()


# ── Genome chromosome lengths ─────────────────────────────────────────────────

def genome_lengths(fasta_path):
    """Scan FASTA headers + sequence → {chrom: length}. Gzip-aware."""
    opener = gzip.open if str(fasta_path).endswith(".gz") else open
    lengths, name, pos = {}, None, 0
    with opener(fasta_path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = pos
                name, pos = line[1:].split()[0], 0
            else:
                pos += len(line.rstrip())
    if name is not None:
        lengths[name] = pos
    return lengths


# ── BLAST ─────────────────────────────────────────────────────────────────────

def decompress_if_needed(fasta_path, workdir):
    if not str(fasta_path).endswith(".gz"):
        return fasta_path
    plain = workdir / "genome.fa"
    log("Decompressing genome …")
    with gzip.open(fasta_path, "rt") as fi, open(plain, "w") as fo:
        for line in fi:
            fo.write(line)
    return plain


def run_blast(db_fa, genome_fa, workdir, blastn_bin, makeblastdb_bin, identity, threads):
    """Make genome BLAST DB, query with satellite monomers. Returns path to TSV."""
    genome_plain = decompress_if_needed(genome_fa, workdir)

    log("Building genome BLAST database …")
    db_path = workdir / "genome_blastdb"
    subprocess.run(
        [makeblastdb_bin, "-in", str(genome_plain), "-dbtype", "nucl", "-out", str(db_path)],
        capture_output=True, check=True,
    )

    log("BLASTing satellite monomers against genome …")
    blast_out = workdir / "hits.tsv"
    subprocess.run([
        blastn_bin,
        "-query",        str(db_fa),
        "-db",           str(db_path),
        "-outfmt",       "6 qseqid sseqid pident length qlen slen sstart send",
        "-out",          str(blast_out),
        "-num_threads",  str(threads),
        "-word_size",    "11",
        "-dust",         "no",
        "-soft_masking", "false",
        "-perc_identity", str(identity * 100 * 0.9),  # loose pre-filter; exact filter below
    ], capture_output=True, check=True)

    return blast_out


# ── Parse hits ────────────────────────────────────────────────────────────────

def parse_hits(blast_tsv, identity, min_aln_frac):
    """Return list of (sat_id, chrom, start, end, pident)."""
    hits = []
    with open(blast_tsv) as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) < 8:
                continue
            sat_id  = parts[0]
            chrom   = parts[1]
            pident  = float(parts[2]) / 100.0
            aln_len = int(parts[3])
            qlen    = int(parts[4])
            sstart  = int(parts[6]) - 1   # convert to 0-based
            send    = int(parts[7])
            if pident < identity:
                continue
            if aln_len < min_aln_frac * qlen:
                continue
            start, end = (sstart, send) if sstart < send else (send - 1, sstart + 1)
            hits.append((sat_id, chrom, start, end, pident))
    return hits


# ── Output ────────────────────────────────────────────────────────────────────

def write_hits(hits, out_prefix):
    path = Path(f"{out_prefix}_hits.bed")
    with open(path, "w") as fh:
        fh.write("# chrom\tstart\tend\tsat_id\tpident\n")
        for sat_id, chrom, start, end, pident in sorted(hits, key=lambda x: (x[1], x[2])):
            fh.write(f"{chrom}\t{start}\t{end}\t{sat_id}\t{pident:.4f}\n")
    log(f"Raw hits → {path}  ({len(hits)} hits)")


def write_windows(hits, chrom_lengths, window_size, out_prefix):
    """Summarise hit coverage per (chrom, window, sat_id)."""
    by_chrom = defaultdict(list)
    for sat_id, chrom, start, end, _ in hits:
        by_chrom[chrom].append((sat_id, start, end))

    path = Path(f"{out_prefix}_windows.bed")
    with open(path, "w") as fh:
        fh.write("# chrom\tstart\tend\tsat_id\tn_hits\tcov_bp\tcov_frac\n")
        for chrom in sorted(by_chrom):
            chrom_len = chrom_lengths.get(chrom, 0)
            win_start = 0
            while win_start < chrom_len:
                win_end = min(win_start + window_size, chrom_len)
                win_len = win_end - win_start

                sat_hits = defaultdict(list)
                for sat_id, hs, he in by_chrom[chrom]:
                    if he > win_start and hs < win_end:
                        sat_hits[sat_id].append((max(hs, win_start), min(he, win_end)))

                for sat_id, intervals in sat_hits.items():
                    intervals.sort()
                    cov = 0
                    cs, ce = intervals[0]
                    for s, e in intervals[1:]:
                        if s <= ce:
                            ce = max(ce, e)
                        else:
                            cov += ce - cs
                            cs, ce = s, e
                    cov += ce - cs

                    fh.write(
                        f"{chrom}\t{win_start}\t{win_end}\t{sat_id}\t"
                        f"{len(intervals)}\t{cov}\t{cov/win_len:.6f}\n"
                    )
                win_start = win_end

    log(f"Windowed coverage → {path}")


# ── Helpers ───────────────────────────────────────────────────────────────────

def log(msg):  print(f"[+] {msg}", file=sys.stderr)
def die(msg):  print(f"[✗] {msg}", file=sys.stderr); sys.exit(1)


def check_tool(binary, name):
    if subprocess.run(["which", binary], capture_output=True).returncode != 0:
        die(f"{name} not found: '{binary}'. Install or pass --{name.lower()} /path/to/binary")


# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    args     = parse_args()
    db_fa    = Path(args.db)
    genome   = Path(args.fasta)

    check_tool(args.blastn,      "blastn")
    check_tool(args.makeblastdb, "makeblastdb")

    if not db_fa.exists():
        die(f"Satellite DB not found: {db_fa}")
    if not genome.exists():
        die(f"Genome FASTA not found: {genome}")

    log(f"Reading genome chromosome lengths …")
    chrom_len = genome_lengths(genome)
    log(f"  {len(chrom_len)} sequences")

    with tempfile.TemporaryDirectory() as tmp:
        workdir  = Path(tmp)
        blast_tsv = run_blast(db_fa, genome, workdir,
                              args.blastn, args.makeblastdb,
                              args.identity, args.threads)
        hits = parse_hits(blast_tsv, args.identity, args.min_aln_frac)

    log(f"  {len(hits)} hits passing filters")
    if not hits:
        log("No hits. Try lowering --identity or --min-aln-frac.")
        return

    write_hits(hits, args.out)
    write_windows(hits, chrom_len, args.window, args.out)
    log("Done.")


if __name__ == "__main__":
    main()
