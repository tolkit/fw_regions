#!/usr/bin/env python3
"""
build_sat_db.py — Build or update a persistent satellite repeat database.

Pipeline:
  1. Extract sequences for each called region from genome FASTA
  2. Run TRF to find tandem repeats within those sequences
  3. Filter consensus sequences by period and copy number
  4. Cluster with all-vs-all blastn + connected components
  5a. Fresh run  : write clustered FASTA + metadata TSV
  5b. Update run : BLAST new clusters against existing DB;
                   matched → update metadata; novel → append with new IDs

Requirements: trf, blastn, makeblastdb (NCBI BLAST+)
Python: standard library only
"""

import argparse
import gzip
import subprocess
import sys
import tempfile
from pathlib import Path


# ── CLI ───────────────────────────────────────────────────────────────────────

def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("-b", "--bed",         required=True, help="Regions BED from fw_regions")
    p.add_argument("-f", "--fasta",       required=True, help="Genome FASTA (plain or .gz)")
    p.add_argument("-o", "--outdir",      required=True, help="Output directory")
    p.add_argument("--prefix",            default="satellites",    help="Output file prefix [satellites]")
    p.add_argument("--db",                default=None,            help="Existing satellite DB FASTA to update")
    p.add_argument("--genome-name",       default=None,            help="Label for this genome in source_genomes")
    p.add_argument("--period-min",        type=int,   default=30,  help="Min repeat period bp [30]")
    p.add_argument("--period-max",        type=int,   default=500, help="Max repeat period bp [500]")
    p.add_argument("--min-copies",        type=float, default=2.0, help="Min TRF copy number [2.0]")
    p.add_argument("--min-score",         type=int,   default=50,  help="Min TRF alignment score [50]")
    p.add_argument("--trf-pm",            type=int,   default=75,  help="TRF match probability 0-100 [75]")
    p.add_argument("--trf-mismatch",      type=int,   default=5,   help="TRF mismatch penalty [5]")
    p.add_argument("--identity",          type=float, default=0.80,help="Cluster identity threshold [0.80]")
    p.add_argument("--min-aln-frac",      type=float, default=0.80,help="Min alignment coverage fraction [0.80]")
    p.add_argument("--max-region-bp",     type=int,   default=20000,help="Subsample large regions to this bp [20000]")
    p.add_argument("--trf-timeout",       type=int,   default=30,  help="Per-region TRF timeout seconds [30]")
    p.add_argument("--threads",           type=int,   default=4,   help="BLAST threads [4]")
    p.add_argument("--trf",               default="trf",           help="Path to trf binary [trf]")
    p.add_argument("--blastn",            default="blastn",        help="Path to blastn binary [blastn]")
    p.add_argument("--makeblastdb",       default="makeblastdb",   help="Path to makeblastdb [makeblastdb]")
    return p.parse_args()


# ── FASTA I/O ─────────────────────────────────────────────────────────────────

def read_fasta(path):
    """Read FASTA (plain or gzip) → {name: sequence}. Folds to uppercase."""
    log(f"Reading FASTA: {path}")
    opener = gzip.open if str(path).endswith(".gz") else open
    seqs, name, buf = {}, None, []
    with opener(path, "rt") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            elif name is not None:
                buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf).upper()
    log(f"  {len(seqs)} sequences loaded")
    return seqs


def read_db_fasta(path):
    """Parse existing satellite DB → list of entry dicts."""
    entries, seq_buf, cur = [], [], None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if cur is not None:
                    cur["seq"] = "".join(seq_buf)
                    entries.append(cur)
                parts = line[1:].split()
                sat_id = parts[0]
                meta = {}
                for tok in parts[1:]:
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        meta[k] = v
                cur = {
                    "sat_id":        sat_id,
                    "period":        int(meta.get("period", 0)),
                    "n_members":     int(meta.get("n_members", 1)),
                    "n_genomes":     int(meta.get("n_genomes", 1)),
                    "length":        int(meta.get("length", 0)),
                    "source_genomes": meta.get("source_genomes", ""),
                }
                seq_buf = []
            else:
                seq_buf.append(line)
    if cur is not None:
        cur["seq"] = "".join(seq_buf)
        entries.append(cur)
    log(f"  Loaded {len(entries)} existing satellite entries from DB")
    return entries


# ── Region extraction ─────────────────────────────────────────────────────────

def extract_regions(bed_path, genome, max_bp):
    """Return list of (region_name, sequence). Large regions subsampled from centre."""
    regions = []
    with open(bed_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.strip().split("\t")
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
            if chrom not in genome:
                warn(f"{chrom} not in FASTA — skipping")
                continue
            seq = genome[chrom][start:end]
            if len(seq) < 100:
                continue
            if len(seq) > max_bp:
                # Sample start, middle, and end of large regions.
                # Triples the chances of hitting the densest part of the array.
                half = max_bp // 2
                mid  = len(seq) // 2
                for tag, s in [("s", 0), ("m", mid - half), ("e", len(seq) - max_bp)]:
                    s = max(0, s)
                    regions.append((f"{chrom}:{start}-{end}:{tag}", seq[s: s + max_bp]))
            else:
                regions.append((f"{chrom}:{start}-{end}", seq))
    log(f"  {len(regions)} regions extracted (max {max_bp} bp each)")
    return regions


# ── TRF ───────────────────────────────────────────────────────────────────────

def run_trf(regions, workdir, trf_bin, period_min, period_max,
            min_copies, min_score, trf_timeout, trf_pm, trf_mismatch):
    """Run TRF per region with a per-region timeout; return list of consensus dicts."""
    log(f"Running TRF on {len(regions)} regions (timeout {trf_timeout}s each) …")
    consensuses, skipped = [], 0

    for idx, (name, seq) in enumerate(regions):
        safe = name.replace(":", "_").replace("-", "_")
        rdir = workdir / f"trf_{idx}"
        rdir.mkdir()
        fa   = rdir / "region.fa"
        fa.write_text(f">{safe}\n{seq}\n")

        cmd = [trf_bin, str(fa), "2", str(trf_mismatch), "7", str(trf_pm), "10",
               str(min_score), str(period_max), "-d", "-h"]
        try:
            result = subprocess.run(cmd, capture_output=True, text=True,
                                    cwd=str(rdir), timeout=trf_timeout)
        except subprocess.TimeoutExpired:
            warn(f"TRF timeout on {name} — skipping")
            skipped += 1
            continue

        if result.returncode not in (0, 1):
            warn(f"TRF error on {name} — skipping")
            continue

        for dat in rdir.glob("*.dat"):
            consensuses.extend(parse_trf_dat(dat, period_min, period_max, min_copies))

    if skipped:
        warn(f"{skipped} regions timed out (>{trf_timeout}s)")
    log(f"  {len(consensuses)} consensus sequences (before clustering)")
    return consensuses


def parse_trf_dat(dat_path, period_min, period_max, min_copies):
    results, current_seq = [], None
    with open(dat_path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith("Sequence:"):
                current_seq = line.split("Sequence:")[-1].strip()
                continue
            if not line or line.startswith(("Tandem", "Gary", "Version", "Parameters",
                                            "Department", "Mount", "New", "York")):
                continue
            fields = line.split()
            if len(fields) < 14:
                continue
            try:
                period    = int(fields[2])
                copies    = float(fields[3])
                consensus = fields[13]
            except (ValueError, IndexError):
                continue
            if period < period_min or period > period_max:
                continue
            if copies < min_copies:
                continue
            if not set(consensus).issubset(set("ACGTN")):
                continue
            results.append({"region": current_seq, "period": period,
                             "copies": copies, "consensus": consensus,
                             "length": len(consensus)})
    return results


# ── Clustering ────────────────────────────────────────────────────────────────

def blast_cluster(consensuses, workdir, subdir, blastn_bin, makeblastdb_bin,
                  identity, min_aln_frac, threads):
    """All-vs-all blastn + connected components.
    Returns (clusters, deduped) where clusters is list of index lists into deduped."""
    seen, deduped = {}, []
    for c in consensuses:
        s = c["consensus"]
        if s not in seen:
            seen[s] = len(deduped)
            deduped.append(c)

    n = len(deduped)
    if n == 0:
        return [], []
    if n == 1:
        return [[0]], deduped

    log(f"  Clustering {n} unique consensuses (identity ≥ {identity:.0%}) …")

    cdir = workdir / subdir
    cdir.mkdir(exist_ok=True)
    fa   = cdir / "seqs.fa"
    with open(fa, "w") as fh:
        for i, c in enumerate(deduped):
            fh.write(f">seq_{i}\n{c['consensus']}\n")

    db = cdir / "blastdb"
    subprocess.run([makeblastdb_bin, "-in", str(fa), "-dbtype", "nucl", "-out", str(db)],
                   capture_output=True, check=True)

    blast_out = cdir / "blast.tsv"
    subprocess.run([
        blastn_bin,
        "-query", str(fa), "-db", str(db),
        "-outfmt", "6 qseqid sseqid pident length qlen slen",
        "-out", str(blast_out),
        "-num_threads", str(threads),
        "-word_size", "11", "-dust", "no", "-soft_masking", "false",
        "-perc_identity", str(identity * 100 * 0.9),
    ], capture_output=True, check=True)

    adj = [set() for _ in range(n)]
    with open(blast_out) as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) < 6:
                continue
            qi = int(parts[0].split("_")[1])
            si = int(parts[1].split("_")[1])
            if qi == si:
                continue
            pident = float(parts[2]) / 100.0
            aln    = int(parts[3])
            qlen   = int(parts[4])
            slen   = int(parts[5])
            if pident >= identity and aln >= min_aln_frac * min(qlen, slen):
                adj[qi].add(si)
                adj[si].add(qi)

    visited  = [False] * n
    clusters = []
    for start in range(n):
        if visited[start]:
            continue
        cluster, queue = [], [start]
        while queue:
            node = queue.pop()
            if visited[node]:
                continue
            visited[node] = True
            cluster.append(node)
            queue.extend(adj[node])
        clusters.append(cluster)

    return clusters, deduped


# ── Accumulate new clusters into existing DB ──────────────────────────────────

def blast_new_vs_existing(new_fa, existing_fa, workdir, blastn_bin, makeblastdb_bin,
                           identity, min_aln_frac, threads):
    """BLAST new cluster reps against existing DB.
    Returns dict {new_seq_name: best_matching_sat_id or None}."""
    db = workdir / "existing_db"
    subprocess.run([makeblastdb_bin, "-in", str(existing_fa), "-dbtype", "nucl", "-out", str(db)],
                   capture_output=True, check=True)

    blast_out = workdir / "new_vs_existing.tsv"
    subprocess.run([
        blastn_bin,
        "-query", str(new_fa), "-db", str(db),
        "-outfmt", "6 qseqid sseqid pident length qlen slen",
        "-out", str(blast_out),
        "-num_threads", str(threads),
        "-word_size", "11", "-dust", "no", "-soft_masking", "false",
        "-perc_identity", str(identity * 100 * 0.9),
    ], capture_output=True, check=True)

    # Keep best (highest pident) match per query
    best = {}
    with open(blast_out) as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) < 6:
                continue
            qname  = parts[0]
            sat_id = parts[1]
            pident = float(parts[2]) / 100.0
            aln    = int(parts[3])
            qlen   = int(parts[4])
            slen   = int(parts[5])
            if pident >= identity and aln >= min_aln_frac * min(qlen, slen):
                if qname not in best or pident > best[qname][1]:
                    best[qname] = (sat_id, pident)

    return {k: v[0] for k, v in best.items()}


def accumulate(existing_entries, clusters, deduped, genome_name,
               workdir, blastn_bin, makeblastdb_bin, identity, min_aln_frac, threads):
    """Merge new clusters into existing DB entries. Returns updated entry list."""
    # Write existing DB to temp FASTA for BLASTing against
    existing_fa = workdir / "existing.fa"
    with open(existing_fa, "w") as fh:
        for e in existing_entries:
            fh.write(f">{e['sat_id']}\n{e['seq']}\n")

    # Write new cluster representatives (longest in each cluster)
    new_reps = []
    for members in sorted(clusters, key=lambda c: -len(c)):
        rep_idx = max(members, key=lambda i: len(deduped[i]["consensus"]))
        rep     = deduped[rep_idx]
        n_mem   = sum(
            sum(1 for m in members) for members in [members]
        )
        new_reps.append({
            "name":      f"new_{len(new_reps)}",
            "seq":       rep["consensus"],
            "period":    rep["period"],
            "length":    rep["length"],
            "n_members": len(members),
        })

    new_fa = workdir / "new_reps.fa"
    with open(new_fa, "w") as fh:
        for r in new_reps:
            fh.write(f">{r['name']}\n{r['seq']}\n")

    log(f"  Matching {len(new_reps)} new cluster reps against {len(existing_entries)} existing entries …")
    matches = blast_new_vs_existing(new_fa, existing_fa, workdir,
                                    blastn_bin, makeblastdb_bin,
                                    identity, min_aln_frac, threads)

    # Build lookup for quick update
    by_id = {e["sat_id"]: e for e in existing_entries}

    novel = []
    matched_count = 0
    for rep in new_reps:
        sat_id = matches.get(rep["name"])
        if sat_id and sat_id in by_id:
            e = by_id[sat_id]
            e["n_members"] += rep["n_members"]
            genomes = set(e["source_genomes"].split(",")) if e["source_genomes"] else set()
            if genome_name:
                genomes.add(genome_name)
            e["source_genomes"] = ",".join(sorted(genomes))
            e["n_genomes"]      = len(genomes)
            matched_count += 1
        else:
            novel.append(rep)

    log(f"  {matched_count} new clusters matched existing entries; {len(novel)} novel")

    # Assign new IDs for novel clusters
    max_id = max((int(e["sat_id"].split("_")[1]) for e in existing_entries), default=-1)
    updated = list(existing_entries)
    for i, rep in enumerate(novel):
        new_id = f"sat_{max_id + 1 + i:04d}"
        genomes = {genome_name} if genome_name else set()
        updated.append({
            "sat_id":        new_id,
            "seq":           rep["seq"],
            "period":        rep["period"],
            "n_members":     rep["n_members"],
            "n_genomes":     len(genomes),
            "length":        rep["length"],
            "source_genomes": ",".join(sorted(genomes)),
        })

    return updated


# ── Output ────────────────────────────────────────────────────────────────────

def clusters_to_entries(clusters, deduped, genome_name):
    """Convert fresh cluster output to entry dicts (no existing DB)."""
    entries = []
    genomes = {genome_name} if genome_name else set()
    for cid, members in enumerate(sorted(clusters, key=lambda c: -len(c))):
        rep_idx = max(members, key=lambda i: len(deduped[i]["consensus"]))
        rep     = deduped[rep_idx]
        entries.append({
            "sat_id":        f"sat_{cid:04d}",
            "seq":           rep["consensus"],
            "period":        rep["period"],
            "n_members":     len(members),
            "n_genomes":     len(genomes) if genomes else 1,
            "length":        rep["length"],
            "source_genomes": ",".join(sorted(genomes)),
        })
    return entries


def write_database(entries, outdir, prefix):
    fa_path  = outdir / f"{prefix}.fa"
    tsv_path = outdir / f"{prefix}_metadata.tsv"

    log(f"Writing {len(entries)} satellite entries → {fa_path}")

    with open(fa_path, "w") as ffa, open(tsv_path, "w") as ftsv:
        ftsv.write("sat_id\tn_members\tn_genomes\trep_period\trep_length\tsource_genomes\n")
        for e in entries:
            ffa.write(
                f">{e['sat_id']} period={e['period']} n_members={e['n_members']} "
                f"n_genomes={e['n_genomes']} length={e['length']} "
                f"source_genomes={e['source_genomes']}\n"
                f"{e['seq']}\n"
            )
            ftsv.write(
                f"{e['sat_id']}\t{e['n_members']}\t{e['n_genomes']}\t"
                f"{e['period']}\t{e['length']}\t{e['source_genomes']}\n"
            )

    log(f"Metadata → {tsv_path}")


# ── Helpers ───────────────────────────────────────────────────────────────────

def log(msg):  print(f"[+] {msg}", file=sys.stderr)
def warn(msg): print(f"[!] {msg}", file=sys.stderr)
def die(msg):  print(f"[✗] {msg}", file=sys.stderr); sys.exit(1)


def check_tool(binary, name):
    if subprocess.run(["which", binary], capture_output=True).returncode != 0:
        die(f"{name} not found: '{binary}'. Install or pass --{name.lower()} /path/to/binary")


# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    args = parse_args()

    check_tool(args.trf,         "trf")
    check_tool(args.blastn,      "blastn")
    check_tool(args.makeblastdb, "makeblastdb")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    genome_name = args.genome_name or Path(args.fasta).name.split(".")[0]

    existing_entries = []
    if args.db:
        db_path = Path(args.db)
        if not db_path.exists():
            die(f"--db path not found: {db_path}")
        existing_entries = read_db_fasta(db_path)

    genome  = read_fasta(args.fasta)
    regions = extract_regions(args.bed, genome, args.max_region_bp)
    if not regions:
        die("No regions extracted. Check BED and FASTA chromosome names match.")

    with tempfile.TemporaryDirectory() as tmp:
        workdir = Path(tmp)

        consensuses = run_trf(
            regions, workdir,
            trf_bin      = args.trf,
            period_min   = args.period_min,
            period_max   = args.period_max,
            min_copies   = args.min_copies,
            min_score    = args.min_score,
            trf_timeout  = args.trf_timeout,
            trf_pm       = args.trf_pm,
            trf_mismatch = args.trf_mismatch,
        )

        if not consensuses:
            die("TRF found no tandem repeats. Try --period-min / --min-copies / --min-score.")

        clusters, deduped = blast_cluster(
            consensuses, workdir, "cluster",
            blastn_bin      = args.blastn,
            makeblastdb_bin = args.makeblastdb,
            identity        = args.identity,
            min_aln_frac    = args.min_aln_frac,
            threads         = args.threads,
        )

        if existing_entries:
            entries = accumulate(
                existing_entries, clusters, deduped, genome_name,
                workdir,
                blastn_bin      = args.blastn,
                makeblastdb_bin = args.makeblastdb,
                identity        = args.identity,
                min_aln_frac    = args.min_aln_frac,
                threads         = args.threads,
            )
        else:
            entries = clusters_to_entries(clusters, deduped, genome_name)

    write_database(entries, outdir, args.prefix)

    log(f"Done. {len(entries)} satellite entries "
        f"({len(clusters)} from this genome, {len(existing_entries)} pre-existing).")
    log(f"Next: search_sat_db.py -d {outdir}/{args.prefix}.fa -f <genome.fa> -o <prefix>")


if __name__ == "__main__":
    main()
