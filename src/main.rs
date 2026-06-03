use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::num::NonZero;
use std::path::PathBuf;

use anyhow::{bail, Context, Result};
use clap::{crate_authors, value_parser, Arg, Command};
use pelt::{Pelt, SegmentCostFunction};

struct Window {
    start: u64,
    end: u64,
    entropy: f64,
    ctw: f64, // 0.0 when not present; gated by has_ctw
}

struct Region {
    chrom: String,
    start: u64,
    end: u64,
    mean_e: f64,
    best_z: f64,
}

/// Merge regions on the same chrom within `gap` bp of each other.
/// Input must already be sorted by chrom then start (it is — we emit in FASTA order).
/// Merged region: span = union, mean_e = length-weighted, best_z = min.
fn merge_regions(regions: Vec<Region>, gap: u64) -> Vec<Region> {
    let mut out: Vec<Region> = Vec::with_capacity(regions.len());
    for r in regions {
        match out.last_mut() {
            Some(prev) if prev.chrom == r.chrom && r.start.saturating_sub(prev.end) <= gap => {
                // Weighted mean entropy over merged span.
                let prev_len = (prev.end - prev.start) as f64;
                let cur_len  = (r.end - r.start) as f64;
                let total    = prev_len + cur_len;
                prev.mean_e  = (prev.mean_e * prev_len + r.mean_e * cur_len) / total;
                prev.best_z  = prev.best_z.min(r.best_z);
                prev.end     = prev.end.max(r.end);
            }
            _ => out.push(r),
        }
    }
    out
}

/// Median of a pre-sorted slice.
fn median(sorted: &[f64]) -> f64 {
    let n = sorted.len();
    if n == 0 {
        return 0.0;
    }
    if n % 2 == 0 {
        (sorted[n / 2 - 1] + sorted[n / 2]) / 2.0
    } else {
        sorted[n / 2]
    }
}

/// 1.4826 × MAD — consistent estimator of σ under normality.
fn mad_scale(values: &[f64], med: f64) -> f64 {
    let mut devs: Vec<f64> = values.iter().map(|&x| (x - med).abs()).collect();
    devs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    1.4826 * median(&devs)
}

fn robust_scale(sorted: &mut Vec<f64>) -> (f64, f64) {
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let med = median(sorted);
    let s = mad_scale(sorted, med);
    (med, if s < 1e-10 { 1.0 } else { s })
}

/// Rolling standard deviation with a symmetric window of half-width `half`.
/// Edge positions use whatever is available — no padding.
fn rolling_sd(values: &[f64], half: usize) -> Vec<f64> {
    let n = values.len();
    (0..n)
        .map(|i| {
            let lo = i.saturating_sub(half);
            let hi = (i + half + 1).min(n);
            let win = &values[lo..hi];
            let mean = win.iter().sum::<f64>() / win.len() as f64;
            let var = win.iter().map(|&x| (x - mean).powi(2)).sum::<f64>() / win.len() as f64;
            var.sqrt()
        })
        .collect()
}

fn main() -> Result<()> {
    let matches = Command::new("fw_regions")
        .version(clap::crate_version!())
        .author(crate_authors!())
        .arg_required_else_help(true)
        .allow_negative_numbers(true)
        .about(
            "Detect low-complexity regions from fasta_windows entropy BED output.\n\
             Uses PELT changepoint detection on the rolling variance of a composite \
             signal: min(entropy_z, ctw_z) per window. Regions where either entropy \
             or CTW is consistently below the genome median — even if not dramatically \
             so — will be detected through their low local variance.",
        )
        .arg(
            Arg::new("input")
                .short('i')
                .long("input")
                .help("Entropy BED from fasta_windows -e (4-col) or with CTW (5-col). Reads stdin if omitted.")
                .value_parser(value_parser!(PathBuf))
                .num_args(1),
        )
        .arg(
            Arg::new("output")
                .short('o')
                .long("output")
                .help("Output BED file. Writes to stdout if omitted.")
                .value_parser(value_parser!(PathBuf))
                .num_args(1),
        )
        .arg(
            Arg::new("penalty")
                .short('p')
                .long("penalty")
                .help("PELT penalty on the normalised composite variance signal. Higher = fewer, coarser segments.")
                .value_parser(value_parser!(f64))
                .default_value("50.0"),
        )
        .arg(
            Arg::new("zscore")
                .short('z')
                .long("zscore")
                .help(
                    "Variance z-score ceiling for reporting a segment. Relative to genome-wide \
                     median rolling-SD of the composite signal. -2.0 = good starting point; \
                     less negative = more permissive.",
                )
                .value_parser(value_parser!(f64))
                .default_value("-2.0"),
        )
        .arg(
            Arg::new("var_window")
                .short('v')
                .long("var-window")
                .help(
                    "Half-width of the rolling SD window in entropy windows. \
                     At 1 kb resolution, default 10 gives ±10 kb smoothing context.",
                )
                .value_parser(value_parser!(usize))
                .default_value("10"),
        )
        .arg(
            Arg::new("min_length")
                .short('m')
                .long("min-length")
                .help("Minimum region length in bp to emit.")
                .value_parser(value_parser!(u64))
                .default_value("10000"),
        )
        .arg(
            Arg::new("jump")
                .short('j')
                .long("jump")
                .help("PELT step size in windows (minimum 2). Also sets minimum segment length.")
                .value_parser(value_parser!(usize))
                .default_value("5"),
        )
        .arg(
            Arg::new("merge_gap")
                .short('g')
                .long("merge-gap")
                .help(
                    "Merge adjacent called regions within this many bp of each other. \
                     0 = no merging. At 1 kb windows, default 50000 bridges gaps up to 50 kb.",
                )
                .value_parser(value_parser!(u64))
                .default_value("50000"),
        )
        .arg(
            Arg::new("header")
                .short('H')
                .long("header")
                .action(clap::ArgAction::SetTrue)
                .help("Print a comment header line before BED output."),
        )
        .get_matches();

    let penalty: f64 = *matches.get_one("penalty").unwrap();
    let zscore_thresh: f64 = *matches.get_one("zscore").unwrap();
    let var_half: usize = *matches.get_one("var_window").unwrap();
    let min_length: u64 = *matches.get_one("min_length").unwrap();
    let merge_gap: u64 = *matches.get_one("merge_gap").unwrap();
    let jump: usize = *matches.get_one("jump").unwrap();
    let header: bool = matches.get_flag("header");

    if jump < 2 {
        bail!("--jump must be >= 2");
    }

    // ── Read BED ──────────────────────────────────────────────────────────────

    let reader: Box<dyn BufRead> = match matches.get_one::<PathBuf>("input") {
        Some(path) => Box::new(BufReader::new(
            File::open(path).context("Cannot open input file")?,
        )),
        None => Box::new(BufReader::new(io::stdin())),
    };

    let mut order: Vec<String> = Vec::new();
    let mut by_chrom: HashMap<String, Vec<Window>> = HashMap::new();
    let mut has_ctw = false;

    for line in reader.lines() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut fields = line.splitn(5, '\t');
        let chrom = fields.next().context("missing chrom")?.to_string();
        let start: u64 = fields.next().context("missing start")?.parse()?;
        let end: u64 = fields.next().context("missing end")?.parse()?;
        let entropy: f64 = fields.next().context("missing entropy")?.parse()?;
        let ctw: f64 = match fields.next() {
            Some(v) => {
                has_ctw = true;
                v.trim().parse()?
            }
            None => 0.0,
        };

        let windows = by_chrom.entry(chrom.clone()).or_insert_with(|| {
            order.push(chrom);
            Vec::new()
        });
        windows.push(Window { start, end, entropy, ctw });
    }

    // ── Genome-wide normalisation for entropy ─────────────────────────────────

    let mut all_entropies: Vec<f64> = order
        .iter()
        .flat_map(|c| by_chrom[c].iter().map(|w| w.entropy))
        .collect();
    let (gw_ent_med, gw_ent_scale) = robust_scale(&mut all_entropies);

    eprintln!(
        "[+]\tGenome-wide entropy    median={:.4}  MAD-scale={:.4}  n_windows={}",
        gw_ent_med,
        gw_ent_scale,
        all_entropies.len()
    );

    // ── Genome-wide normalisation for CTW (if present) ────────────────────────

    let (gw_ctw_med, gw_ctw_scale) = if has_ctw {
        let mut all_ctw: Vec<f64> = order
            .iter()
            .flat_map(|c| by_chrom[c].iter().map(|w| w.ctw))
            .collect();
        let stats = robust_scale(&mut all_ctw);
        eprintln!(
            "[+]\tGenome-wide CTW        median={:.4}  MAD-scale={:.4}",
            stats.0, stats.1
        );
        stats
    } else {
        (0.0, 1.0)
    };

    // ── Build composite signal and rolling SD per chromosome ──────────────────
    //
    // Composite = min(entropy_z, ctw_z) per window.
    // Stored for two independent emission criteria:
    //   1. mean_comp_z < thresh  — segment mean is persistently below the
    //      genome baseline (catches variable-but-low regions the variance
    //      criterion misses).
    //   2. mean_var_z  < thresh  — rolling SD of composite is low (catches
    //      uniform tandem repeats whose mean may be near the genome median).

    let mut by_chrom_comp: HashMap<String, Vec<f64>> = HashMap::with_capacity(order.len());
    let mut by_chrom_sd: HashMap<String, Vec<f64>> = HashMap::with_capacity(order.len());
    let mut all_sds: Vec<f64> = Vec::with_capacity(all_entropies.len());

    for chrom in &order {
        let windows = &by_chrom[chrom];
        let composite: Vec<f64> = windows
            .iter()
            .map(|w| {
                let ez = (w.entropy - gw_ent_med) / gw_ent_scale;
                if has_ctw {
                    let cz = (w.ctw - gw_ctw_med) / gw_ctw_scale;
                    ez.min(cz)
                } else {
                    ez
                }
            })
            .collect();

        let sds = rolling_sd(&composite, var_half);
        all_sds.extend_from_slice(&sds);
        by_chrom_sd.insert(chrom.clone(), sds);
        by_chrom_comp.insert(chrom.clone(), composite);
    }

    let (gw_sd_med, gw_sd_scale) = robust_scale(&mut all_sds);

    eprintln!(
        "[+]\tComposite rolling SD   median={:.4}  MAD-scale={:.4}  var-window=±{}",
        gw_sd_med, gw_sd_scale, var_half
    );
    eprintln!(
        "[+]\tZ-score threshold {:.2}: variance ≈ {:.4} SD  |  mean composite directly",
        zscore_thresh,
        gw_sd_med + zscore_thresh * gw_sd_scale
    );

    // ── PELT setup ────────────────────────────────────────────────────────────

    let pelt = Pelt::new()
        .with_jump(NonZero::new(jump).unwrap())
        .with_minimum_segment_length(NonZero::new(jump).unwrap())
        .with_segment_cost_function(SegmentCostFunction::L1);

    // ── Collect regions, merge, write ─────────────────────────────────────────

    let mut regions: Vec<Region> = Vec::new();

    for chrom in &order {
        let windows = &by_chrom[chrom];
        let sds = &by_chrom_sd[chrom];

        // Short-scaffold guard.
        if windows.len() < 2 * jump {
            let n = windows.len() as f64;
            let mean_sd = sds.iter().sum::<f64>() / n;
            let mean_var_z = (mean_sd - gw_sd_med) / gw_sd_scale;
            let frac_ent = windows.iter().filter(|w| (w.entropy - gw_ent_med) / gw_ent_scale < zscore_thresh).count() as f64 / n;
            let frac_ctw = if has_ctw { windows.iter().filter(|w| (w.ctw - gw_ctw_med) / gw_ctw_scale < zscore_thresh).count() as f64 / n } else { 0.0 };
            let mean_e = windows.iter().map(|w| w.entropy).sum::<f64>() / n;
            let mean_ent_z = windows.iter().map(|w| (w.entropy - gw_ent_med) / gw_ent_scale).sum::<f64>() / n;
            let region_start = windows.first().unwrap().start;
            let region_end = windows.last().unwrap().end;
            let passes = mean_var_z < zscore_thresh || frac_ent > 0.5 || frac_ctw > 0.5;
            let best_z = mean_ent_z.min(mean_var_z);
            if passes && (region_end - region_start) >= min_length {
                regions.push(Region { chrom: chrom.clone(), start: region_start, end: region_end, mean_e, best_z });
            }
            continue;
        }

        // Normalise rolling SDs to z-scores and run PELT.
        let signal: Vec<f64> = sds
            .iter()
            .map(|&sd| (sd - gw_sd_med) / gw_sd_scale)
            .collect();

        let changepoints = pelt.predict(&signal, penalty)?;

        let mut seg_start_idx = 0usize;
        for seg_end_idx in changepoints {
            let seg_windows = &windows[seg_start_idx..seg_end_idx];
            let seg_signal = &signal[seg_start_idx..seg_end_idx];

            if seg_windows.is_empty() {
                seg_start_idx = seg_end_idx;
                continue;
            }

            let n = seg_windows.len() as f64;
            let mean_var_z = seg_signal.iter().sum::<f64>() / n;
            let mean_e = seg_windows.iter().map(|w| w.entropy).sum::<f64>() / n;
            let region_start = seg_windows.first().unwrap().start;
            let region_end = seg_windows.last().unwrap().end;

            // Fraction of windows individually below the z-score threshold.
            // Using fraction rather than mean prevents brief dips from triggering
            // a call — the majority of windows must be below the line.
            let frac_ent = seg_windows
                .iter()
                .filter(|w| (w.entropy - gw_ent_med) / gw_ent_scale < zscore_thresh)
                .count() as f64
                / n;
            let frac_ctw = if has_ctw {
                seg_windows
                    .iter()
                    .filter(|w| (w.ctw - gw_ctw_med) / gw_ctw_scale < zscore_thresh)
                    .count() as f64
                    / n
            } else {
                0.0
            };

            // Three independent criteria — emit if any is met:
            //   1. low variance z  (uniform tandem repeat, even if near-median)
            //   2. majority of windows below entropy threshold (persistently low entropy)
            //   3. majority of windows below CTW threshold   (persistently compressible)
            let passes = mean_var_z < zscore_thresh
                || frac_ent > 0.5
                || frac_ctw > 0.5;

            // Report the most diagnostic score for the segment.
            let best_z = if frac_ent > 0.5 || frac_ctw > 0.5 {
                // mean entropy z as the score when mean criterion fired
                seg_windows.iter().map(|w| (w.entropy - gw_ent_med) / gw_ent_scale).sum::<f64>() / n
            } else {
                mean_var_z
            }
            .min(mean_var_z);

            if passes && (region_end - region_start) >= min_length {
                regions.push(Region { chrom: chrom.clone(), start: region_start, end: region_end, mean_e, best_z });
            }

            seg_start_idx = seg_end_idx;
        }
    }

    // ── Merge and write ───────────────────────────────────────────────────────

    let regions = if merge_gap > 0 { merge_regions(regions, merge_gap) } else { regions };

    let mut out: Box<dyn Write> = match matches.get_one::<PathBuf>("output") {
        Some(path) => Box::new(BufWriter::new(
            File::create(path).context("Cannot create output file")?,
        )),
        None => Box::new(BufWriter::new(io::stdout())),
    };

    if header {
        writeln!(out, "#chrom\tstart\tend\tname\tentropy\tzscore")?;
    }

    for r in &regions {
        writeln!(out, "{}\t{}\t{}\tlow_complexity\t{:.4}\t{:.3}", r.chrom, r.start, r.end, r.mean_e, r.best_z)?;
    }

    eprintln!("[+]\t{} regions after merging (gap ≤ {} bp)", regions.len(), merge_gap);

    out.flush()?;
    Ok(())
}
