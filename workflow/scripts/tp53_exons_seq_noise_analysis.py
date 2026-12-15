__author__ = "Camille Clouard"
__copyright__ = "Copyright 2026, Camille Clouard"
__email__ = "camille.clouard@scilifelab.uu.se"
__license__ = "GPL3"

"""
This script estimates the sequencing noise at every position of the exons of a gene (TP53 by default),
in the same way as hotspots_seq_noise_analysis.py does for hotspot positions:
for each reference sample, the reads covering a position are counted as carrying the reference base or another base,
and the VAF of the non-reference bases is computed. The median, SD and median + 8 SD of the VAF over the reference
samples give the noise level per position.

Only the sample/position rows with a VAF below --vaf_noise_lower_bound (default 0.05) are kept for the statistics.
The other rows are excluded. Those with a VAF above --vaf_noise_upper_bound (default 0.08) and a mean non-reference
base quality above --qscore_threshold (default 30) are logged, as such rows very likely are actual variants
rather than noise.
A sample is excluded only at the positions where its VAF is at or above the lower bound.
Positions with no row left get no statistics.

Outputs, in --output_dir:
- <gene>_exons_bases_per_sample.csv: the rows kept, one per sample and position, used for the statistics,
- <gene>_exons_excluded_likely_variants.csv: the rows excluded as likely variants,
- <gene>_exons_noise_stats.csv: median, SD, median + 8 SD and number of samples per position,
- <gene>_exons_top_noise.csv: the positions of the noise statistics whose median + 8 SD is above
  --vaf_noise_lower_bound.

Differences with hotspots_seq_noise_analysis.py:
- the positions are all the bases of the exons in a BED file (name column like "TP53_Exon05"),
- the reference base is read from the reference genome FASTA,
- no per-position BAM is written: each sample BAM is read once per exon with a pileup,
- the samples, not the positions, are processed in parallel.

The pileup uses pysam's defaults, as in hotspots_seq_noise_analysis.py
(bases with quality below 13 are skipped, at most 8000 reads per position).

Usage:
```bash
python workflow/scripts/tp53_exons_seq_noise_analysis.py @workflow/scripts/tp53_exons_seq_noise_analysis_args.txt
```
"""

import os
import sys
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd
import pysam

DEFAULT_BAM_PATTERNS = [
    "{bam_id}_T_reads.ont_adapt_trim.filtered.aligned.sorted.soft-clipped.bam",
    "{bam_id}_T.ont_reads.filtered.aligned.sorted.soft-clipped.bam"
]


def load_exons(bed_path, gene):
    """
    Read the exons of `gene` from a BED file whose 4th column is "<gene>_<exon>", e.g. "TP53_Exon05".
    Returns a DataFrame with columns chrom, start, end (0-based, end excluded, as in BED) and exon.
    """
    bed = pd.read_table(bed_path, header=None, usecols=[0, 1, 2, 3], names=["chrom", "start", "end", "exon"])
    exons = bed[bed["exon"].str.split("_").str[0] == gene].sort_values(["chrom", "start"]).reset_index(drop=True)
    if exons.empty:
        raise ValueError(f"No exon of {gene} found in {bed_path}")
    return exons


def find_sample_bams(ref_samples, bam_dir, bam_patterns, bam_id_cols=None):
    """
    Match each reference sample to its BAM file in `bam_dir`, as hotspots_seq_noise_analysis.py does.
    Returns a list of (bam_id, bam_path).
    """
    bam_files = set(os.listdir(bam_dir))
    matches = []
    for ref_sample in ref_samples.itertuples():
        if bam_id_cols is None:
            bam_id = "_".join(str(val) for val in ref_sample[1:])
        else:
            bam_id = "_".join(
                str(ref_sample[int(col) + 1]) if str(col).isdigit() else str(getattr(ref_sample, col))
                for col in bam_id_cols
            )

        for pattern in bam_patterns:
            bam = pattern.format(bam_id=bam_id)
            if bam in bam_files:
                matches.append((bam_id, os.path.join(bam_dir, bam)))
                break
        else:
            print(f"No BAM found for sample {bam_id} in {bam_dir}.")
    return matches


def count_bases_in_exons(bam_id, bam_path, exons, ref_fasta):
    """
    Count, at every position of the exons, the reads carrying the reference base or another base.
    Deletions and reference skips are not counted, as in hotspots_seq_noise_analysis.py.
    Returns one row per covered position.
    """
    if not os.path.exists(bam_path + ".bai") or os.path.getmtime(bam_path + ".bai") < os.path.getmtime(bam_path):
        pysam.index(bam_path)

    rows = []
    with pysam.AlignmentFile(bam_path, "rb") as bam, pysam.FastaFile(ref_fasta) as fasta:
        for exon in exons.itertuples():
            ref_seq = fasta.fetch(exon.chrom, exon.start, exon.end).upper()
            for column in bam.pileup(exon.chrom, exon.start, exon.end, truncate=True):
                ref_base = ref_seq[column.reference_pos - exon.start]
                n_ref = n_nonref = 0
                q_ref = q_nonref = 0
                for pileupread in column.pileups:
                    if pileupread.is_del or pileupread.is_refskip:
                        continue
                    read = pileupread.alignment
                    base = read.query_sequence[pileupread.query_position]
                    qual = read.query_qualities[pileupread.query_position]
                    if base == ref_base:
                        n_ref += 1
                        q_ref += qual
                    else:
                        n_nonref += 1
                        q_nonref += qual
                depth = n_ref + n_nonref
                if depth == 0:
                    continue
                rows.append({
                    "sample": bam_id,
                    "chrom": exon.chrom,
                    "pos": column.reference_pos + 1,  # 1-based, as in the hotspots CSV
                    "exon": exon.exon,
                    "ref_allele": ref_base,
                    "read_count_ref_allele": n_ref,
                    "mean_qscore_ref_allele": q_ref / n_ref if n_ref else float("nan"),
                    "read_count_nonref_allele": n_nonref,
                    "mean_qscore_nonref_allele": q_nonref / n_nonref if n_nonref else float("nan"),
                    "depth": depth,
                    "vaf": n_nonref / depth,
                })
    print(f"Finished {bam_id}: {len(rows)} positions covered.", flush=True)
    return pd.DataFrame(rows)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Compute sequencing noise statistics at every position of the exons of a gene.",
        fromfile_prefix_chars="@"
    )
    parser.add_argument("--bam_dir", required=True, help="Directory containing BAM files.")
    parser.add_argument("--ref_panel", required=True, help="Path to the reference panel TSV (or CSV) file.")
    parser.add_argument("--exons_bed", required=True, help="BED file of exons, name column like TP53_Exon05.")
    parser.add_argument("--ref_fasta", required=True, help="Reference genome FASTA (indexed).")
    parser.add_argument("--gene", default="TP53", help="Gene whose exons are analysed (default: TP53).")
    parser.add_argument("--output_dir", help="Output directory (default: directory of the reference panel).")
    parser.add_argument("--bam_patterns", nargs="+", help="Templates for BAM filenames.")
    parser.add_argument("--bam_id_cols", nargs="+", help="Column names or indices to construct BAM ID.")
    parser.add_argument("--vaf_noise_lower_bound", type=float, default=0.05,
                        help="Keep only sample/position rows with a VAF below this value (default: 0.05).")
    parser.add_argument("--vaf_noise_upper_bound", type=float, default=0.08,
                        help="Rows with a VAF above this value and a mean non-reference base quality above "
                             "--qscore_threshold are logged separately as likely variants (default: 0.08).")
    parser.add_argument("--qscore_threshold", type=float, default=30,
                        help="Non-reference base quality used with --vaf_noise_upper_bound (default: 30).")
    parser.add_argument("--threads", type=int, default=len(os.sched_getaffinity(0)),
                        help="Number of samples processed in parallel (default: cores available to the job).")
    parser.add_argument("--log", help="Log file, a copy of the standard output "
                                      "(default: <gene>_exons_seq_noise_analysis.log in the output directory).")
    return parser.parse_args()


class Tee:
    """Write to the terminal and to a log file. The log is line-buffered and opened in append mode,
    so the lines printed by the worker processes are written to it too."""

    def __init__(self, stream, log_path):
        self.stream = stream
        self.log = open(log_path, "a", buffering=1)

    def write(self, text):
        self.stream.write(text)
        self.log.write(text)

    def flush(self):
        self.stream.flush()
        self.log.flush()


if __name__ == "__main__":
    args = parse_args()
    output_dir = args.output_dir or os.path.dirname(args.ref_panel)
    os.makedirs(output_dir, exist_ok=True)

    log_path = args.log or os.path.join(output_dir, f"{args.gene}_exons_seq_noise_analysis.log")
    open(log_path, "w").close()  # start a new log at each run
    sys.stdout = Tee(sys.stdout, log_path)
    print(f"Standard output also written to {log_path}\n")

    try:
        ref_samples = pd.read_csv(args.ref_panel, sep="\t").drop(columns=["type", "caller"]).drop_duplicates()
    except KeyError:
        # No "type"/"caller" header: the file has no header, every row is a sample (separator detected, tab or comma)
        ref_samples = pd.read_csv(args.ref_panel, sep=None, engine="python", header=None).drop_duplicates()
    print(f"Reference samples used:\n{ref_samples}\n")

    exons = load_exons(args.exons_bed, args.gene)
    print(f"Exons of {args.gene}:\n{exons}\n")

    sample_bams = find_sample_bams(
        ref_samples, args.bam_dir, args.bam_patterns or DEFAULT_BAM_PATTERNS, args.bam_id_cols
    )
    print(f"{len(sample_bams)} sample BAMs found, processed with {args.threads} processes.\n", flush=True)

    # One process per sample BAM
    per_sample = []
    with ProcessPoolExecutor(max_workers=args.threads) as pool:
        futures = {
            pool.submit(count_bases_in_exons, bam_id, bam_path, exons, args.ref_fasta): bam_id
            for bam_id, bam_path in sample_bams
        }
        for future in as_completed(futures):
            try:
                per_sample.append(future.result())
            except Exception as e:
                print(f"Skipping sample {futures[future]}: {e}", flush=True)

    if not per_sample:
        raise RuntimeError("No sample BAM could be processed.")

    bases = pd.concat(per_sample, ignore_index=True).sort_values(["chrom", "pos", "sample"])

    # Keep only sample/position rows with a VAF below the lower bound in the per-sample table and the noise statistics.
    # The excluded rows with a VAF above the upper bound and high-quality non-reference bases are logged,
    # as such rows very likely correspond to actual (nonsomatic) variants.
    below = bases["vaf"] < args.vaf_noise_lower_bound
    above = (bases["vaf"] > args.vaf_noise_upper_bound) & (bases["mean_qscore_nonref_allele"] > args.qscore_threshold)
    above_csv = os.path.join(output_dir, f"{args.gene}_exons_excluded_likely_variants.csv")
    bases[above].to_csv(above_csv, index=False)
    print(f"Kept in the per-sample table: {below.sum()} of {len(bases)} rows, below the lower bound. "
          f"{above.sum()} excluded rows are likely variants, listed in {above_csv}.")
    bases = bases[below]
    bases.to_csv(os.path.join(output_dir, f"{args.gene}_exons_bases_per_sample.csv"), index=False)

    # Noise statistics per position, over the rows kept in the per-sample table
    stats = (
        bases.groupby(["chrom", "pos", "exon", "ref_allele"])["vaf"]
        .agg(median_noise="median", sd_noise="std", nb_samples="count")
        .reset_index()
    )
    stats["threshold_8sd"] = stats["median_noise"] + 8 * stats["sd_noise"]
    stats = stats[["chrom", "pos", "exon", "ref_allele", "median_noise", "sd_noise", "threshold_8sd", "nb_samples"]]
    stats.to_csv(os.path.join(output_dir, f"{args.gene}_exons_noise_stats.csv"), index=False)
    print(f"Noise statistics for {len(stats)} positions written to {output_dir}.")

    # Positions with a high noise threshold
    top_noise = stats[stats["threshold_8sd"] > args.vaf_noise_lower_bound]
    top_noise_csv = os.path.join(output_dir, f"{args.gene}_exons_top_noise.csv")
    top_noise.to_csv(top_noise_csv, index=False)
    print(f"{len(top_noise)} positions with a median + 8 SD threshold above {args.vaf_noise_lower_bound}, "
          f"listed in {top_noise_csv}.")

