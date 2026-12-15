__author__ = "Camille Clouard"
__copyright__ = "Copyright 2026, Camille Clouard"
__email__ = "camille.clouard@scilifelab.uu.se"
__license__ = "GPL3"

"""
This script estimates the sequencing noise in reads in a BAM file for a selection of known hotspot variants.
That is, given the genomic position of a hotspot mutation, the script will count how many reads carry the reference allele
or the alternative allele in that position,  and compute the variant allele frequency (VAF) for the alternative allele.

Columns in the input CSV file with the genomic positions of hotspot mutations should include:
- Sample: A sample to exclude at this position, as it carries the hotspot mutation (e.g., Sample1, Sample2, etc.).
  Can be left empty when no sample is to be excluded at the position,
- Gene: The gene where the genomic position is located (e.g., TP53, NPM1, etc.),
- Position: The genomic position of the hotspot (e.g., chr1:12345),
- Transcript: The transcript associated with the gene (e.g., ENST00000269305),
- Protein_change: The protein change associated with the hotspot (e.g., p.R175H),
- Ref_allele: The reference allele at the genomic position (e.g., G).
All the hotspot positions to be analyzed must be in this file, even if no sample to exclude is given for them:
only the positions listed in the file are analyzed.

Usage:
```bash
python workflow/scripts/hotspots_seq_noise_analysis.py @workflow/scripts/hotspots_seq_noise_analysis_args.txt
```
"""

import os
import re
import sys
import pysam
import json
import argparse
import pandas as pd
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, Any, List

DEFAULT_BAM_PATTERNS = [
    "{bam_id}_T_reads.ont_adapt_trim.filtered.aligned.sorted.soft-clipped.bam",
    "{bam_id}_T.ont_reads.filtered.aligned.sorted.soft-clipped.bam"
]


def load_hotspots_metadata(hspt_csv_path: str) -> Dict[str, Any]:
    """
    Load the metadata about the hotspots from the provided CSV file and return it as a dictionary.
    The CSV file is expected to have the following columns: "Position", "Gene", "Transcript", "Protein_change", "Ref_allele".
    The returned dictionary will have the genomic position as keys and a dictionary of metadata as values.

    Parameters
    ----------
    hspt_csv_path : str
        Path to the CSV file containing the hotspots metadata.

    Returns
    -------
    Dict[str, Any]
        A dictionary where keys are genomic positions (e.g. "chr13:32310000")
        and values are dictionaries containing the metadata for that hotspot,
        including:
        - "gene": gene name
        - "transcripts": comma-separated list of transcripts affected by the hotspot mutation
        - "protein_changes": comma-separated list of protein changes associated with the hotspot mutation
        - "ref_allele": reference allele at the hotspot position
    """
    df = pd.read_csv(hspt_csv_path, sep=",")
    required = {"Position", "Gene", "Transcript", "Protein_change", "Ref_allele"}
    if not required.issubset(df.columns):
        missing = required - set(df.columns)
        raise ValueError(f"Missing required columns: {missing}")

    agg = (
        df.groupby(["Position", "Gene"])
        .agg({
            "Transcript": lambda s: sorted({str(x) for x in s.dropna()}),
            "Protein_change": lambda s: sorted({str(x) for x in s.dropna()}),
            "Ref_allele": lambda s: sorted({str(x) for x in s.dropna()})
        })
        .reset_index()
    )

    result: Dict[str, Any] = {}
    for pos, group in agg.groupby("Position"):
        entries: List[Dict[str, Any]] = []
        for _, row in group.iterrows():
            entries.append({
                "gene": row["Gene"],
                "transcripts": ','.join(row["Transcript"]),
                "protein_changes": ','.join(row["Protein_change"]),
                "ref_allele": ','.join(row["Ref_allele"])
            })
        result[pos] = entries[0] if len(entries) == 1 else entries

    return result


def get_read_bases_at_position(bam_path, chrom, pos) -> List[tuple]:
    """
    Return a list of tuples for each read covering a genomic position.

    Parameters
    ----------
    bam_path : str
        Path to an indexed BAM file.
    chrom : str
        Reference contig name (e.g. `chr13` or `13`).
    pos : int
        1-based genomic coordinate.

    Returns
    -------
    List[Tuple[str, str, int]]
        A list of `(read_id, base, q_score)` for each read that covers the
        specified position and has a base (i.e. not a deletion or ref-skip).
        `q_score` may be `None` if base qualities are not available.

    Notes
    -----
    This function uses `pysam.AlignmentFile.pileup` which operates on 0-based
    coordinates internally; the provided 1-based `pos` is converted accordingly.
    """
    results = []
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for pileupcolumn in bam.pileup(chrom, pos-1, pos, truncate=True):
            if pileupcolumn.pos == pos-1:
                for pileupread in pileupcolumn.pileups:
                    if not pileupread.is_del and not pileupread.is_refskip:
                        read = pileupread.alignment
                        base = read.query_sequence[pileupread.query_position]
                        q_score = read.query_qualities[pileupread.query_position]
                        results.append((read.query_name, base, q_score))
    return results


def write_reads_covering_positions(input_bam, output_bam, chrom, pos) -> None:
    """
    Write reads from `input_bam` that cover the genomic coordinate `chrom:pos` (1-based)
    into `output_bam`.

    Parameters
    ----------
    input_bam : str
        Path to the input BAM file.
    output_bam : str
        Path to the output BAM file to create.
    chrom : str
        Chromosome name (e.g. `chr13`).
    pos : int
        1-based genomic position to filter reads by.

    Notes
    -----
    The function performs a pileup at the specified position to collect read names
    that cover the base, then writes the
    full reads with those names to `output_bam`. The output BAM will be created
    using the input BAM as a template.
    """
    with pysam.AlignmentFile(input_bam, "rb") as bam:
        reads_pos = set()
        for pileupcolumn in bam.pileup(chrom, pos-1, pos, truncate=True):
            if pileupcolumn.pos == pos-1:
                for pileupread in pileupcolumn.pileups:
                    if not pileupread.is_del and not pileupread.is_refskip:
                        reads_pos.add(pileupread.alignment.query_name)
        bam.reset()
        with pysam.AlignmentFile(output_bam, "wb", template=bam) as out_bam:
            for read in bam.fetch(chrom):
                if read.query_name in reads_pos:
                    out_bam.write(read)


def analyze_hotspot_noise_for_coordinate(
    coord,
    samples_out,
    ref_samples,
    df_hspt,
    bam_dir,
    output_dir,
    bam_patterns=None,
    sample_id_col=None,
    bam_id_cols=None
):
    """
    Extract reads and compute sequencing noise statistics for a single coordinate.

    Parameters
    ----------
    coord : str
        Genomic coordinate, e.g. 'chr13:28018505'.
    samples_out : list of str
        Samples to exclude.
    ref_samples : pd.DataFrame
        DataFrame of reference samples.
    df_hspt : pd.DataFrame
        DataFrame containing hotspot metadata.
    bam_dir : str
        Directory containing BAM files.
    output_dir : str
        Directory to write output files.
    bam_patterns : list of str, optional
        Templates for BAM filenames (default: DEFAULT_BAM_PATTERNS).
    sample_id_col : str or int, optional
        Column name or index in ref_samples for sample ID check.
    bam_id_cols : list of str or int, optional
        Column names or indices to construct BAM ID.

    Returns
    -------
    tuple
        - Dictionary of bases summaries (dict of counts, qscores, depth, VAF) for each processed sample.
        - Dictionary of noise statistics for the coordinate, or None if no sample was processed.
          Returned rather than written to a shared dict, so the function can run in a separate process.
    """
    bam_patterns = bam_patterns or DEFAULT_BAM_PATTERNS
    bam_files = set(os.listdir(bam_dir))

    chrom, pos = coord.split(":")[0], int(coord.split(":")[1])
    ref_allele = df_hspt[df_hspt['Position'] == coord]["Ref_allele"].drop_duplicates().values[0]
    print(f"Processing hotspot {coord}: {samples_out} will be excluded from the analysis.\n")

    def column(ref_sample, col):
        """Value of a column of ref_samples, given by index (e.g. "0") or by name."""
        return ref_sample[int(col) + 1] if str(col).isdigit() else getattr(ref_sample, col)

    coord_bases_table = {}
    for ref_sample in ref_samples.itertuples():
        if bam_id_cols is None:
            bam_id = '_'.join(str(val) for val in ref_sample[1:])
        else:
            bam_id = '_'.join(str(column(ref_sample, col)) for col in bam_id_cols)

        if sample_id_col is None:
            sample_id = ref_sample[2] if len(ref_sample) > 2 else ref_sample[1]
        else:
            sample_id = column(ref_sample, sample_id_col)

        bam = next((b for b in (p.format(bam_id=bam_id) for p in bam_patterns) if b in bam_files), None)
        if bam is None:
            continue

        if str(sample_id) in samples_out:
            print(f"Skipping sample {bam_id} for hotspot {coord} since the sample has a hotspot mutation.\n")
            continue

        sample_bam = os.path.join(bam_dir, bam)
        # indexed once in the main process, before the parallel runs
        if not os.path.exists(sample_bam + ".bai"):
            print(f"No index for {sample_bam}, skipping it.")
            continue

        bam_pos = os.path.join(output_dir, bam.replace(".bam", f".hotspot_{coord}.bam"))
        if not os.path.exists(bam_pos):
            print(f"Extracting reads covering {coord} from {sample_bam}.\nWriting them to {bam_pos}.\n")
            write_reads_covering_positions(sample_bam, bam_pos, chrom, pos)
            pysam.index(bam_pos)

        print(f"Extracting bases in reads in position {coord} from {bam_pos}.\n")
        bases_in_reads = pd.DataFrame(
            get_read_bases_at_position(bam_pos, chrom, pos),
            columns=["read_id", "base", "qscore"]
        )
        bases_in_reads.to_csv(os.path.join(output_dir, f"{bam_id}_{coord}_bases.csv"), index=False)
        if bases_in_reads.empty:
            continue

        is_ref = bases_in_reads["base"] == ref_allele
        n_ref, n_nonref = int(is_ref.sum()), int((~is_ref).sum())
        bases_summary = {
            "read_count_ref_allele": n_ref,
            "mean_qscore_ref_allele": float(bases_in_reads.loc[is_ref, "qscore"].mean()) if n_ref else 0,
            "read_count_nonref_allele": n_nonref,
            "mean_qscore_nonref_allele": float(bases_in_reads.loc[~is_ref, "qscore"].mean()) if n_nonref else float("nan"),
            "depth": n_ref + n_nonref,
            "vaf": n_nonref / (n_ref + n_nonref),
        }
        coord_bases_table[bam_id] = bases_summary
        print(f"Summary stats of bases at {coord} for sample {bam_id}:\n{bases_summary}\n")

    print(f"Finished processing hotspot {coord}.\n")

    noise_stats = None
    if coord_bases_table:
        bases_table_df_coord = pd.DataFrame.from_dict(coord_bases_table, orient="index")
        bases_table_df_coord.to_csv(os.path.join(output_dir, f"hotspots_bases_summary_{coord}.csv"), index=True)
        print(f"Summary of bases at hotspot {coord} for all samples:\n{bases_table_df_coord}\n")

        vaf = bases_table_df_coord['vaf']
        noise_stats = {
            "median_noise": float(vaf.median()),
            "sd_noise": float(vaf.std()),
            "threshold_8sd": float(vaf.median() + 8 * vaf.std()),
            "nb_samples": int(vaf.notna().sum())
        }
        print(f"Noise statistics for {coord}:\n{json.dumps(noise_stats, indent=4)}\n")

    return coord_bases_table, noise_stats


def parse_args():
    parser = argparse.ArgumentParser(
        description="Extract reads and compute sequencing noise statistics for hotspots.",
        fromfile_prefix_chars='@'
    )
    parser.add_argument("--bam_dir", required=True, help="Directory containing BAM files.")
    parser.add_argument("--hspt_csv", required=True, help="Path to the Hotspots CSV file. All the hotspot positions to be analyzed "
                                           "must be in this file, even if no sample to exclude is given for them "
                                           "(empty Sample cell).")
    parser.add_argument("--ref_panel", required=True, help="Path to the reference panel CSV file.")
    parser.add_argument("--bam_patterns", nargs="+", help="Templates for BAM filenames.")
    parser.add_argument("--sample_id_col", help="Column name or index in ref_samples for sample ID check.")
    parser.add_argument("--bam_id_cols", nargs="+", help="Column names or indices to construct BAM ID.")
    parser.add_argument("--threads", type=int, default=os.cpu_count(),
                        help="Number of hotspot positions processed in parallel (default: all cores).")
    parser.add_argument("--log", help="Log file, a copy of the standard output "
                                      "(default: hotspots_seq_noise_analysis.log next to the reference panel).")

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
    bam_dir, hspt_csv, ref_panel = args.bam_dir, args.hspt_csv, args.ref_panel

    log_path = args.log or os.path.join(os.path.dirname(ref_panel), "hotspots_seq_noise_analysis.log")
    open(log_path, "w").close()  # start a new log at each run
    sys.stdout = Tee(sys.stdout, log_path)
    print(f"Standard output also written to {log_path}\n")

    # The panel has no header, every row is a sample (separator detected, tab or comma)
    ref_samples = pd.read_csv(ref_panel, sep=None, engine="python", header=None).drop_duplicates()
    print(f"Reference samples used: {ref_samples}\n")

    df_hspt = pd.read_csv(hspt_csv, sep=",")
    # One entry per hotspot position; the list is empty when no sample is given for the position (empty Sample cell)
    exclude_samples = (
        df_hspt.groupby("Position")["Sample"].apply(lambda s: s.dropna().astype(str).str.strip().loc[lambda x: x != ""].tolist())
        .to_dict()
    )
    print(f"Samples to exclude for each hotspot based on the presence of the hotspot mutation:\n{exclude_samples}\n")

    hspt_info = load_hotspots_metadata(hspt_csv)
    print(f"Information about each hotspot:\n{json.dumps(hspt_info, indent=4)}\n")

    # Index the BAMs once here: several positions read the same BAM in parallel.
    # Only the BAMs matching the patterns, the others (e.g. unsorted) cannot be indexed and are not used.
    bam_regexes = [
        re.compile(re.escape(p).replace(re.escape("{bam_id}"), ".+") + "$")
        for p in (args.bam_patterns or DEFAULT_BAM_PATTERNS)
    ]
    for bam in os.listdir(bam_dir):
        if any(r.match(bam) for r in bam_regexes):
            try:
                pysam.index(os.path.join(bam_dir, bam))
            except Exception as e:
                print(f"Could not index {bam}: {e}")

    output_dir = os.path.dirname(ref_panel)

    # One process per hotspot position
    with ProcessPoolExecutor(max_workers=args.threads) as pool:
        futures = {
            pool.submit(
                analyze_hotspot_noise_for_coordinate,
                coord=coord,
                samples_out=samples_out,
                ref_samples=ref_samples,
                df_hspt=df_hspt,
                bam_dir=bam_dir,
                output_dir=output_dir,
                bam_patterns=args.bam_patterns,
                sample_id_col=args.sample_id_col,
                bam_id_cols=args.bam_id_cols
            ): coord
            for coord, samples_out in exclude_samples.items()
        }
        for future in as_completed(futures):
            coord = futures[future]
            _, noise_stats = future.result()
            if noise_stats is not None:
                hspt_info[coord].update(noise_stats)

    df_hspt_stats = pd.DataFrame.from_dict(hspt_info, orient="index")
    df_hspt_stats.index.rename("genomic_position_hg38", inplace=True)
    df_hspt_stats.to_csv(os.path.join(output_dir, "hotspots_info_with_noise_stats.csv"), index=True)
    print(f"Finished processing all {len(exclude_samples)} hotspots.\n")

