"""
Plot the sequencing noise per position computed by tp53_exons_seq_noise_analysis.py:
the median VAF over the reference samples (line with markers) and the median ± SD envelope,
the exons side by side in genomic order, with a small gap between them.

Positions whose envelope goes above --ymax (e.g. a common germline SNP, or a real variant in one
reference sample) are drawn clipped at the top of the plot and labelled with their values.
Peaks whose median VAF is above --label_above are labelled with their genomic position,
and their rows of the statistics CSV are written next to the plot, to <plot name>_peaks.csv.
With --bases_csv, the per-sample rows at those peaks are also written, to <plot name>_peaks_per_sample.csv.

Usage:
```bash
python workflow/scripts/plot_tp53_exons_noise.py --stats_csv <gene>_exons_noise_stats.csv [--ymax 5] [--label_above 2] \
    [--bases_csv <gene>_exons_bases_per_sample.csv] [--out plot.png]
# or with the arguments in a file (blank lines ignored, "--opt value" allowed on one line, no spaces in paths):
python workflow/scripts/plot_tp53_exons_noise.py @workflow/scripts/plot_tp53_exons_noise_args.txt
```
"""

import argparse
import os
import sys

import matplotlib.pyplot as plt
import pandas as pd

GAP = 15  # blank positions drawn between two exons


def parse_args():
    parser = argparse.ArgumentParser(
        description="Plot the noise (median VAF ± SD) per position in the exons.",
        fromfile_prefix_chars="@"
    )
    # Args file: split each line on whitespace ("--opt value" on one line works), skip blank lines
    parser.convert_arg_line_to_args = lambda line: line.split()
    parser.add_argument("--stats_csv", required=True, help="CSV written by tp53_exons_seq_noise_analysis.py.")
    parser.add_argument("--ymax", type=float, default=5.0, help="Top of the VAF axis, in percent (default: 5).")
    parser.add_argument("--label_above", type=float, default=2.0,
                        help="Label with their genomic position the peaks whose median VAF is above this value, "
                             "in percent (default: 2).")
    parser.add_argument("--bases_csv",
                        help="<gene>_exons_bases_per_sample.csv written by tp53_exons_seq_noise_analysis.py. "
                             "If given, its rows at the labelled peaks are written to <plot name>_peaks_per_sample.csv.")
    parser.add_argument("--out", help="Output image (default: next to the CSV, same name, .png).")
    parser.add_argument("--log", help="Log file, a copy of the standard output (default: <plot name>.log).")
    return parser.parse_args()


class Tee:
    """Write to the terminal and to a log file."""

    def __init__(self, stream, log_path):
        self.stream = stream
        self.log = open(log_path, "w", buffering=1)

    def write(self, text):
        self.stream.write(text)
        self.log.write(text)

    def flush(self):
        self.stream.flush()
        self.log.flush()


if __name__ == "__main__":
    args = parse_args()
    out = args.out or os.path.splitext(args.stats_csv)[0] + ".png"
    log_path = args.log or os.path.splitext(out)[0] + ".log"
    sys.stdout = Tee(sys.stdout, log_path)
    print(f"Standard output also written to {log_path}")

    stats = pd.read_csv(args.stats_csv).sort_values(["chrom", "pos"]).reset_index(drop=True)
    stats["median_pct"] = 100 * stats["median_noise"]
    stats["sd_pct"] = 100 * stats["sd_noise"]

    # x: positions in genomic order, exons next to each other with a gap in between
    exon_start = stats["exon"] != stats["exon"].shift()
    stats["x"] = stats.index + GAP * exon_start.cumsum()

    fig, ax = plt.subplots(figsize=(28, 6))
    colors = ["#2e6f8e", "#b7791f"]
    for i, (exon, df) in enumerate(stats.groupby("exon", sort=False)):
        c = colors[i % 2]
        low = (df["median_pct"] - df["sd_pct"]).clip(lower=0)
        high = df["median_pct"] + df["sd_pct"]
        ax.fill_between(df["x"], low, high, color=c, alpha=0.15, linewidth=0)
        ax.plot(df["x"], high, color=c, linewidth=0.6, linestyle="--")
        ax.plot(df["x"], low, color=c, linewidth=0.6, linestyle="--")
        ax.plot(df["x"], df["median_pct"], color=c, linewidth=0.8, marker="o", markersize=2)
        ax.text(df["x"].mean(), args.ymax * 1.01, exon.split("_", 1)[-1],
                ha="center", va="bottom", fontsize=9, color=c)

    # Positions out of the axis: marker at the top and label with the values
    off = stats[stats["median_pct"] + stats["sd_pct"] > args.ymax]
    for row in off.itertuples():
        ax.plot(row.x, args.ymax * 0.98, marker="v", color="#e3120b", markersize=6)
        ax.annotate(f"{row.chrom}:{row.pos}\nmedian {row.median_pct:.1f}%, SD {row.sd_pct:.1f}%",
                    (row.x, args.ymax * 0.98), xytext=(4, -4), textcoords="offset points",
                    ha="left", va="top", fontsize=7, color="#e3120b")

    # Peaks within the axis above --label_above: label with the genomic position
    peaks = stats[(stats["median_pct"] > args.label_above) & (stats["median_pct"] + stats["sd_pct"] <= args.ymax)]
    for row in peaks.itertuples():
        ax.annotate(f"{row.chrom}:{row.pos}", (row.x, row.median_pct + row.sd_pct), xytext=(0, 4),
                    textcoords="offset points", ha="center", va="bottom", fontsize=7)
    peaks_csv = os.path.splitext(out)[0] + "_peaks.csv"
    peaks.drop(columns=["median_pct", "sd_pct", "x"]).to_csv(peaks_csv, index=False)
    print(f"{len(peaks)} labelled peaks written to {peaks_csv}")
    if args.bases_csv:
        bases = pd.read_csv(args.bases_csv)
        peak_bases = bases.merge(peaks[["chrom", "pos"]], on=["chrom", "pos"])
        peak_bases_csv = os.path.splitext(out)[0] + "_peaks_per_sample.csv"
        peak_bases.to_csv(peak_bases_csv, index=False)
        print(f"{len(peak_bases)} per-sample rows of the peaks written to {peak_bases_csv}")

    gene = stats["exon"].iloc[0].split("_", 1)[0]
    ax.set_ylim(0, args.ymax)
    ax.set_xlim(stats["x"].min() - GAP, stats["x"].max() + GAP)
    ax.set_ylabel("VAF of non-reference bases (%)")
    ax.set_xlabel(f"Position in the {gene} exons, genomic order ({stats['chrom'].iloc[0]})")
    # Exon first position, then every 50 bp unless too close to the exon start (overlapping labels)
    first_pos = stats.groupby("exon")["pos"].transform("min")
    ticks = stats[exon_start | ((stats["pos"] % 50 == 0) & (stats["pos"] - first_pos > 10))]
    ax.set_xticks(ticks["x"])
    ax.set_xticklabels(ticks["pos"], rotation=90, fontsize=6)
    ax.set_title(f"Sequencing noise in the {gene} exons: median VAF over {stats['nb_samples'].max()} "
                 f"reference samples, envelope median ± SD", loc="left", y=1.05)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    print(f"Plot written to {out}")
