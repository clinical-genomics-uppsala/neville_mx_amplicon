"""Annotate a VCF with the background noise of the panel at each variant position.

The background noise table is the per-position statistics written by
tp53_exons_seq_noise_analysis.py (<gene>_exons_noise_stats.csv): a CSV with
at least the columns chrom, pos, median_noise and sd_noise.

For each variant whose chromosome and position are in the table, two INFO
fields are added:
    NoiseMedian: median background VAF at the position in the panel.
    PositionNrSD: number of standard deviations the variant AF lies above the
        panel median, (AF - median) / sd. It is negative when the AF is below
        the median. When sd is 0, it is 0 if the AF is at or below the median
        and 1000 otherwise.
Every variant gets both fields: at positions missing from the table (e.g.
outside the TP53 exons) their values are missing (NoiseMedian=.;PositionNrSD=.),
which pysam returns as None.

The AF used is read from the FORMAT ``AF`` field of the first sample. Variants
are matched on chromosome and position only (also for indels).

Inputs (snakemake.input):
    vcf: uncompressed VCF to annotate.
    background: background noise CSV.

Output (snakemake.output):
    vcf: annotated VCF with NoiseMedian and PositionNrSD declared in the header.
"""

import pandas as pd
from pysam import VariantFile


def add_background_annotation(in_vcf_filename, background_filename, out_vcf_filename):
    background = pd.read_csv(background_filename, dtype={"chrom": str, "pos": str})
    background_dict = {
        (chrom, pos): (float(median), float(sd))
        for chrom, pos, median, sd in background[["chrom", "pos", "median_noise", "sd_noise"]].itertuples(index=False)
    }

    in_vcf = VariantFile(in_vcf_filename)
    new_header = in_vcf.header
    new_header.info.add("NoiseMedian", "1", "Float", "Median background VAF at the position in the panel")
    new_header.info.add(
        "PositionNrSD", "1", "Float", "Number of standard deviations of the AF above the panel median at the position"
    )
    out_vcf = VariantFile(out_vcf_filename, "w", header=new_header)
    out_vcf.close()
    in_vcf.close()

    with open(in_vcf_filename) as in_vcf, open(out_vcf_filename, "a") as out_vcf:
        for line in in_vcf:
            if line.startswith("#"):
                continue
            lline = line.rstrip("\n").split("\t")
            key = (lline[0], lline[1])
            if key in background_dict:
                median, sd = background_dict[key]
                format_list = lline[8].split(":")
                format_data = lline[9].split(":")
                af = float(format_data[format_list.index("AF")].split(",")[0])
                if sd == 0:
                    nrsd = 0.0 if af <= median else 1000.0
                else:
                    nrsd = (af - median) / sd
                annotation = f"NoiseMedian={median:.6g};PositionNrSD={nrsd:.4g}"
            else:
                # No background noise at the position (e.g. outside the TP53 exons): missing values
                annotation = "NoiseMedian=.;PositionNrSD=."
            lline[7] = annotation if lline[7] == "." else annotation + ";" + lline[7]
            out_vcf.write("\t".join(lline) + "\n")


if __name__ == "__main__":
    add_background_annotation(
        snakemake.input.vcf,
        snakemake.input.background,
        snakemake.output.vcf,
    )
