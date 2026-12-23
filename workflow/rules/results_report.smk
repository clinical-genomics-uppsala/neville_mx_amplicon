__author__ = "Camille Clouard"
__copyright__ = "Copyright 2025, Camille Clouard"
__email__ = "camille.clouard@scilifelab.uu.se"
__license__ = "GPL-3"

import os.path

from snakemake.logging import logger

logger.info(f"\n{workflow.snakefile} is being parsed")


rule results_report_xlsx:
    input:
        vcf_snv_indels="snv_indels/bcbio_variation_recall_ensemble/{experiment}_{sample}_{type}.ensembled.artifact_annotated.background_annotated.filter.somatic_soft.vcf.gz",
        vcf_snv_indels_tbi="snv_indels/bcbio_variation_recall_ensemble/{experiment}_{sample}_{type}.ensembled.artifact_annotated.background_annotated.filter.somatic_soft.vcf.gz.tbi",
        vcf_cnv_svs="cnv_sv/sniffles2/{experiment}_{sample}_{type}_reads.ont_adapt_trim.filtered.aligned.sorted.soft-clipped.sniffles2.bcftools_view.vep_annotated.vcf.gz",
        vcf_cnv_svs_tbi="cnv_sv/sniffles2/{experiment}_{sample}_{type}_reads.ont_adapt_trim.filtered.aligned.sorted.soft-clipped.sniffles2.bcftools_view.vep_annotated.vcf.gz.tbi",
        bedfile=os.path.join(config["bed_files"], "amplicons.bed"),
        deepsomatic_bed=config["snv_indels_svs_deepsomatic"]["bed_file"],
        vardict_bed=config["vardict"]["bed_file"],
        mosdepth_summary="results/mosdepth/{experiment}_{sample}_{type}_amplicons.mosdepth.summary.txt",
        mosdepth_exons="results/mosdepth_bed_per_exon/{experiment}_{sample}_{type}.regions.bed.gz",
        mosdepth_regions="results/mosdepth/{experiment}_{sample}_{type}_amplicons.regions.bed.gz",
        csv_counts="results/mosdepth/{experiment}_{sample}_{type}_coverage_per_amplicon.csv",
        pool_counts=expand(
            "results/mosdepth/{{experiment}}_{{sample}}_{{type}}_yield_pool_{pooln}.csv", pooln=config["pools"].keys()
        ),
        # yield_plot="results/mosdepth/timestep_coverage_images/{experiment}_{sample}_{type}_cumsum_coverage_per_amplicon.png",
    output:
        xlsx="reports/xlsx/{experiment}_{sample}_{type}.xlsx",
    params:
        sample=lambda wildcards: wildcards.sample,
        sample_type=lambda wildcards: wildcards.type,
        sequenceid=config["runfolder"],
        pipeline_version=f"{pipeline_version[pipeline_name]['version']} (commit {pipeline_version[pipeline_name]['commit_id'][:7]})",
        ref=config["reference"]["fasta"],
        amplicons=config["amplicons"],
        extra_regions=config["extra_regions"],
        artifact=config["reference"]["artifacts"],
        # background=config["reference"]["background"],
        # artifact_indel=config["reference"]["artifacts_indel"],
        filter_somatic_soft=config["filter_vcf"]["somatic_soft"],
        filter_somatic_hard=config["filter_vcf"]["somatic_hard"],
    log:
        "reports/xlsx/{experiment}_{sample}_{type}.xlsx.log",
    benchmark:
        repeat(
            "reports/xlsx/{experiment}_{sample}_{type}.xlsx.benchmark.tsv",
            config.get("results_report_xlsx", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("results_report_xlsx", {}).get("threads", config["default_resources"]["threads"])
    resources:
        mem_mb=config.get("results_report_xlsx", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("results_report_xlsx", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("results_report_xlsx", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("results_report_xlsx", {}).get("threads", config["default_resources"]["threads"]),
        time=config.get("results_report_xlsx", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("results_report_xlsx", {}).get("container", config["default_container"])
    message:
        "{rule}: summarize results into {output.xlsx}."
    script:
        "../scripts/results_report_xlsx.py"


rule results_report_copy_bed:
    input:
        [bed_file for bed_file in [config[caller]["bed_file"] for caller in ["snv_indels_svs_deepsomatic", "vardict"]]]
        + [os.path.join(config["bed_files"], "amplicons.bed")],
    output:
        outdir=directory("bedfiles"),
    log:
        "logs/copy_bed.log",
    resources:
        partition=config.get("results_report_copy_bed", {}).get("partition", config["default_resources"]["partition"]),
        time=config.get("results_report_copy_bed", {}).get("time", config["default_resources"]["time"]),
        threads=config.get("results_report_copy_bed", {}).get("threads", config["default_resources"]["threads"]),
        mem_mb=config.get("results_report_copy_bed", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("results_report_copy_bed", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
    container:
        config.get("results_report_copy_bed", {}).get("container", config["default_container"])
    message:
        """
        {rule}: Copy the different BED files used in the analysis.
        """
    shell:
        """
        mkdir -p bedfiles
        for bed in {input}
        do
            echo $( basename $bed )
            cp $bed {output.outdir}/$( basename $bed ) 2>> {log}
        done
        """
