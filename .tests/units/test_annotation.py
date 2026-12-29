"""Unit tests for the artifact and background noise annotation scripts."""

import io
import os
import sys

import pytest
from pysam import VariantFile

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "workflow", "scripts"))

from artifact_and_homopolymer_annotation import add_artifact_annotation_data  # noqa: E402
from background_noise_annotation import add_background_annotation  # noqa: E402

VCF_HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr17,length=83257441>\n"
    '##FILTER=<ID=LowQual,Description="Low quality">\n'
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele frequency">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
)


def write_vcf(path, records):
    """records: (pos, ref, alt, filter, info, af)"""
    with open(path, "w") as vcf:
        vcf.write(VCF_HEADER)
        for pos, ref, alt, filt, info, af in records:
            vcf.write(f"chr17\t{pos}\t.\t{ref}\t{alt}\t.\t{filt}\t{info}\tGT:AF\t0/1:{af}\n")


def read_records(path):
    """Return {pos: (FILTER, {INFO key: value})} from the data lines of a VCF."""
    records = {}
    with open(path) as vcf:
        for line in vcf:
            if line.startswith("#"):
                continue
            col = line.rstrip("\n").split("\t")
            info = dict(field.split("=", 1) for field in col[7].split(";") if "=" in field)
            records[int(col[1])] = (col[6], info)
    return records


class TestArtifactAnnotation:
    ARTIFACTS = (
        "Chromosome\tpos\tvariant_type\tref\talt\tclairs_to\tmedian_MAF\tsd_MAF\tdeepsomatic\tmedian_MAF\tsd_MAF\n"
        "chr17\t100\tC>T\tC\tT\t10\t0.01\t0.005\t9\t0.02\t0.0\n"  # specific type
        "chr17\t200\tSNV\tG\tA\t5\t0.01\t0.01\t0\t0\t1000\n"  # generic type only
        "chr17\t300\tC>T\tC\tT\t8\t0.01\t0.005\t8\t0.01\t0.005\n"  # also a hotspot
    )

    @pytest.fixture
    def annotated(self, tmp_path):
        in_vcf = tmp_path / "in.vcf"
        write_vcf(
            in_vcf,
            [
                (100, "C", "T", "PASS", "DP=100", 0.03),  # in the table
                (200, "G", "A", ".", ".", 0.02),  # generic SNV row
                (300, "C", "T", "LowQual", ".", 0.05),  # hotspot, in the table, caller filter
                (400, "A", "G", "PASS", ".", 0.04),  # hotspot and manual artifact
                (500, "T", "TA", "PASS", ".", 0.01),  # unknown insertion
            ],
        )
        hotspots = tmp_path / "hotspots.tsv"
        hotspots.write_text("Chromosome\tpos\nchr17\t300\nchr17\t400\n")
        manual = tmp_path / "manual.tsv"
        manual.write_text("Chromosome\tpos\tref\talt\nchr17\t400\tA\tG\n")
        out_vcf = tmp_path / "out.vcf"
        add_artifact_annotation_data(str(in_vcf), io.StringIO(self.ARTIFACTS), str(hotspots), str(out_vcf), str(manual))
        return out_vcf

    def test_known_artifact(self, annotated):
        filt, info = read_records(annotated)[100]
        assert filt == "PASS"
        # observations per caller, then the panel size (highest observation count in the table)
        assert info["Artifact"] == "10,9,10"
        assert info["ArtifactMedian"] == "0.01,0.02"
        # |0.03 - 0.01| / 0.005 = 4; sd 0 with the median below the AF gives 1000
        nrsd = [float(x) for x in info["ArtifactNrSD"].split(",")]
        assert nrsd == pytest.approx([4.0, 1000])
        assert info["DP"] == "100"

    def test_generic_type_row(self, annotated):
        _, info = read_records(annotated)[200]
        assert info["Artifact"] == "5,0,10"
        nrsd = [float(x) for x in info["ArtifactNrSD"].split(",")]
        assert nrsd == pytest.approx([1.0, 1000])

    def test_hotspot_is_never_an_artifact(self, annotated):
        filt, info = read_records(annotated)[300]
        assert filt == "LowQual;Hotspot"
        assert not {"Artifact", "ArtifactMedian", "ArtifactNrSD"} & info.keys()

    def test_manual_artifact_wins_over_hotspot(self, annotated):
        filt, info = read_records(annotated)[400]
        assert filt == "Artifact_manual"
        assert info["Artifact"] == "0,0,10"

    def test_unknown_variant(self, annotated):
        filt, info = read_records(annotated)[500]
        assert filt == "PASS"
        assert info["Artifact"] == "0,0,10"
        assert info["ArtifactNrSD"] == "1000,1000"

    def test_output_header_is_valid(self, annotated):
        vcf = VariantFile(str(annotated))
        assert {"Artifact", "ArtifactMedian", "ArtifactNrSD"} <= set(vcf.header.info)
        assert {"Hotspot", "Artifact_manual"} <= set(vcf.header.filters)
        assert len(list(vcf)) == 5


class TestBackgroundAnnotation:
    @pytest.fixture
    def annotated(self, tmp_path):
        background = tmp_path / "noise.csv"
        background.write_text(
            "chrom,pos,exon,median_noise,sd_noise\n"
            "chr17,100,TP53_Exon5,0.001,0.0005\n"
            "chr17,200,TP53_Exon5,0.002,0\n"
            "chr17,300,TP53_Exon5,0.001,0\n"
        )
        in_vcf = tmp_path / "in.vcf"
        write_vcf(
            in_vcf,
            [
                (100, "C", "T", "PASS", "DP=100", 0.003),
                (200, "G", "A", "PASS", ".", 0.001),
                (300, "C", "T", "PASS", ".", 0.01),
                (999, "A", "G", "PASS", ".", 0.2),  # not in the background table
            ],
        )
        out_vcf = tmp_path / "out.vcf"
        add_background_annotation(str(in_vcf), str(background), str(out_vcf))
        return out_vcf

    def test_values(self, annotated):
        records = {rec.pos: rec for rec in VariantFile(str(annotated))}
        assert records[100].info["NoiseMedian"] == pytest.approx(0.001)
        assert records[100].info["PositionNrSD"] == pytest.approx(4.0)  # (0.003 - 0.001) / 0.0005
        assert records[100].info["DP"] == 100  # existing INFO kept
        assert records[200].info["PositionNrSD"] == 0.0  # sd 0, AF at or below the median
        assert records[300].info["PositionNrSD"] == 1000.0  # sd 0, AF above the median

    def test_position_outside_table_gets_missing_values(self, annotated):
        _, info = read_records(annotated)[999]
        assert info == {"NoiseMedian": ".", "PositionNrSD": "."}
        record = [rec for rec in VariantFile(str(annotated)) if rec.pos == 999][0]
        assert record.info["NoiseMedian"] is None
        assert record.info["PositionNrSD"] is None
