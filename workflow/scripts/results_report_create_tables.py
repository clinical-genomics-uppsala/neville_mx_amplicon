#!/bin/python3

from pysam import VariantFile


# VEP fields in list to get index
def index_vep(variantfile):
    csq_index = []
    for x in variantfile.header.records:
        if "CSQ" in str(x):
            csq_index = str(x).split("Format: ")[1].strip().strip('">').split("|")
    return csq_index


# Extract table columns from vcf records
def extract_vcf_values(record, csq_index):
    return_dict = {}
    csq = record.info["CSQ"][0].split("|")
    variant = record.samples.values()[0]

    try:
        return_dict["callers"] = ";".join(record.info["CALLERS"])
        caller = record.info["CALLERS"][0]
    except KeyError:
        return_dict["callers"] = "Sniffles2"
        caller = "Sniffles2"

    print("\n-------------------CALLER:", caller)

    if caller == "vardict":
        try:
            return_dict["af"] = float(record.info["AF"][0])
        except KeyError:
            return_dict["af"] = int(record.samples.values()[0].get("AD")[1]) / sum(record.samples.values()[0].get("AD"))

        return_dict["dp"] = record.samples.values()[0]["DP"]

    elif caller in ["clairs_to", "deepsomatic"]:
        try:
            return_dict["af"] = float(record.samples.values()[0].get("AF")[0])
        except KeyError:
            return_dict["af"] = 999.0

        return_dict["dp"] = record.samples.values()[0]["DP"]

    else:  # Sniffles2
        covs = [int(c) for c in record.info.get("COVERAGE", ()) if c is not None]
        dp = sum(covs) / len(covs) if covs else 0
        try:
            return_dict["af"] = float(record.info["VAF"])
        except KeyError:
            return_dict["af"] = int(record.info["SUPPORT"]) / dp if dp else 999.0
        return_dict["dp"] = dp

    try:
        return_dict["svlen"] = int(record.info["SVLEN"])
    except KeyError:
        pass

    try:
        return_dict["artifact_callers"] = (
            str(record.info["Artifact"])
            .replace("(", "")
            .replace(")", "")
            .replace(", ", ";")
            .replace("'", "")
        )
        if type(record.info["ArtifactMedian"]) == str:
            return_dict["artifact_median"] = str(round(float(record.info["ArtifactMedian"]), 3))
        else:
            return_dict["artifact_median"] = ";".join([str(round(float(x), 3)) for x in record.info["ArtifactMedian"]])
        return_dict["artifact_nr_sd"] = (str(record.info["ArtifactNrSD"])
                                         .replace("(", "")
                                         .replace(")", "")
                                         .replace(", ", ";"))
    except KeyError:
        pass

    # NoiseMedian and PositionNrSD are "." (None) outside the background noise table, absent in SV VCFs
    for key, info_field in (("background_median", "NoiseMedian"), ("background_nr_sd", "PositionNrSD")):
        try:
            value = record.info[info_field]
        except KeyError:
            value = None
        return_dict[key] = "" if value is None else float(f"{value:.6g}")  # VCF floats are single precision

    print("Variant, return_dict:", variant, return_dict)

    return_dict["gene"] = csq[csq_index.index("SYMBOL")]
    return_dict["transcript"] = csq[csq_index.index("HGVSc")].split(":")[0]

    if len(csq[csq_index.index("HGVSc")].split(":")) > 1:
        return_dict["coding_name"] = csq[csq_index.index("HGVSc")].split(":")[1]
    else:
        return_dict["coding_name"] = ""
    return_dict["ensp"] = csq[csq_index.index("HGVSp")]
    return_dict["consequence"] = csq[csq_index.index("Consequence")]

    existing = csq[csq_index.index("Existing_variation")].split("&")
    cosmic_list = [cosmic for cosmic in existing if cosmic.startswith("CO")]
    if len(cosmic_list) == 0:
        return_dict["cosmic"] = ""
    else:
        return_dict["cosmic"] = ", ".join(cosmic_list)

    return_dict["clinical"] = csq[csq_index.index("CLIN_SIG")]

    rs_list = [rs for rs in existing if rs.startswith("rs")]
    if len(rs_list) == 0:
        return_dict["rs"] = ""
    else:
        return_dict["rs"] = ", ".join(rs_list)
    return_dict["max_pop_af"] = csq[csq_index.index("MAX_AF")]
    return_dict["max_pops"] = csq[csq_index.index("MAX_AF_POPS")]
    return_dict["filter_flag"] = ",".join(record.filter.keys())
    if return_dict["af"] >= 0.05:
        return_dict["igv"] = "pathpath"
    else:
        return_dict["igv"] = ""

    return return_dict


class VariantTable(object):
    """
    Create Excel-compatible table of variants from VCF.
    Writes SNVs and indels to one table, and SVs (>50 bp) to
    a second one if no path is provided for any VCF with CNV and/or SVs.
    """
    def __init__(self, vcf_snv_indels=None, vcf_cnv_sv=None, min_sv_length=50, min_af=0.005):
        self.vcf_snv_indels = vcf_snv_indels
        self.vcf_cnv_sv = vcf_cnv_sv
        self.min_sv_length = min_sv_length
        self.min_af = min_af
        self.table_snv_indels = {"data": [], "headers": []}
        self.table_cnv_sv = {"data": [], "headers": []}
        self.sv_records = []
        self.sample = ""

    def create_snv_table(self, sequenceid):
        vcf_file = VariantFile(self.vcf_snv_indels)
        self.sample = list(vcf_file.header.samples)[0]
        self.csq_index = index_vep(vcf_file)

        self.table_snv_indels["headers"] = [
            {"header": "Filter"},
            {"header": "RunID"},
            {"header": "DNAnr"},
            {"header": "Gene"},
            {"header": "Chr"},
            {"header": "Pos"},
            {"header": "Ref"},
            {"header": "Alt"},
            {"header": "AF"},
            {"header": "DP"},
            {"header": "Transcript"},
            {"header": "Mutation cds"},
            {"header": "ENSP"},
            {"header": "Consequence"},
            {"header": "COSMIC ids on pos"},
            {"header": "Clinical Significance"},
            {"header": "dbSNP"},
            {"header": "Max Pop AF"},
            {"header": "Max Pop"},
            {"header": "Artifact Medians (ClairS-TO; deepsomatic; Vardict)"},
            {"header": "Artifact calls (ClairS-TO; deepsomatic; Vardict)"},
            {"header": "Number of SD from background median"},
            {"header": "Background Median"},
            {"header": "Callers"},
        ]
        for record in vcf_file.fetch():
            record_values = extract_vcf_values(record, self.csq_index)
            var_length = max(len(record.ref), len(record.alts[0]))
            if record_values["af"] > self.min_af and var_length <= self.min_sv_length:
                outline = [
                    record_values["filter_flag"],
                    sequenceid,
                    self.sample,
                    record_values["gene"],
                    record.contig,
                    int(record.pos),
                    record.ref,
                    record.alts[0],
                    record_values["af"],
                    record_values["dp"],
                    record_values["transcript"],
                    record_values["coding_name"],
                    record_values["ensp"],
                    record_values["consequence"],
                    record_values["cosmic"],
                    record_values["clinical"],
                    record_values["rs"],
                    record_values["max_pop_af"],
                    record_values["max_pops"],
                    record_values.get("artifact_median", ""),  # absent for hotspot variants
                    record_values.get("artifact_callers", ""),
                    record_values["background_nr_sd"],
                    record_values["background_median"],
                    record_values["callers"],
                ]
                self.table_snv_indels["data"].append(outline)
            elif record_values["af"] > self.min_af and var_length > self.min_sv_length:
                self.sv_records.append(record)

    def get_table_snv_indels(self):
        return self.table_snv_indels

    def create_sv_table(self, sequenceid):
        if self.vcf_cnv_sv:
            cnv_sv_file = VariantFile(self.vcf_cnv_sv)
            csq_index = index_vep(cnv_sv_file)
        else:
            cnv_sv_file = None
            csq_index = None

        self.table_cnv_sv["headers"] = [
            {"header": "Filter"},
            {"header": "RunID"},
            {"header": "DNAnr"},
            {"header": "Gene"},
            {"header": "Chr"},
            {"header": "Pos"},
            {"header": "Ref"},
            {"header": "Alt"},
            {"header": "SV length"},
            {"header": "AF"},
            {"header": "DP"},
            {"header": "Transcript"},
            {"header": "Mutation cds"},
            {"header": "ENSP"},
            {"header": "Consequence"},
            {"header": "COSMIC ids on pos"},
            {"header": "Clinical Significance"},
            {"header": "dbSNP"},
            {"header": "Max Pop AF"},
            {"header": "Max Pop"},
            {"header": "Callers"}
        ]

        if cnv_sv_file:
            for record in cnv_sv_file.fetch():
                self.sv_records.append(record)

        for record in self.sv_records:
            record_values = extract_vcf_values(record, csq_index) if csq_index else extract_vcf_values(record, self.csq_index)
            var_length = max(len(record.ref), len(record.alts[0]))
            if record_values["af"] > self.min_af:
                outline = [
                    record_values["filter_flag"],
                    sequenceid,
                    self.sample,
                    record_values["gene"],
                    record.contig,
                    int(record.pos),
                    record.ref,
                    record.alts[0],
                    var_length,
                    record_values["af"],
                    record_values["dp"],
                    record_values["transcript"],
                    record_values["coding_name"],
                    record_values["ensp"],
                    record_values["consequence"],
                    record_values["cosmic"],
                    record_values["clinical"],
                    record_values["rs"],
                    record_values["max_pop_af"],
                    record_values["max_pops"],
                    record_values["callers"],
                ]
                self.table_cnv_sv["data"].append(outline)

    def get_table_cnv_sv(self):
        return self.table_cnv_sv
