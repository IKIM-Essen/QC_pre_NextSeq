import os
from shlex import quote


configfile: "config/config.yaml"


def get_resource_path():
    return config["resources"]


def get_run_date():
    return config["run-date"]


def get_samples():
    return list(pep.sample_table["sample_name"].values)


def get_read_inputs(sample):
    row = pep.sample_table.loc[sample]
    technology = row.get("technology", "")
    if technology == "":
        technology = "illumina"
    if technology not in ("illumina", "ont"):
        raise ValueError(f"{sample}: technology must be illumina or ont")

    read1 = row["fq1"]
    read2 = row.get("fq2", "")
    if not read1 or (technology == "illumina" and not read2):
        raise ValueError(f"{sample}: missing FASTQ input for {technology}")
    if technology == "ont" and read2:
        raise ValueError(f"{sample}: ont requires fq1 and an empty fq2")

    return [read1, read2] if technology == "illumina" else [read1]


def get_paired_fastqs(wildcards):
    reads = get_read_inputs(wildcards.sample)
    if len(reads) != 2:
        raise ValueError(f"{wildcards.sample}: paired fastp requires two FASTQs")
    return reads


def get_ont_fastq(wildcards):
    reads = get_read_inputs(wildcards.sample)
    if len(reads) != 1:
        raise ValueError(f"{wildcards.sample}: ONT fastp requires one FASTQ")
    return reads


def get_adapters(wildcards):
    return config["adapter-seqs"]


def get_trimmed_fastqs(wildcards):
    if len(get_read_inputs(wildcards.sample)) == 1:
        return ["results/{date}/qc/fastp-ont/{sample}.fastq.gz"]
    return [
        "results/{date}/qc/fastp/{sample}.1.fastq.gz",
        "results/{date}/qc/fastp/{sample}.2.fastq.gz",
    ]


def get_fastp_reports(wildcards):
    return [
        "results/{date}/qc/{directory}/{sample}.fastp.json".format(
            date=wildcards.date,
            directory="fastp-ont" if len(get_read_inputs(sample)) == 1 else "fastp",
            sample=sample,
        )
        for sample in get_samples()
    ]


def get_multiqc_options(wildcards):
    platform = (
        "MiSeq run from "
        if all(len(get_read_inputs(sample)) == 2 for sample in get_samples())
        else ""
    )
    title = quote(f"Quality control for {platform}{wildcards.date}")
    return f"--zip-data-dir --config config/multiqc_config.yaml --title {title}"


def get_trimmed_fastq(wildcards):
    fastqs = get_trimmed_fastqs(wildcards)
    return fastqs[0]


def get_human_ref():
    if config["human-ref"]["use-local"]:
        local_ref = config["human-ref"]["local-path"]
    else:
        path = config["human-ref"]["download-path"]
        local_ref = "{}{}".format(get_resource_path(), path.split("/")[-1])
    return local_ref


def get_kaiju_fmi_file():
    return config["kaiju-db"]["fmi-file"]


def get_kaiju_nodes_file():
    return config["kaiju-db"]["nodes-dmp"]


def get_kaiju_names_file():
    return config["kaiju-db"]["names-dmp"]


def get_tax_levels():
    return ["genus", "domain"]
