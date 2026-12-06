FASTP_FILTER_OPTIONS = (
    "--qualified_quality_phred {phred} --length_required {minlen}".format(
        phred=config["quality-criteria"]["min-PHRED"],
        minlen=config["quality-criteria"]["min-length-reads"],
    )
)


rule fastp:
    input:
        sample=get_paired_fastqs,
    output:
        trimmed=temp(
            [
                "results/{date}/qc/fastp/{sample}.1.fastq.gz",
                "results/{date}/qc/fastp/{sample}.2.fastq.gz",
            ]
        ),
        html=temp("results/{date}/qc/fastp/{sample}.html"),
        json=temp("results/{date}/qc/fastp/{sample}.fastp.json"),
    params:
        adapters=get_adapters,
        extra=FASTP_FILTER_OPTIONS,
    log:
        "logs/{date}/qc/fastp/{sample}.log",
    threads: 2
    wrapper:
        "v9.8.0/bio/fastp"


use rule fastp as fastp_ont with:
    input:
        sample=get_ont_fastq,
    output:
        trimmed=temp(["results/{date}/qc/fastp-ont/{sample}.fastq.gz"]),
        html=temp("results/{date}/qc/fastp-ont/{sample}.html"),
        json=temp("results/{date}/qc/fastp-ont/{sample}.fastp.json"),
    params:
        adapters=config.get("ont-adapter-seqs", ""),
        extra=FASTP_FILTER_OPTIONS,
    log:
        "logs/{date}/qc/fastp-ont/{sample}.log",


rule fastqc:
    input:
        get_trimmed_fastq,
    output:
        html=temp("results/{date}/qc/fastqc/{sample}.html"),
        zip=temp("results/{date}/qc/fastqc/{sample}_fastqc.zip"),
    log:
        "logs/{date}/qc/fastqc/{sample}.log",
    threads: 4
    resources:
        mem_mb=1024,
    wrapper:
        "v7.6.0/bio/fastqc"


rule multiqc:
    input:
        expand("results/{{date}}/qc/fastqc/{sample}_fastqc.zip", sample=get_samples()),
        get_fastp_reports,
    output:
        report(
            "results/{date}/report/qc/multiqc.html",
            category="3. MultiQC report",
        ),
        #labels={"": "3. MultiQC report"}
        "results/{date}/report/qc/multiqc_data.zip",
    params:
        extra=get_multiqc_options,
        use_input_files_only=True,
    log:
        "logs/{date}/qc/multiqc.log",
    wrapper:
        "v9.8.0/bio/multiqc"
