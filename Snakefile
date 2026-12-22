import math
import re

configfile: "config.yaml"

CORES = config["available_cores"]
if not isinstance(config["fastq"], list) or not isinstance(config["Grouping_var"], str):
    raise ValueError("Use a list for fastq and a comma-separated string for Grouping_var.")
if not isinstance(config["barcodes_files"], list) or not config["barcodes_files"]:
    raise ValueError("barcodes_files must list at least one barcode table.")
SAMPLES = [str(x) for x in config["fastq"]]
GROUPING = [x.strip() for x in config["Grouping_var"].split(",")]
MSPI = [x.strip() for x in str(config["samples_from_ms_insenstive"]).split(",")]
MODE = config.get("min_msp_mode", "mspi_only")
EDGE = config["edgeR_with_DArTCounts_params"]
DESEQ = config["DEseq2_with_DArTCounts_params"]

if type(CORES) is not int or CORES < 1:
    raise ValueError("available_cores must be a positive integer.")
if MODE not in ("mspi_only", "pooled"):
    raise ValueError("min_msp_mode must be 'mspi_only' or 'pooled'.")
if not SAMPLES or len(set(SAMPLES)) != len(SAMPLES) or "all_reads" in SAMPLES:
    raise ValueError("Use distinct sample IDs. 'all_reads' is reserved for pooled mapping.")
if not all(re.fullmatch(r"[a-zA-Z0-9_][a-zA-Z0-9_.]*", s) for s in SAMPLES):
    raise ValueError("Use letters, numbers, underscores and internal dots in sample IDs.")
if not all(re.fullmatch(r"[^-]+-[^-,\r\n\t]+", x) for x in GROUPING):
    raise ValueError("Grouping_var must contain comma-separated sample-group pairs.")
groups = {}
for pair in GROUPING:
    sample, group = pair.split("-")
    if group != group.strip():
        raise ValueError("Group names must not have leading or trailing whitespace.")
    groups.setdefault(group, []).append(sample)
if sorted(x.split("-")[0] for x in GROUPING) != sorted(SAMPLES):
    raise ValueError("Grouping_var must assign every FASTQ ID exactly once.")
if len(set(MSPI)) != len(MSPI) or not set(MSPI) <= set(SAMPLES):
    raise ValueError("samples_from_ms_insenstive must list distinct FASTQ IDs.")
for group, members in groups.items():
    if not set(members).intersection(MSPI) or not set(members).difference(MSPI) or len(members) < 3:
        raise ValueError(f"Group {group!r} needs MspI and HpaII with replication for dispersion estimation.")
for model in (EDGE, DESEQ):
    thresholds = (model["min_msp"], model["fdr"], model["log_fold_change"])
    finite = all(type(value) in (int, float) and math.isfinite(value) for value in thresholds)
    if not finite or model["min_msp"] < 0 or not 0 <= model["fdr"] <= 1:
        raise ValueError("Use finite model thresholds, min_msp >= 0 and 0 <= fdr <= 1.")

SAMPLE_PATTERN = "|".join(map(re.escape, SAMPLES))
TRIM = "{sample}.without_barcodes_and_adapters.fq"
QC_TRIM = "{sample}.without_barc_and_adapt_plus_qc.fq"
MAPPING = config["mapping"]
INDEX = "mapping/bowtie2_index"
POOL_BAM = f"mapping/{config['combine_bam']}"
BAM = "mapping/{sample}_combined.bam"
READ_BED = f"bed_files/{config['bam_to_bed']['bed_name']}"
SITES = config["position_of_RE_sites"]
CLUSTERS = f"sample_sites_generation/{config['defines_the_position_of_sampled_sites'][0]}"
WITH_PST, WITHOUT_PST, POSITIONS = config["finds_unique_positions"]
TAG_BED = f"bed_files/{POSITIONS}"
SAF = f"bed_files/{config['featurecounts'][0]}"
RAW = f"counts/{config['featurecounts'][1]}.tst"
FIXED_BED = f"bed_files/{config['counts_correction'][0]}"
FIXED_COUNTS = f"counts/{config['counts_correction'][1]}"
POSITIVE = f"true_sites/{config['marks_with_msp_outputs'][0]}.txt"
FRAGMENTS, TARGETS, COUNTS = config["sampled_site_position"]
FRAGMENTS = f"position_of_the_sampled_sites/{FRAGMENTS}.bed"
TARGETS = f"position_of_the_sampled_sites/{TARGETS}"
MERGED = f"{TARGETS}_merged.bed"
EDGE_HITS = f"{EDGE['prefix']}_DE_marks.txt"
DESEQ_HITS = f"{DESEQ['prefix']}_DE_marks.txt"
CONSENSUS = [f"compares_edgeR_and_DEseq2/{x}" for x in config["edger_vs_deseq2_output"]]
FINAL = [f"methylated_sites/{x}" for x in config["generated_bed_file_of_DNA_methylations"]]

wildcard_constraints:
    sample=SAMPLE_PATTERN


rule all:
    input:
        FINAL


# Read only the requested sample from the supplied barcode tables. Prefixing
# the comparison keeps IDs such as 001 and 1 distinct in awk.
TRIM_COMMAND = r"""
    exec 2> {log:q}
    crop=$(awk -v sample={wildcards.sample:q} '
        ("id" $1 == "id" sample) {{ n++; size=$3 }}
        END {{
            sub(/\r$/, "", size)
            if (n != 1 || size !~ /^[0-9]+$/) exit 1
            print size
        }}' {input.barcodes:q}) || {{
        echo "Expected one barcode length for {wildcards.sample}" >&2
        exit 1
    }}
    trimmomatic SE -threads {threads} {input.reads:q} {output:q} \
        ILLUMINACLIP:{input.adapters:q}:2:30:6 {params.quality} HEADCROP:"$crop" MINLEN:20
"""


rule barcode_removing:
    input:
        barcodes=config["barcodes_files"],
        adapters=config["adapters_file"],
        reads="{sample}.FASTQ"
    output:
        TRIM
    params:
        quality=""
    threads: CORES
    log: "logs/barcode_removing/{sample}.log"
    conda: "dartseqmet.yaml"
    shell: TRIM_COMMAND


rule trimmomatic_individual_libraries:
    input:
        barcodes=config["barcodes_files"],
        adapters=config["adapters_file"],
        reads="{sample}.FASTQ"
    output:
        QC_TRIM
    params:
        quality="SLIDINGWINDOW:5:25"
    threads: CORES
    log: "logs/trimmomatic_individual_libraries/{sample}.log"
    conda: "dartseqmet.yaml"
    shell: TRIM_COMMAND


rule fastqc:
    input:
        expand(TRIM, sample=SAMPLES)
    output:
        expand("fastqc_after_trimming/{sample}.without_barcodes_and_adapters_fastqc.{ext}",
               sample=SAMPLES, ext=["html", "zip"])
    log: "logs/fastqc.log"
    conda: "dartseqmet.yaml"
    shell:
        "exec 2> {log:q}; "
        "fastqc --outdir fastqc_after_trimming {input:q}"


rule fastqc_individual_libraries:
    input:
        expand(QC_TRIM, sample=SAMPLES)
    output:
        expand("fastqc_after_trimming/{sample}.without_barc_and_adapt_plus_qc_fastqc.{ext}",
               sample=SAMPLES, ext=["html", "zip"])
    log: "logs/fastqc_individual_libraries.log"
    conda: "dartseqmet.yaml"
    shell:
        "exec 2> {log:q}; "
        "fastqc --outdir fastqc_after_trimming {input:q}"


rule combining_samples:
    input:
        expand(TRIM, sample=SAMPLES)
    output:
        config["combining_samples"]
    log: "logs/combining_samples.log"
    conda: "dartseqmet.yaml"
    shell:
        "exec 2> {log:q}; "
        "cat {input:q} > {output:q}"


rule bowtie2_index:
    input:
        config["reference_genome"]
    output:
        directory(INDEX)
    threads: CORES
    log: "logs/bowtie2_index.log"
    conda: "dartseqmet.yaml"
    shell:
        "mkdir -p {output:q} && bowtie2-build -f --threads {threads} {input:q} {output:q}/ref > {log:q} 2>&1"


# Reuse the same index and scoring for the pool and every library. Each pass
# considers only reads that did not align at the preceding stringency.
ALIGN_COMMAND = r"""
    exec 2> {log:q}
    common=(-p {threads} -q -k 2 -N 0 -L 15 -i S,1,0.50 -R 3 --no-1mm-upfront
            --end-to-end --no-unal -x {input.index:q}/ref)
    penalties=(--mp 2 --np 10 --rdg 10 --rfg 10)
    bowtie2 "${{common[@]}}" --score-min L,0,0 \
        --un {output.fq[0]:q} -U {input.reads:q} -S {output.sam[0]:q}
    bowtie2 "${{common[@]}}" "${{penalties[@]}}" --score-min L,-2,0 \
        --un {output.fq[1]:q} -U {output.fq[0]:q} -S {output.sam[1]:q}
    bowtie2 "${{common[@]}}" "${{penalties[@]}}" --score-min L,-4,0 \
        --un {output.fq[2]:q} -U {output.fq[1]:q} -S {output.sam[2]:q}
    bowtie2 "${{common[@]}}" "${{penalties[@]}}" --score-min L,-6,0 \
        --un {output.fq[3]:q} -U {output.fq[2]:q} -S {output.sam[3]:q}
"""


rule mapping:
    input:
        index=INDEX,
        reads=config["combining_samples"]
    output:
        fq=expand("mapping/{name}.fq", name=MAPPING["fastq"]),
        sam=expand("mapping/{name}.sam", name=MAPPING["sam"])
    threads: CORES
    log: "logs/mapping.log"
    conda: "dartseqmet.yaml"
    shell: ALIGN_COMMAND


rule mapping_individual_libraries:
    input:
        index=INDEX,
        reads=QC_TRIM
    output:
        fq=expand("mapping/{{sample}}_{name}.fq", name=MAPPING["fastq"]),
        sam=expand("mapping/{{sample}}{suffix}.sam", suffix=MAPPING["sam_samples"])
    threads: CORES
    log: "logs/mapping_individual_libraries/{sample}.log"
    conda: "dartseqmet.yaml"
    shell: ALIGN_COMMAND


rule sort_unique_alignments:
    input:
        "mapping/{alignment}.sam"
    output:
        "mapping/{alignment}.single_map.bam"
    threads: CORES
    log: "logs/sort_unique_alignments/{alignment}.log"
    conda: "dartseqmet.yaml"
    shell:
        "exec 2> {log:q}; "
        "samtools view -u -F 0x904 -e '!exists([XS])' {input:q} | "
        "samtools sort -@ {threads} -o {output:q} -"


rule merge_bam:
    input:
        expand("mapping/{name}.single_map.bam", name=MAPPING["sam"])
    output:
        POOL_BAM
    threads: CORES
    log: "logs/merge_bam.log"
    conda: "dartseqmet.yaml"
    shell:
        "exec 2> {log:q}; "
        "samtools merge -@ {threads} -f {output:q} {input:q}"


rule merge_bam_individual_libraries:
    input:
        expand("mapping/{{sample}}{suffix}.single_map.bam", suffix=MAPPING["sam_samples"])
    output:
        BAM
    threads: CORES
    log: "logs/merge_bam_individual_libraries/{sample}.log"
    conda: "dartseqmet.yaml"
    shell:
        "exec 2> {log:q}; "
        "samtools merge -@ {threads} -f {output:q} {input:q}"


rule bam_to_bed:
    input:
        POOL_BAM
    output:
        READ_BED
    log: "logs/bam_to_bed.log"
    conda: "dartseqmet.yaml"
    shell:
        "exec 2> {log:q}; "
        r"""bedtools bamtobed -i {input:q} | awk 'BEGIN{{OFS="\t"}} {{$4="read_"$4; print}}' > {output:q}"""


rule find_the_find_methylation_sites_position:
    input:
        reference=config["reference_genome"],
        enzymes=config["restriction_site_sequences"],
        io="workflow_io.R"
    output:
        SITES
    log: "logs/find_the_find_methylation_sites_position.log"
    conda: "dartseqmet.yaml"
    script:
        "finding_restriction_site_2.0.R"


rule defines_the_position_of_sampled_sites:
    input:
        READ_BED, SITES
    output:
        CLUSTERS
    log: "logs/defines_the_position_of_sampled_sites.log"
    conda: "dartseqmet.yaml"
    shell:
        "exec 2> {log:q}; "
        "LC_ALL=C sort -k1,1 -k2,2n -k3,3n {input:q} | bedtools cluster -d -1 -s -i - > {output:q}"


rule finds_unique_positions:
    input:
        clusters=CLUSTERS,
        program="find_unique_positions.py"
    output:
        good=f"multiple_bed/{WITH_PST}",
        inferred=f"multiple_bed/{WITHOUT_PST}",
        bed=TAG_BED
    log: "logs/finds_unique_positions.log"
    conda: "dartseqmet.yaml"
    shell:
        r"""
        exec 2> {log:q}
        python {input.program:q} {input.clusters:q} {output.good:q} {output.inferred:q}
        LC_ALL=C sort -k1,1 -k2,2n -k3,3n {output.good:q} {output.inferred:q} |
            bedtools cluster -d -1 -s -i - |
            LC_ALL=C sort -k1,1 -k2,2n -k3,3n |
            awk 'BEGIN{{OFS="\t"}} {{print $1,$2,$3,"MS-DArT_site_"NR,$5,$6,$8}}' > {output.bed:q}
        """


rule prepare_featureCounts_input:
    input:
        TAG_BED
    output:
        SAF
    log: "logs/prepare_featureCounts_input.log"
    conda: "dartseqmet.yaml"
    shell:
        r"""
        exec 2> {log:q}
        awk 'BEGIN{{OFS="\t"; print "GeneID","Chr","Start","End","Strand"}}
             {{print $4,$1,$2+1,$3,$6}}' {input:q} > {output:q}
        """


rule featureCounts:
    input:
        annotation=SAF,
        bams=expand(BAM, sample=SAMPLES)
    output:
        counts=RAW,
        summary=f"{RAW}.summary"
    threads: min(CORES, 16)
    log: "logs/featureCounts.log"
    conda: "dartseqmet.yaml"
    shell:
        r"""
        exec 2> {log:q}
        if [ "$(wc -l < {input.annotation:q})" -le 1 ]; then
            echo "No countable tags. Check read mapping, reference and restriction sites." >&2
            exit 1
        fi
        featureCounts -f -F SAF -s 1 -T {threads} -O -a {input.annotation:q} -o {output.counts:q} {input.bams:q}
        """


rule counts_correction:
    input:
        bed=TAG_BED,
        counts=RAW,
        io="workflow_io.R"
    output:
        bed=FIXED_BED,
        counts=FIXED_COUNTS
    log: "logs/counts_correction.log"
    conda: "dartseqmet.yaml"
    script:
        "counts_correction.R"


rule selects_true_counts:
    input:
        counts=FIXED_COUNTS,
        io="workflow_io.R"
    output:
        POSITIVE
    params:
        mspi=",".join(MSPI)
    log: "logs/selects_true_counts.log"
    conda: "dartseqmet.yaml"
    script:
        "selects_true_counts.R"


rule sampled_site_position:
    input:
        bed=FIXED_BED,
        sites=SITES,
        counts=FIXED_COUNTS,
        io="workflow_io.R"
    output:
        fragments=FRAGMENTS,
        targets=f"{TARGETS}.bed",
        counts=f"{COUNTS}.csv"
    log: "logs/sampled_site_position.log"
    conda: "dartseqmet.yaml"
    script:
        "marks_closest_restriction_site_search.R"


rule sampled_site_position_part_2:
    input:
        f"{TARGETS}.bed"
    output:
        table=f"{TARGETS}_merged.tst",
        bed=MERGED
    log: "logs/sampled_site_position_part_2.log"
    conda: "dartseqmet.yaml"
    shell:
        r"""
        exec 2> {log:q}
        if [ -s {input:q} ]; then
            bedtools merge -d -1 -s -c 6,2,3,4 -o distinct,collapse,collapse,collapse \
                -delim '|' -i {input:q} > {output.table:q}
        else
            : > {output.table:q}
        fi
        awk 'BEGIN{{OFS="\t"}} {{print $1,$2,$3,$7,0,$4}}' {output.table:q} > {output.bed:q}
        """


def model_parameters(model):
    return dict(grouping=",".join(GROUPING), mspi=",".join(MSPI), min_msp_mode=MODE,
                min_msp=model["min_msp"], fdr=model["fdr"], log_fold_change=model["log_fold_change"])


MODEL_INPUTS = dict(positive=POSITIVE, counts=f"{COUNTS}.csv", io="workflow_io.R",
                    min_msp_script="filter_min_msp.R", groups_script="run_group_models.R")


rule executes_edgeR:
    input:
        **MODEL_INPUTS
    params:
        **model_parameters(EDGE)
    output:
        EDGE_HITS
    log: "logs/executes_edgeR.log"
    conda: "dartseqmet.yaml"
    script:
        "new_edgeR_with_DArTCounts.R"


rule executes_DEseq2:
    input:
        **MODEL_INPUTS
    params:
        **model_parameters(DESEQ)
    output:
        DESEQ_HITS
    log: "logs/executes_DEseq2.log"
    conda: "dartseqmet.yaml"
    script:
        "new_deseq2_with_DArTCounts.R"


rule compares_edgeR_and_DEseq2:
    input:
        edge=EDGE_HITS,
        deseq=DESEQ_HITS,
        sites=MERGED,
        io="workflow_io.R"
    output:
        fragments=CONSENSUS[0],
        sites=CONSENSUS[1],
        plot=f"images/{CONSENSUS[2]}"
    log: "logs/compares_edgeR_and_DEseq2.log"
    conda: "dartseqmet.yaml"
    script:
        "edger_vs_deseq2.R"


rule generated_bed_file_of_DNA_methylations:
    input:
        sites=MERGED,
        consensus=CONSENSUS[1],
        io="workflow_io.R"
    output:
        FINAL
    log: "logs/generated_bed_file_of_DNA_methylations.log"
    conda: "dartseqmet.yaml"
    script:
        "generated_bed_file_of_DNA_methylations.R"
