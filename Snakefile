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
    shell: TRIM_COMMAND


rule fastqc:
    input:
        expand(TRIM, sample=SAMPLES)
    output:
        expand("fastqc_after_trimming/{sample}.without_barcodes_and_adapters_fastqc.{ext}",
               sample=SAMPLES, ext=["html", "zip"])
    log: "logs/fastqc.log"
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
    shell:
        "exec 2> {log:q}; "
        "fastqc --outdir fastqc_after_trimming {input:q}"


rule combining_samples:
    input:
        expand(TRIM, sample=SAMPLES)
    output:
        config["combining_samples"]
    log: "logs/combining_samples.log"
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
    shell: ALIGN_COMMAND


rule sort_unique_alignments:
    input:
        "mapping/{alignment}.sam"
    output:
        "mapping/{alignment}.single_map.bam"
    threads: CORES
    log: "logs/sort_unique_alignments/{alignment}.log"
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
    shell:
        "exec 2> {log:q}; "
        "samtools merge -@ {threads} -f {output:q} {input:q}"


rule bam_to_bed:
    input:
        POOL_BAM
    output:
        READ_BED
    log: "logs/bam_to_bed.log"
    shell:
        "exec 2> {log:q}; "
        r"""bedtools bamtobed -i {input:q} | awk 'BEGIN{{OFS="\t"}} {{$4="read_"$4; print}}' > {output:q}"""


rule find_the_find_methylation_sites_position:
    input:
        expand("{reference_genome}", reference_genome=config["reference_genome"]),
        expand("{restriction_site_sequences}", restriction_site_sequences=config["restriction_site_sequences"])
    output:
       expand("{position_of_RE_sites}", position_of_RE_sites=config["position_of_RE_sites"])
    shell:
        "Rscript finding_restriction_site_2.0.R --out1 {output[0]} {input[0]} {input[1]}"

rule defines_the_position_of_sampled_sites:
    input:
        expand("bed_files/{bed_name}", bed_name=config["bam_to_bed"]["bed_name"]),
        expand("{position_of_RE_sites}", position_of_RE_sites=config["position_of_RE_sites"])
    output:
        expand("sample_sites_generation/{defines_the_position_of_sampled_sites}", defines_the_position_of_sampled_sites=config["defines_the_position_of_sampled_sites"])
    shell:
        """

            cat {input[0]} {input[1]} > bed_files/enz_sites_sample_reads.bed

            bedtools sort -i bed_files/enz_sites_sample_reads.bed > bed_files/tmp.bed

            mv bed_files/tmp.bed sample_sites_generation/enz_sites_sample_reads.bed

            bedtools cluster -d -1 -s -i sample_sites_generation/enz_sites_sample_reads.bed > {output[0]}

            Rscript split_clusters.R --out1 {output[1]} {output[0]}

        """

rule finds_unique_positions:
    input:
        expand("sample_sites_generation/{defines_the_position_of_sampled_sites}", defines_the_position_of_sampled_sites=config["defines_the_position_of_sampled_sites"])[1]
    output:
        expand("multiple_bed/{finds_unique_positions}", finds_unique_positions=config["finds_unique_positions"])[0:2],
        expand("bed_files/{finds_unique_positions}", finds_unique_positions=config["finds_unique_positions"])[2]
    shell:
        """

            cd multiple_bed
            rm -rf ./clusters_without_pstI/
            rm -rf ./good_clusters/

            awk '{{print >> $7; close($7)}}' ./../{input[0]} 

            Rscript ./../find_unique_positions_from_splited_clusters.R

            cd good_clusters/

            ls |  while read filename;  do cat $filename;  done >./../good_clusters.bed

            cd ..

            cd clusters_without_pstI

            ls |  while read filename;  do cat $filename;  done >./../clusters_without_pstI.bed

            cd ./../../

            cat {output[0]} {output[1]} > {output[2]}

            bedtools sort -i {output[2]} > temp.bed
            mv temp.bed {output[2]}

            bedtools cluster -d -1 -s -i bed_files/msdartseq_positions.bed > bed_files/tmp.bed
            mv bed_files/tmp.bed bed_files/msdartseq_positions.bed

            bedtools sort -i {output[2]} > temp.bed
            mv temp.bed {output[2]}

            awk 'BEGIN{{OFS="\t"}}; {{name="MS-DArT_site_"NR; print $1,$2,$3,name,$5,$6,$8}}' {output[2]} > temp.bed
            mv temp.bed {output[2]}
        """

rule prepare_featureCounts_input:
    input:
        expand("bed_files/{finds_unique_positions}", finds_unique_positions=config["finds_unique_positions"])[2]
    output:
        expand("bed_files/{finds_unique_positions}", finds_unique_positions=config["featurecounts"])[0]
    shell:
        """
        awk 'BEGIN{{OFS="\t"}}; {{print $4,$1,$2,$3,$6}}' {input[0]} > {output[0]}
        """

rule featureCounts:
    input:
        expand("bed_files/{finds_unique_positions}", finds_unique_positions=config["featurecounts"])[0],
        expand("mapping/{fastq}_combined.bam", fastq=config["fastq"])
    threads: config["available_cores"]
    output:
        expand("counts/{finds_unique_positions}.tst", finds_unique_positions=config["featurecounts"])[1]
    shell:
        """
        declare -a list_of_bams
        list_of_bams=({input})
        list_of_bams="${{list_of_bams[@]:1}}"

        featureCounts -f -F SAF -R CORE -s 1 -T {threads} -O -a {input[0]} -o {output[0]} $list_of_bams

        sed '1d' {output[0]} > tmp_counts
        mv tmp_counts {output[0]}
        """

rule counts_correction:
    input:
        expand("bed_files/{finds_unique_positions}", finds_unique_positions=config["finds_unique_positions"])[2],
        expand("counts/{finds_unique_positions}.tst", finds_unique_positions=config["featurecounts"])[1]
    output:
        expand("bed_files/{counts_correction}", counts_correction=config["counts_correction"])[0],
        expand("counts/{counts_correction}", counts_correction=config["counts_correction"])[1]
    shell:
        "Rscript counts_correction.R --out1 {output[0]} --out2 {output[1]} {input[0]} {input[1]};"

rule selects_true_counts:
    input:
        expand("counts/{counts_correction}", counts_correction=config["counts_correction"])[1]
    params:
        samples_from_ms_insenstive=expand("{samples_from_ms_insenstive}", samples_from_ms_insenstive=config["samples_from_ms_insenstive"]),
    output:
        expand("true_sites/{output_bigger_than_0}.txt", output_bigger_than_0=config["marks_with_msp_outputs"])
    shell:
        """
        Rscript selects_true_counts.R --ms_insensitive_samples {params.samples_from_ms_insenstive} --out1 {output[0]} {input[0]}
        """

rule sampled_site_position:
    input:
        expand("bed_files/{counts_correction}", counts_correction=config["counts_correction"])[0],
        "enzymes_positions_of_RE_sites_sorted.bed",
        expand("counts/{counts_correction}", counts_correction=config["counts_correction"])[1]
    output:
        expand("position_of_the_sampled_sites/{methylatio_site_output}.bed", methylatio_site_output=config["sampled_site_position"])[0],
        expand("position_of_the_sampled_sites/{methylatio_site_output}.bed", methylatio_site_output=config["sampled_site_position"])[1],
        expand("{methylatio_site_output}.csv", methylatio_site_output=config["sampled_site_position"])[2]
    shell:
        "Rscript marks_closest_restriction_site_search.R --out1 {output[0]} --out2 {output[1]} --out3 {output[2]} {input[0]} {input[1]} {input[2]}"

rule sampled_site_position_part_2:
    input:
        expand("position_of_the_sampled_sites/{methylatio_site_output}.bed", methylatio_site_output=config["sampled_site_position"])[1]
    output:
        expand("position_of_the_sampled_sites/{methylatio_site_output}_merged.tst", methylatio_site_output=config["sampled_site_position"])[1],
        expand("position_of_the_sampled_sites/{methylatio_site_output}_merged.bed", methylatio_site_output=config["sampled_site_position"])[1]
    shell:
        """

        bedtools merge -d -1 -s -c 6,2,3,4 -o distinct,collapse,collapse,collapse -delim '|' -i {input[0]} > {output[0]}

        awk 'BEGIN{{OFS=\"\t\"}}; {{print $1,$2,$3,$7,0,$4}}' {output[0]} > tempfile & mv tempfile {output[1]}

        """

rule executes_edgeR:
    input:
        expand("true_sites/{output_bigger_than_0}.txt", output_bigger_than_0=config["marks_with_msp_outputs"]),
        expand("{methylatio_site_output}.csv", methylatio_site_output=config["sampled_site_position"])[2],
        min_msp_script="filter_min_msp.R"
    params:
        min_msp_mode=MODE,
        samples_from_ms_insenstive=expand("{samples_from_ms_insenstive}", samples_from_ms_insenstive=config["samples_from_ms_insenstive"]),
        Grouping_var=expand("{Grouping_var}", Grouping_var=config["Grouping_var"]),
        prefix=expand("{edgeR_params}", edgeR_params=config["edgeR_with_DArTCounts_params"]["prefix"]),
        min_msp=expand("{edgeR_params}", edgeR_params=config["edgeR_with_DArTCounts_params"]["min_msp"]),
        fdr=expand("{edgeR_params}", edgeR_params=config["edgeR_with_DArTCounts_params"]["fdr"]),
        log_fold_change=expand("{edgeR_params}", edgeR_params=config["edgeR_with_DArTCounts_params"]["log_fold_change"]),
    output:
        expand("{prefix_edgeR}_DE_marks.txt", prefix_edgeR=config["edgeR_with_DArTCounts_params"]["prefix"], groups=config["edgeR_with_DArTCounts_params"]),
    script:
        "new_edgeR_with_DArTCounts.R"

rule executes_DEseq2:
    input:
        expand("true_sites/{output_bigger_than_0}.txt", output_bigger_than_0=config["marks_with_msp_outputs"]),
        expand("{methylatio_site_output}.csv", methylatio_site_output=config["sampled_site_position"])[2],
        min_msp_script="filter_min_msp.R"
    params:
        min_msp_mode=MODE,
        samples_from_ms_insenstive=expand("{samples_from_ms_insenstive}", samples_from_ms_insenstive=config["samples_from_ms_insenstive"]),
        Grouping_var=expand("{Grouping_var}", Grouping_var=config["Grouping_var"]),
        prefix=expand("{deseq_params}", deseq_params=config["DEseq2_with_DArTCounts_params"]["prefix"]),
        min_msp=expand("{deseq_params}", deseq_params=config["DEseq2_with_DArTCounts_params"]["min_msp"]),
        fdr=expand("{deseq_params}", deseq_params=config["DEseq2_with_DArTCounts_params"]["fdr"]),
        log_fold_change=expand("{deseq_params}", deseq_params=config["DEseq2_with_DArTCounts_params"]["log_fold_change"]),
    output:
        expand("{prefix_deseq}_DE_marks.txt", prefix_deseq=config["DEseq2_with_DArTCounts_params"]["prefix"])
    script:
        "new_deseq2_with_DArTCounts.R"

rule compares_edgeR_and_DEseq2:
    input:
        expand("{prefix_edgeR}_DE_marks.txt", prefix_edgeR=config["edgeR_with_DArTCounts_params"]["prefix"]),
        expand("{prefix_deseq}_DE_marks.txt", prefix_deseq=config["DEseq2_with_DArTCounts_params"]["prefix"]),
        expand("position_of_the_sampled_sites/{methylatio_site_output}_merged.bed", methylatio_site_output=config["sampled_site_position"])[1]
    output:
        expand("compares_edgeR_and_DEseq2/{edger_vs_deseq2}", edger_vs_deseq2=config["edger_vs_deseq2_output"])[0],
        expand("compares_edgeR_and_DEseq2/{edger_vs_deseq2}", edger_vs_deseq2=config["edger_vs_deseq2_output"])[1],
        expand("images/compares_edgeR_and_DEseq2/{edger_vs_deseq2}", edger_vs_deseq2=config["edger_vs_deseq2_output"])[2]
    script:
        "edger_vs_deseq2.R"

rule generated_bed_file_of_DNA_methylations:
    input:
        expand("position_of_the_sampled_sites/{methylatio_site_output}_merged.bed", methylatio_site_output=config["sampled_site_position"])[1],
        expand("compares_edgeR_and_DEseq2/{edger_vs_deseq2}", edger_vs_deseq2=config["edger_vs_deseq2_output"])[1]
    output:
        expand("methylated_sites/{generated_bed_file_of_DNA_methylations}", generated_bed_file_of_DNA_methylations=config["generated_bed_file_of_DNA_methylations"])
    script:
        "generated_bed_file_of_DNA_methylations.R"
