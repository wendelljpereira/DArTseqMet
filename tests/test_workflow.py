"""Exercise the real workflow on generated data only, in an isolated directory."""

import csv
from pathlib import Path
import random
import shutil
import subprocess
import tempfile

import yaml


ROOT = Path(__file__).resolve().parents[1]
LIBRARIES = ["001", "1", "ms_2", "hp_2"]
MSPI = {"001", "ms_2"}
COMPLEMENT = str.maketrans("ACGT", "TGCA")
FINAL = Path("methylated_sites/methylated_sites.bed")
PLUS = Path("methylated_sites/methylated_sites_only_plus.bed")
FIXED = Path("counts/msdartseq_counts_fixed.tst")
BED = Path("bed_files/msdartseq_positions_fixed.bed")
SENTINELS = ["mapping/stale.sam", "mapping/old_mm0.single_map.bam", "multiple_bed/17",
             "multiple_bed/good_clusters/old", "other_qc.fq", "tempfile", "tmp.bam"]


def generate(work):
    for pattern in ("*.R", "*.py", "Snakefile", "dartseqmet.yaml"):
        for path in ROOT.glob(pattern):
            shutil.copyfile(path, work / path.name)
    config = yaml.safe_load((ROOT / "config.yaml").read_text())
    config.update(available_cores=2, fastq=LIBRARIES, reference_genome="different.fa",
                  Grouping_var=",".join(f"{name}-test_leaf" for name in reversed(LIBRARIES)),
                  samples_from_ms_insenstive="001,ms_2", barcodes_files=["codes.txt"],
                  adapters_file="adapters.fa", restriction_site_sequences="enzymes.fa",
                  position_of_RE_sites="synthetic_sites.bed")
    (work / "config.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
    (work / "codes.txt").write_text("\n".join(f"{name} ACGT 4" for name in LIBRARIES))
    (work / "adapters.fa").write_text(">adapter\n" + "A" * 36 + "\n")
    (work / "enzymes.fa").write_text(">MspI\nCCGG\n>PstI\nCTGCAG\n")
    for stale in SENTINELS:
        (work / stale).parent.mkdir(exist_ok=True, parents=True)
        (work / stale).write_text("unrelated\n")

    rng = random.Random(1407)
    expected = {}
    reads = {name: [] for name in LIBRARIES}
    sequence = ""
    strong = set()
    for i in range(240):
        n_tags = 5 if i in (2, 3) else 2 if i in (4, 5) else 1
        # Test both strands with and without a reference PstI anchor.
        anchor = "GACTTA" if i in (4, 5) else "CTGCAG"
        while True:
            forward = anchor + "".join(
                "".join(rng.choices("ACGT", k=42)) + "CCGG" for _ in range(n_tags)
            )
            if forward.count("CCGG") == n_tags and forward.count("CTGCAG") == int(anchor == "CTGCAG"):
                break
        reverse = i % 2
        pos = len(sequence)
        sequence += (forward.translate(COMPLEMENT)[::-1] if reverse else forward) + "N" * 40
        for tag in range(n_tags):
            fragment = forward[:6 + (tag + 1) * 46]
            start = pos + len(forward) - len(fragment) if reverse else pos
            end = start + len(fragment)
            key = (start, end, "-" if reverse else "+")
            mean = rng.randint(18, 60)
            counts = []
            if i < 20:
                strong.add(start + 1 if reverse else end - 3)
            for name in LIBRARIES:
                level = 1 if i < 20 and name not in MSPI else mean
                count = max(1, round(rng.gammavariate(15, level / 15)))
                counts.append(count)
                for copy in range(count):
                    read = "ACGT" + fragment
                    if copy == 0 and i in (6, 7, 8):
                        # Exactly one read per sample needs each later mapping pass.
                        end_change = 20 + i - 5
                        read = read[:20] + read[20:end_change].translate(COMPLEMENT) + read[end_change:]
                    quality = "!" + "I" * (len(read) - 1)
                    reads[name].append(f"@{name}_{i}_{tag}_{copy}\n{read}\n+\n{quality}\n")
            expected[key] = counts
    decoy = "CTGCAG" + "".join(rng.choices("ACGT", k=42)) + "CCGG"
    sequence += (decoy + "N" * 40) * 2
    (work / "different.fa").write_text(">001 synthetic chromosome\n" + sequence + "\n")
    for name, records in reads.items():
        # This read maps to two places and must not become a reported tag.
        records.append(f"@ambiguous_{name}\nACGT{decoy}\n+\n!" + "I" * (len(decoy) + 3) + "\n")
        (work / f"{name}.FASTQ").write_text("".join(records))
    return expected, strong


def run(work, *args):
    subprocess.run(["snakemake", "--cores", "4", "--show-failed-logs", *args],
                   cwd=work, check=True)


def verify(work, expected, strong):
    def table(path):
        with (work / path).open() as handle:
            return list(csv.reader(handle, delimiter="\t"))

    header, *counts = table(FIXED)
    assert header == ["Geneid"] + [f"mapping/{name}_combined.bam" for name in LIBRARIES]
    by_id = {row[0]: list(map(int, row[1:])) for row in counts}
    for mismatches in (1, 2, 3):
        path = work / f"mapping/001_mm{mismatches}.single_map.bam"
        assert int(subprocess.check_output(["samtools", "view", "-c", path])) == 1
    positions = table(BED)
    assert len(counts) == len(positions) == len(expected)
    for chrom, start, end, name, score, strand in positions:
        assert (chrom, score) == ("001", "0")
        assert by_id[name] == expected[(int(start), int(end), strand)]
    both, plus = table(FINAL), table(PLUS)
    assert plus == [row for row in both if row[5] == "+"]
    assert len(both) == 2 * len(plus) > 0
    called = {int(row[1]) for row in plus}
    possible = {start + 1 if strand == "-" else end - 3 for start, end, strand in expected}
    assert called <= possible
    assert {int(row[1]) for row in both if row[5] == "-"} == {p + 1 for p in called}
    assert len(called & strong) >= len(strong) // 2
    assert all(int(row[2]) == int(row[1]) + 1 for row in both)
    for path in SENTINELS:
        assert (work / path).read_text() == "unrelated\n"


def main():
    with tempfile.TemporaryDirectory(prefix="dartseqmet-") as tmp:
        work = Path(tmp)
        expected, strong = generate(work)
        run(work, "all")
        verify(work, expected, strong)
        outputs = {path: (work / path).read_bytes() for path in (BED, FIXED, FINAL, PLUS)}
        run(work, "--forceall", "all")
        verify(work, expected, strong)
        for path, first in outputs.items():
            assert first == (work / path).read_bytes(), path
        # A changed threshold must invalidate both models and clear earlier hits.
        config = yaml.safe_load((work / "config.yaml").read_text())
        for method in ("edgeR", "DEseq2"):
            config[f"{method}_with_DArTCounts_params"]["min_msp"] = 10**6
        (work / "config.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
        run(work, "all")
        assert (work / FINAL).read_bytes() == (work / PLUS).read_bytes() == b""
        for method in ("edgeR", "DEseq2"):
            prefix = config[f"{method}_with_DArTCounts_params"]["prefix"]
            assert (work / f"{prefix}_DE_marks.txt").read_text() == "test_leaf\n"
        print("Synthetic workflow, repeat run and changed-threshold tests passed.")


if __name__ == "__main__":
    main()
