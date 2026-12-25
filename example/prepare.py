"""Generate two indexed alignments containing one tumor-specific and one shared SNV."""
from pathlib import Path
from random import Random
import subprocess

data = Path("data")
data.mkdir()
rng = Random(21)
seq = "".join(rng.choices("ACGT", k=101000))
ref = data / "reference.fa"
ref.write_text(">chr21\n" + seq + "\n")
subprocess.run(["samtools", "faidx", ref], check=True)
subprocess.run(["samtools", "dict", "-o", data / "reference.dict", ref], check=True)
sites = (30100, 50100)
alt = {p: "ACGT"[("ACGT".index(seq[p-1])+1) % 4] for p in sites}
for name in ("panel", "confidence"):
    (data / f"{name}.bed").write_text("chr21\t29000\t51000\n")
for mode, p in zip(("germline", "somatic"), sites):
    (data / f"{mode}.vcf").write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"chr21\t{p}\t.\t{seq[p-1]}\t{alt[p]}\t.\tPASS\t.\n")
for sample in ("Case-T", "Case-N"):
    sam = data / f"{sample}.sam"
    with sam.open("w") as out:
        print("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr21\tLN:101000", file=out)
        print(f"@RG\tID:one\tSM:{sample}\tPL:ILLUMINA", file=out)
        for p in sites:
            for i in range(60):
                start = p - 40 - i - (200 if i % 2 else 0)
                change = i % 4 < 2 and (p == 30100 or sample == "Case-T")
                for flag, pos, mate, size in [(99, start, start+200, 350), (147, start+200, start, -350)]:
                    read = seq[pos-1:pos+149]
                    diff = change and pos <= p < pos + 150
                    if diff:
                        read = read[:p-pos] + alt[p] + read[p-pos+1:]
                    print(f"read{p}_{i}", flag, "chr21", pos, 60, "150M", "=", mate, size,
                          read, "I"*150, "RG:Z:one", f"NM:i:{int(diff)}", sep="\t", file=out)
    bam = sam.with_suffix(".bam")
    subprocess.run(["samtools", "sort", "-o", bam, sam], check=True)
    subprocess.run(["samtools", "index", bam], check=True)
    sam.unlink()
