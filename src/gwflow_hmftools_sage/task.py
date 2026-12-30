import json
import shlex
from collections.abc import Mapping
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_genomics import BamSample

from .inputs import SageReference
from .resources import job_budget

_PREFIX = "/opt/conda/envs/runtime"


def _image(path):
    if path is not None:
        path = Path(path)
        if not path.is_absolute() or not path.name:
            raise ValueError("image must be an absolute path to a staged SIF")
        return path
    manifest = json.loads(files(__package__).joinpath("image-manifest.json").read_text())
    if not manifest:
        raise ValueError("This build has no published image. Pass image= with an absolute SIF path.")
    return manifest["runtime"]["registry_ref"]


@task_template
def sage(*, tumor: BamSample, normal: BamSample, reference: SageReference,
         mode: str, resources: Mapping, tumor_redux: Mapping | None = None,
         normal_redux: Mapping | None = None, image: str | Path | None = None) -> Task:
    """Call paired Illumina variants in somatic or panel-restricted germline mode."""
    if not isinstance(tumor, BamSample) or not isinstance(normal, BamSample):
        raise TypeError("tumor and normal must be BamSample instances")
    if not isinstance(reference, SageReference):
        raise TypeError("reference must be a SageReference")
    if mode not in ("somatic", "germline"):
        raise ValueError("mode must be somatic or germline")
    if tumor.sample_name == normal.sample_name:
        raise ValueError("Sample names must be distinct")
    if len(tumor.sample_name + f".sage.{mode}.vcf.gz.tbi") > 255:
        raise ValueError("SAGE output name exceeds 255 bytes")
    options, heap = job_budget(resources)
    germline = mode == "germline"
    case, control = (normal, tumor) if germline else (tumor, normal)
    first, second = ("normal", "tumor") if germline else ("tumor", "normal")
    hotspots = "hotspots.vcf.gz" if str(reference.hotspots).endswith(".gz") else "hotspots.vcf"
    staged = {
        "tumor.bam": tumor.bam, "tumor.bam.bai": tumor.bai,
        "normal.bam": normal.bam, "normal.bam.bai": normal.bai,
        "reference.fa": reference.fasta, "reference.fa.fai": reference.fai,
        "reference.dict": reference.sequence_dict,
        "high_confidence.bed": reference.high_confidence, hotspots: reference.hotspots,
    }
    if reference.panel is not None:
        staged["panel.bed"] = reference.panel
        panel_args = ["-panel_bed", "panel.bed"]
    else:
        staged["DriverGenePanel.38.tsv"] = reference.driver_panel
        staged["ensembl_data/ensembl_gene_data.csv"] = reference.gene_data
        staged["ensembl_data/ensembl_trans_exon_data.csv"] = reference.trans_exon_data
        panel_args = ["-driver_gene_panel", "DriverGenePanel.38.tsv", "-ensembl_data_dir", "ensembl_data"]
    vcf = f"{tumor.sample_name}.sage.{mode}.vcf.gz"
    outputs = {"vcf": vcf, "tbi": vcf + ".tbi"}
    calibrated = tumor_redux is not None or normal_redux is not None
    if calibrated:
        for sample, tables in ((tumor.sample_name, tumor_redux), (normal.sample_name, normal_redux)):
            for key, suffix in (("bqr", "tsv"), ("jitter_params", "tsv"), ("ms_table", "tsv.gz")):
                if not isinstance(tables, Mapping) or not tables.get(key):
                    raise ValueError(f"Missing REDUX {key} for {sample}")
                staged[f"redux/{sample}.redux.{key}.{suffix}"] = tables[key]
    task = Task(inputs=list(staged.values()))
    target = task.target("process", inputs=task.inputs, stage_as=staged,
                         outputs=list(outputs.values()), image=_image(image), **options)
    run = ["micromamba", "run", "-p", _PREFIX]
    checks = files(__package__).joinpath("preflight.py").read_text()
    preflight = shlex.join([*run, "python", "-Ic", checks, tumor.sample_name, normal.sample_name])
    command = shlex.join([
        *run, "sage", f"-Xmx{heap}m", "-tumor", case.sample_name, "-tumor_bam", first + ".bam",
        "-reference", control.sample_name, "-reference_bam", second + ".bam",
        "-ref_sample_count", "0" if germline else "1",
        *(["-germline", "-panel_only"] if germline else []),
        "-ref_genome", "reference.fa", "-ref_genome_version", "38",
        "-hotspots", hotspots, *panel_args, "-high_confidence_bed", "high_confidence.bed",
        "-sequencing_type", "ILLUMINA", *(["-jitter_bqr_dir", "redux/"] if calibrated else ["-skip_bqr", "-skip_msi_jitter"]),
        "-threads", str(options["cores"]), "-output_vcf", "./" + vcf,
    ])
    target << f"{preflight} && {command}"
    for key, filename in outputs.items():
        task.retain(key, source=target.output(filename), path=filename)
    return task
