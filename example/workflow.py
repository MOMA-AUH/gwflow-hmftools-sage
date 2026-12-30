import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_hmftools_sage import BamSample, SageReference, sage

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
for mode in ("somatic", "germline"):
    gwf.task(
        sage(
            tumor=BamSample("Case-T", "data/Case-T.bam", "data/Case-T.bam.bai"),
            normal=BamSample("Case-N", "data/Case-N.bam", "data/Case-N.bam.bai"),
            reference=SageReference(
                "data/reference.fa", "data/reference.fa.fai", "data/reference.dict",
                high_confidence="data/high_confidence.bed", hotspots=f"data/{mode}.vcf",
                driver_panel="data/drivers.tsv", gene_data="data/ensembl_gene_data.csv",
                trans_exon_data="data/ensembl_trans_exon_data.csv",
            ),
            mode=mode,
            tumor_redux={"bqr": "calibration/Case-T.redux.bqr.tsv",
                         "jitter_params": "calibration/Case-T.redux.jitter_params.tsv",
                         "ms_table": "calibration/Case-T.redux.ms_table.tsv.gz"},
            normal_redux={"bqr": "calibration/Case-N.redux.bqr.tsv",
                         "jitter_params": "calibration/Case-N.redux.jitter_params.tsv",
                         "ms_table": "calibration/Case-N.redux.ms_table.tsv.gz"},
            resources=profile["resources"],
            image=os.environ.get("WORKFLOW_SIF"),
        ),
        key=mode,
        result_dir=mode,
    )
