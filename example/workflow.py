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
            reference=SageReference("data/reference.fa", "data/reference.fa.fai",
                                    "data/reference.dict", "data/panel.bed", "data/confidence.bed",
                                    f"data/{mode}.vcf"),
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
