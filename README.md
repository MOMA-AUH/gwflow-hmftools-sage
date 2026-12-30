# gwflow-hmftools-sage

Run SAGE 5.0.2 on paired, coordinate-sorted, indexed Illumina BAMs.
Use GRCh38, a matching FASTA, FAI, and dictionary, a calling panel, a
high-confidence BED, and the hotspot VCF for the selected mode. Each
BAM must have the declared sample name in every read group.

See [the workflow](example/workflow.py) for both calls. Pass the original
tumor and normal to both. In germline mode the task reverses the roles for
SAGE and restricts calling to the panel. Each task retains `vcf` and `tbi`.
Inspect FILTER before using a call.

Supply `tumor_redux` and `normal_redux` together with the matching `bqr`,
`jitter_params`, and `ms_table` outputs for each sample. Omit both mappings
to skip BQR and microsatellite jitter adjustment. The task does not
estimate tumor-in-normal contamination. Scientific agreement
with nf-core/oncoanalyser has not been evaluated.

## Choose the calling panel

For HMF GRCh38 resources 3.0.1--3, point `common` at the bundle's `common/`
directory. Supply the driver TSV and the two matching Ensembl tables together.

```python
reference = SageReference(
    fasta, fai, sequence_dict,
    high_confidence=high_confidence_bed, hotspots=mode_hotspots,
    driver_panel=common / "DriverGenePanel.38.tsv",
    gene_data=common / "ensembl_data/ensembl_gene_data.csv",
    trans_exon_data=common / "ensembl_data/ensembl_trans_exon_data.csv",
)
```

gwflow tracks the three files separately and stages the two CSVs together
under their canonical names. [SAGE 5.0.2](https://github.com/hartwigmedical/hmftools/blob/sage-v5.0.2/sage/src/main/java/com/hartwig/hmftools/sage/ReferenceData.java)
builds the panel from canonical transcripts and adds hotspots. This mode
requires neither a panel BED nor a coverage BED. Keep the high-confidence
BED and use the hotspot VCF for each mode.

Existing BED calls can continue to use
`SageReference(fasta, fai, sequence_dict, panel_bed, high_confidence_bed, mode_hotspots)`.
Omit all three driver inputs in that case. Switching panels can change
the regions called.

## Install for a workflow

Use the Conda command in the release notes on Linux x86-64 with Apptainer.
Set `GWFLOW_IMAGE_CACHE` to a shared writable directory if needed. Released
builds select the image by digest. For a development build, pass an absolute
SIF path as `image`. Supply cores, memory, and walltime in resources.

## Validate

With Samtools 1.25, run `python prepare.py` from example, then run
`gwflow -b local workers -n 2 --max-memory 4g` in another terminal there.
Run `gwflow -b local run` and `gwflow -b local wait`. The synthetic fixture
has a shared SNV at 30100 and a tumor-specific SNV at 50100. Both lie in
the invented TEST21 exon, away from hotspots. The integration test queries
both indexes and checks for `TIER=PANEL`. These calls are filtered.

Run `python -m unittest discover -s tests/unit` with the package installed.
See [release instructions](docs/releasing.md) for native image qualification.
