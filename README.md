# gwflow-hmftools-sage

Supply tumor_redux and normal_redux together to use paired bqr, jitter_params, and ms_table outputs during variant calling.

Run SAGE 5.0.2 on paired, coordinate-sorted, indexed Illumina BAMs.
Use GRCh38, a matching FASTA, FAI, and dictionary, a panel BED, a
high-confidence BED, and the hotspot VCF for the selected mode. Each
BAM must have the declared sample name in every read group.

See [the workflow](example/workflow.py) for both calls. Pass the original
tumor and normal to both. In germline mode the task reverses the roles for
SAGE and restricts calling to the panel. Each task retains `vcf` and `tbi`.
Inspect FILTER before using a call.

Use an explicit panel BED. Omit both REDUX mappings to skip BQR and
microsatellite jitter adjustment. Use matching tables for each sample.
It does not estimate tumor-in-normal contamination. Scientific agreement
with nf-core/oncoanalyser has not been evaluated.

## Install for a workflow

Use the Conda command in the release notes on Linux x86-64 with Apptainer.
Set `GWFLOW_IMAGE_CACHE` to a shared writable directory if needed. Released
builds select the image by digest. For a development build, pass an absolute
SIF path as `image`. Supply cores, memory, and walltime in resources.

## Validate

With Samtools 1.25, run `python prepare.py` from example, then run
`gwflow -b local workers -n 2 --max-memory 4g` in another terminal there.
Run `gwflow -b local run` and `gwflow -b local wait`. The synthetic fixture
has a shared SNV at 30100 and a tumor-specific SNV at 50100. The fixture
exercises file handling and includes filtered calls.

Run `python -m unittest discover -s tests/unit` with the package installed.
See [release instructions](docs/releasing.md) for native image qualification.
