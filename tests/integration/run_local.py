"""Exercise the same workflow a user runs, against a fresh Conda installation."""

import argparse
import gzip
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from importlib.metadata import version
from importlib.resources import files
from pathlib import Path

from gwf.backends.local import get_socket_path

ROOT = Path(__file__).resolve().parents[2]
GWFLOW = Path(sys.prefix, "bin", "gwflow")
MODES = ("somatic", "germline")


def container(work, image, *args):
    return subprocess.check_output([
        "apptainer", "exec", "--cleanenv", "--bind", f"{work}:/fixture", "--pwd", "/fixture",
        str(image), "micromamba", "run", "-p", "/opt/conda/envs/runtime", *args,
    ], text=True)


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def exercise(work, image):
    def check(mode):
        path = work / "results" / mode / f"Case-T.sage.{mode}.vcf.gz"
        with gzip.open(path, "rt") as stream:
            rows = [line.rstrip().split("\t") for line in stream if not line.startswith("##")]
        expected = ["Case-N", "Case-T"] if mode == "somatic" else ["Case-T", "Case-N"]
        assert rows[0][-2:] == expected
        site = ("50100", "A", "C") if mode == "somatic" else ("30100", "G", "T")
        # A hotspot would be callable even if the driver gene failed to resolve.
        assert any((r[1], r[3], r[4]) == site and "TIER=PANEL" in r[7].split(";")
                   for r in rows[1:]), (mode, rows[1:])
        with gzip.open(str(path) + ".tbi", "rb") as stream:
            assert stream.read(4) == b"TBI\x01"

    def run():
        gwflow("run")
        gwflow("wait", "--interval", "1", "--timeout", "600")
        attempts = {}
        for mode in MODES:
            check(mode)
            row, = json.loads(gwflow("status", "sage__" + mode, "--json").stdout)["tasks"]
            assert row["next_action"] == "reuse" and row["attempt_id"], row
            attempts[mode] = row["attempt_id"]
        return attempts

    first = run()
    panel_sites = {}
    for mode, position in (("somatic", 50100), ("germline", 30100)):
        path = f"results/{mode}/Case-T.sage.{mode}.vcf.gz"
        line = container(work, image, "tabix", path, f"chr21:{position}-{position}")
        assert "TIER=PANEL" in line.split("\t")[7].split(";"), line
        panel_sites[mode] = position
    for mode in MODES:
        gwflow("clean", "sage__" + mode, "--delete")
        check(mode)
    assert run() == first
    with (work / "data/somatic.vcf").open("a") as out:
        print("chr21\t55000\t.\tA\tG\t.\tPASS\t.", file=out)
    changed = run()
    assert first["germline"] == changed["germline"]
    assert first["somatic"] != changed["somatic"]
    # Both modes depend on each sample's calibration.
    table = work / "calibration/Case-T.redux.jitter_params.tsv"
    rows = table.read_text().splitlines()
    table.write_text("\n".join([rows[0], *reversed(rows[1:])]) + "\n")
    recalibrated = run()
    assert all(changed[mode] != recalibrated[mode] for mode in MODES)
    # Each file independently invalidates both modes, even with the two sites still in the panel.
    previous = recalibrated
    panel_attempts = {}
    for name, old, new in (("drivers.tsv", "TEST21\tTRUE", "TEST21\tFALSE"),
                           ("ensembl_gene_data.csv", "q22", "q23"),
                           ("ensembl_trans_exon_data.csv", "50999", "50996")):
        path = work / "data" / name
        path.write_text(path.read_text().replace(old, new))
        current = run()
        assert all(previous[mode] != current[mode] for mode in MODES), name
        panel_attempts[name] = current
        previous = current
    return {"initial_attempts": first, "changed_attempts": changed, "recalibrated": recalibrated,
            "indexed_TEST21_panel_sites": panel_sites, "panel_attempts": panel_attempts}


def setup(work, image):
    container(work, image, "python", "-Ic", (ROOT / "example/prepare.py").read_text())
    assert {path.name for path in (work / "data").glob("*.bed*")} == {"high_confidence.bed"}
    shutil.copytree(ROOT / "example/calibration", work / "calibration")
    for name in ("workflow.py", "profile.toml"):
        shutil.copy(ROOT / "example" / name, work)
    package = files("gwflow_hmftools_sage")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-hmftools-sage"),
        "genomics": version("gwflow-genomics"),
        "sif_sha256": sha,
        "image_registry_ref": manifest.get("runtime", {}).get("registry_ref"),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--image", required=True, type=Path, help="Path to the cluster's Apptainer runtime SIF")
    parser.add_argument("--workdir", required=True, type=Path, help="Empty or new scratch directory")
    args = parser.parse_args()
    if not __debug__:
        parser.error("The fixture requires Python assertions enabled")
    if platform.system() != "Linux" or platform.machine() != "x86_64" or sys.version_info[:2] != (3, 12):
        parser.error("Use native x86-64 Linux with Python 3.12")
    image = args.image.resolve(strict=True)
    if not image.is_file():
        parser.error("--image must name a local SIF file")
    if not os.access(GWFLOW, os.X_OK) or not shutil.which("apptainer"):
        parser.error("Install gwflow in the active Python environment and put apptainer on PATH")
    work = args.workdir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        parser.error("--workdir must be empty")
    os.chdir(work)
    evidence = setup(work, image)
    if evidence["image_registry_ref"]:
        os.environ.pop("WORKFLOW_SIF", None)
        cache = work / "image-cache"
        os.environ["GWFLOW_IMAGE_CACHE"] = str(cache)
    else:
        os.environ["WORKFLOW_SIF"] = str(image)
    gwflow("config", "set", "backend", "local")
    with (work / "workers.log").open("w") as log:
        worker = subprocess.Popen([GWFLOW, "-b", "local", "workers", "-n", "2", "--max-memory", "4g"],
                                  stdout=log, stderr=subprocess.STDOUT)
        try:
            socket = get_socket_path(str(work))
            deadline = time.monotonic() + 30
            while not socket.is_socket():
                if worker.poll() is not None or time.monotonic() > deadline:
                    raise RuntimeError(f"Local worker startup failed. See {work / 'workers.log'}")
                time.sleep(0.1)
            evidence.update(exercise(work, image))
            if evidence["image_registry_ref"]:
                cached, = cache.glob("*.sif")
                with cached.open("rb") as stream:
                    evidence["cached_sif_sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
                assert evidence["cached_sif_sha256"] == evidence["sif_sha256"], cached
        finally:
            worker.terminate()
            worker.wait(timeout=30)
    (work / "fixture-evidence.json").write_text(json.dumps(evidence, indent=2) + "\n")
    print(f"Fixture passed. Results and logs are in {work}")


if __name__ == "__main__":
    main()
