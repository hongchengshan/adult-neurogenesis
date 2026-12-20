#!/usr/bin/env python3

from pathlib import Path
import subprocess

WORKDIR = "/public/work/Personal/yiyaoran/44.coverage_plot"
ENV_DIR = "/public/work/Personal/wangkailai/Software/Anaconda/envs/scRNA"

RAW_DIR = f"{WORKDIR}/data/raw"
EXTRACT_DIR = f"{RAW_DIR}/raw_tar"
PROCESSED_DIR = f"{WORKDIR}/data/processed"
RAW_TAR = f"{RAW_DIR}/GSE262321_RAW.tar"

BGZIP = f"{ENV_DIR}/bin/bgzip"
TABIX = f"{ENV_DIR}/bin/tabix"

RAW_SAMPLE1 = f"{EXTRACT_DIR}/GSM8163335_sample_1_whole_telencephalon_atac_fragments.tsv.gz"
RAW_SAMPLE2 = f"{EXTRACT_DIR}/GSM8163336_sample_2_coronal_section_atac_fragments.tsv.gz"

FRAG_SAMPLE1 = f"{PROCESSED_DIR}/sample_1.fragments.tsv.gz"
FRAG_SAMPLE2 = f"{PROCESSED_DIR}/sample_2.fragments.tsv.gz"


def prepare_fragment(raw_path, fragment_path):
    with open(fragment_path, "wb") as output:
        with subprocess.Popen(["zcat", raw_path], stdout=subprocess.PIPE) as source:
            try:
                subprocess.run(
                    [BGZIP, "-@", "4", "-c"],
                    stdin=source.stdout,
                    stdout=output,
                    check=True,
                )
            finally:
                source.stdout.close()
            returncode = source.wait()
            if returncode:
                raise subprocess.CalledProcessError(returncode, source.args)
    subprocess.run([TABIX, "-p", "bed", fragment_path], check=True)


def main():
    Path(EXTRACT_DIR).mkdir(parents=True, exist_ok=True)
    Path(PROCESSED_DIR).mkdir(parents=True, exist_ok=True)
    subprocess.run(["tar", "-xf", RAW_TAR, "-C", EXTRACT_DIR], check=True)

    for path in (
        FRAG_SAMPLE1, f"{FRAG_SAMPLE1}.tbi",
        FRAG_SAMPLE2, f"{FRAG_SAMPLE2}.tbi",
    ):
        Path(path).unlink(missing_ok=True)

    prepare_fragment(RAW_SAMPLE1, FRAG_SAMPLE1)
    prepare_fragment(RAW_SAMPLE2, FRAG_SAMPLE2)

if __name__ == "__main__":
    main()
