"""Run the native pgsc_calc scoring path on synthetic cases only."""

import gzip
import os
from pathlib import Path
import subprocess
from concurrent.futures import ThreadPoolExecutor
from compare10 import fixture, TOOLS
from prsqc import digest
from expansion import read

ROOT = Path("cache/v12").resolve()


def run(r):
    case, side = r["case"], r["side"]
    d = ROOT / (case + "." + side)
    d.mkdir()
    fixture(d, case)
    raw = gzip.decompress((d / f"DEMO.{side}.gz").read_bytes())
    (d / "demo.txt").write_bytes(b"#pgs_name=Demo\n#trait_reported=synthetic\n" + raw)
    (d / "target.vcf.gz").write_bytes(
        gzip.compress((d / "target.vcf").read_bytes(), mtime=0)
    )
    (d / "samples.csv").write_text(
        f"sampleset,path_prefix,chrom,format\nDemo,{d}/target,1,vcf\n"
    )
    env = dict(
        os.environ,
        PATH=f"{ROOT}/env/bin:{TOOLS}:" + os.environ["PATH"],
        NXF_HOME=str(ROOT / "nxf"),
        NXF_ANSI_LOG="false",
        NXF_OFFLINE="true",
        NXF_OPTS="-Xmx1g -XX:ActiveProcessorCount=3",
    )
    with (d / "run.log").open("w") as log:
        code = subprocess.call(
            [
                "nextflow",
                "run",
                str(ROOT / "pgsc_calc-2.3.0"),
                "--input",
                "samples.csv",
                "--scorefile",
                str(d / "demo.txt"),
                "--target_build",
                "GRCh37",
                "--only_score",
                "--outdir",
                "out",
                "--max_cpus",
                "2",
            ],
            cwd=d,
            env=env,
            stdout=log,
            stderr=subprocess.STDOUT,
        )
    (d / "exit").write_text(str(code))
    print(case, side, code, flush=True)


if __name__ == "__main__":
    if digest(
        ROOT / "pipeline.tgz"
    ) != "f7685b30177f0f37bbe8d3baee885563ce935b271ff75be3e15215fea28d81f4" or digest(
        TOOLS / "plink2"
    ) != next(
        r["sha256"] for r in read("results/tools10.csv") if r["tool"] == "plink2"
    ):
        raise ValueError("Archive or PLINK changed")
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(run, read("results/comparison10.csv")))
