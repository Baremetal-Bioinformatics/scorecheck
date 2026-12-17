from pathlib import Path
import subprocess
from compare10 import fixture, TOOLS, SAMPLES
from prsqc import rows, digest
from fetch11 import ROOT
from expansion import read
from audit5 import write
from tempfile import TemporaryDirectory

PRS = (ROOT / "PRSice_mac").resolve()


def prepare(d, case):
    fixture(d, case)
    subprocess.run(
        [
            TOOLS / "plink2",
            "--vcf",
            "target.vcf",
            "--make-bed",
            "--threads",
            "1",
            "--memory",
            "1024",
            "--out",
            "target",
        ],
        cwd=d,
        check=True,
        stdout=subprocess.DEVNULL,
    )


def run(d, side, location):
    with (d / "base").open("w") as f:
        keys = ["rsID", "effect_allele", "other_allele", "effect_weight"]
        if location:
            keys += ["chr_name", "chr_position"]
        print("SNP A1 A2 BETA P" + (" CHR BP" if location else ""), file=f)
        for r in rows(d / f"DEMO.{side}.gz", {}):
            print(*[r[k] for k in keys[:4]], "1e-10", *[r[k] for k in keys[4:]], file=f)
    return subprocess.run(
        [
            PRS,
            *"--base base --target target --no-clump --no-regress --beta --stat BETA --score sum --bar-levels 1 --fastscore --all-score --print-snp --thread 1 --out result".split(),
        ],
        cwd=d,
        text=True,
        capture_output=True,
    )


def scores(path):
    header, *lines = path.read_text().splitlines()
    table = [line.split() for line in lines]
    if (
        header.split() != ["FID", "IID", "Pt_1"]
        or sorted(row[1] for row in table) != SAMPLES
    ):
        raise ValueError("sample mismatch")
    values = {i: int(v) for _, i, v in table}
    return "|".join(str(values[i]) for i in SAMPLES)


def outcome(d, p):
    if p.returncode:
        for reason, phrase in [
            ("duplicate", "duplicated SNP ID"),
            ("coordinate", "Invalid loci"),
            ("no_match", "No vairant remained"),
        ]:
            if phrase in p.stderr + p.stdout:
                return reason, "", ""
        raise RuntimeError(p.stderr[-300:])
    used = [line.split()[1] for line in (d / "result.snp").read_text().splitlines()[1:]]
    if len(set(used)) != len(used) or int(
        (d / "result.prsice").read_text().split()[-1]
    ) != len(used):
        raise ValueError("marker list")
    return "scored", len(used), scores(d / "result.all_score")


def compare():
    if digest(
        PRS
    ) != "fb7a49ebdaa49c23099d2359ee2d489235102e0d76a4324f761c4306eb700408" or digest(
        TOOLS / "plink2"
    ) != next(
        r["sha256"] for r in read("results/tools10.csv") if r["tool"] == "plink2"
    ):
        raise ValueError("tool changed")
    for ref in read("results/comparison10.csv"):
        case, side = ref["case"], ref["side"]
        for location in (False, True):
            with TemporaryDirectory() as tmp:
                d = Path(tmp)
                prepare(d, case)
                proc = run(d, side, location)
                status, n, v = outcome(d, proc)
                yield dict(
                    case=case,
                    side=side,
                    mode="coordinates" if location else "id",
                    exit_code=proc.returncode,
                    status=status,
                    used=n,
                    sum_vector=v,
                    agreement=("same" if v == ref["sum_vector"] else "different")
                    if v and ref["sum_vector"]
                    else "unscored",
                )


if __name__ == "__main__":
    write(Path("results/comparison11.csv"), list(compare()))
