"""Deterministic, fully synthetic PLINK comparison. No input from participants."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import gzip
import csv
import re
import subprocess
from freeze10 import verify
from audit5 import write
from file_qc import check
from validation9 import screen
from prsqc import audit

TOOLS = Path("cache/v10").resolve()
SAMPLES = [f"S{i:02}" for i in range(12)]
CASES = (
    "baseline",
    "one_flip",
    "reverse",
    "scale",
    "omission",
    "shorter_model",
    "duplicate",
    "target_loss",
    "unknown_allele",
    "build",
    "spelling",
    "mapped_flip",
)


def dosage(i, j):
    return sha256(f"demo:{i}:{j}".encode()).digest()[0] % 3


def fixture(d, case):
    if case not in CASES:
        raise ValueError(case)
    n = 20
    score = []
    target = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=1,length=1000000>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(SAMPLES),
    ]
    ref = ["trait\tbuild\trsID\tchr\tpos\teffect_allele\tother_allele\tbeta\tp"]
    for j in range(1, n + 1):
        pos = 1000 * j
        key = f"rs{j}"
        ref.append(f"Demo\tGRCh37\t{key}\t1\t{pos}\tA\tG\t{j}\t1e-10")
        if case != "target_loss" or j != 20:
            gt = "\t".join(
                ("0/0", "0/1", "1/1")[dosage(i, j)] for i in range(len(SAMPLES))
            )
            target.append(f"1\t{pos}\t{key}\tG\tA\t.\tPASS\t.\tGT\t{gt}")
        if j == 20 and case in ("omission", "shorter_model"):
            continue
        w = (
            -j
            if case == "reverse" or (j == 20 and case == "one_flip")
            else j * 2
            if case == "scale"
            else j
        )
        allele = "T" if j == 20 and case == "unknown_allele" else "A"
        score.append([key, 1, pos + int(case == "build"), allele, "G", w])
    if case == "duplicate":
        score.append(score[-1].copy())
    declared = 20 if case == "omission" else len(score)
    (d / "target.vcf").write_text("\n".join(target) + "\n")
    (d / "ref.tsv").write_text("\n".join(ref) + "\n")
    for side in ("original", "GRCh37", "GRCh38"):
        hm = side != "original"
        lines = [
            "#pgs_id=DEMO",
            "#pgp_id=SIM",
            "#genome_build=GRCh37",
            "#weight_type=beta",
            f"#variants_number={declared}",
        ]
        if hm:
            lines.append("#HmPOS_build=" + side)
        lines.append(
            "rsID\tchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight"
            + ("\thm_source\thm_rsID\thm_chr\thm_pos" if hm else "")
        )
        for row in score:
            a = row.copy()
            if hm:
                p = int(a[0][2:]) * 1000 + int(side == "GRCh38")
                if case == "spelling" and a[0] == "rs20" and side == "GRCh37":
                    a[2] = p = "2e4"
                if case == "mapped_flip" and a[0] == "rs20":
                    a[5] *= -1
                a.extend(["ENSEMBL", a[0], 1, p])
            lines.append("\t".join(map(str, a)))
        (d / f"DEMO.{side}.gz").write_bytes(
            gzip.compress(("\n".join(lines) + "\n").encode(), mtime=0)
        )
    return dict(id="DEMO", publication="SIM", rank=1, declared=declared)


def diagnostics(d, case):
    rec = fixture(d, case)
    f = check(rec, d)
    a = audit(d / "DEMO.original.gz", d / "ref.tsv", "Demo", "GRCh37", policy="primary")
    return dict(
        case=case,
        file_review=f["review"],
        comparison=f["comparison"],
        assembly=screen(d / "DEMO.GRCh37.gz", d / "DEMO.GRCh38.gz", "DEMO"),
        direction=a["primary"],
        matched=a["primary_n"],
        inverse=a["primary_inverse"],
    )


def project(d, side):
    with gzip.open(d / f"DEMO.{side}.gz", "rt") as f:
        entries = list(
            csv.DictReader(
                (line for line in f if not line.startswith("#")), delimiter="\t"
            )
        )
    (d / "weights.tsv").write_text(
        "".join(
            f"{r['rsID']}\t{r['effect_allele']}\t{r['effect_weight']}\n"
            for r in entries
        )
    )
    return len(entries)


def run(d, name, case, side):
    second = name == "plink2"
    cmd = [
        str(TOOLS / name),
        "--vcf",
        "target.vcf",
        "--threads",
        "1",
        "--memory",
        "1024",
        "--score",
        "weights.tsv",
        "1",
        "2",
        "3",
    ]
    cmd += (
        ["cols=+scoresums", "no-mean-imputation", "list-variants"]
        if second
        else ["sum"]
    )
    r = subprocess.run(
        cmd + ["--out", name],
        cwd=d,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    (TOOLS / f"{case}.{side}.{name}.log").write_text(r.stdout)
    if r.returncode:
        if case != "duplicate" or not any(
            x in r.stdout.lower() for x in ["duplicate", "multiple", "more than once"]
        ):
            raise ValueError(r.stdout[-550:])
        return None, 0
    count = int(
        re.search(
            r"--score: (\d+) (?:valid predictors loaded|variants processed)", r.stdout
        )[1]
    )
    table = (
        (d / (name + (".sscore" if second else ".profile"))).read_text().splitlines()
    )
    header = table[0].lstrip("#").split()
    k = header.index("SCORE1_SUM" if second else "SCORESUM")
    data = {
        line.split()[header.index("IID")]: float(line.split()[k]) for line in table[1:]
    }
    if len(table) != len(SAMPLES) + 1 or set(data) != set(SAMPLES):
        raise ValueError(table[:2])
    return [data[i] for i in SAMPLES], count


def oracle(case):
    if case == "duplicate":
        return None
    baseline = [
        sum(j * dosage(i, j) for j in range(1, 21)) for i in range(len(SAMPLES))
    ]
    if case == "reverse":
        return [-x for x in baseline]
    if case == "scale":
        return [2 * x for x in baseline]
    k = (
        2
        if case == "one_flip"
        else 1
        if case in ("target_loss", "omission", "shorter_model", "unknown_allele")
        else 0
    )
    return [x - 20 * k * dosage(i, 20) for i, x in enumerate(baseline)]


def compare():
    verify()
    reports = []
    for name in ["plink", "plink2"]:
        exe = TOOLS / name
        reports.append(
            dict(
                tool=name,
                version=subprocess.check_output([exe, "--version"], text=True).strip(),
                sha256=sha256(exe.read_bytes()).hexdigest(),
            )
        )
    write(Path("results/tools10.csv"), reports)
    for case in CASES:
        with TemporaryDirectory() as tmp:
            d = Path(tmp)
            info = diagnostics(d, case)
            for side in ("original", "GRCh37"):
                row = dict(info, side=side, terms=project(d, side))
                expected = oracle(
                    "one_flip" if case == "mapped_flip" and side == "GRCh37" else case
                )
                for name in ("plink", "plink2"):
                    values, count = run(d, name, case, side)
                    if values != expected or count != (
                        0
                        if values is None
                        else row["terms"]
                        - int(case in ("target_loss", "unknown_allele"))
                    ):
                        raise ValueError((case, side, name, values, count, expected))
                    row[name] = (
                        "duplicate_rejected" if values is None else "sum_verified"
                    )
                    row[name + "_used"] = count if values is not None else ""
                row["changed_vs_baseline"] = (
                    ""
                    if values is None
                    else sum(
                        a != b for a, b in zip(values, oracle("baseline"), strict=True)
                    )
                )
                row["sum_vector"] = (
                    "" if values is None else "|".join(str(int(x)) for x in values)
                )
                yield row


if __name__ == "__main__":
    write(Path("results/comparison10.csv"), list(compare()))
