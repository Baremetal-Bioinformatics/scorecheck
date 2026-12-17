"""Second tokenizer for all pairs, including non-alerts and lexical position changes."""

from concurrent.futures import ProcessPoolExecutor
import argparse
import time
from decimal import Decimal, InvalidOperation
from pathlib import Path
from audit5 import write
from expansion import read
from recheck8 import header
from wave8 import ready, paths
from wave9 import plan
from prsqc import digest

CACHE = Path("cache/v9/pairs")
CHECKS = CACHE.parent / "independent"


def same_position(left, right):
    try:
        a, b = Decimal(left), Decimal(right)
        return a.is_finite() and b.is_finite() and 0 < a == b == b.to_integral_value()
    except InvalidOperation:
        return False


def recheck(r):
    import pandas as pd

    a, b = paths(r)
    if digest(a) != r["original_sha256"] or digest(b) != r["GRCh37_sha256"]:
        raise ValueError("Input drift")

    def chunks(path):
        return pd.read_csv(
            path,
            sep="\t",
            comment="#",
            dtype=str,
            na_filter=False,
            chunksize=50000,
            engine="c",
        )

    n = changed = binary = sign = 0
    maximum = Decimal(0)
    diagnostics = []
    frequency_spellings = 0
    with chunks(a) as original, chunks(b) as mapped:
        for x, y in zip(original, mapped, strict=True):
            n += len(x)
            left, right = x.pop("effect_weight"), y.pop("effect_weight")
            if "chr_position" in x:
                orig, mapped_pos = x.pop("chr_position"), y.pop("chr_position")
                for idx in orig.index[orig != mapped_pos]:
                    s, t = orig.at[idx], mapped_pos.at[idx]
                    if not same_position(s, t):
                        raise ValueError("Numeric position mismatch " + r["id"])
                    diagnostics.append(
                        dict(
                            id=r["id"],
                            ordinal=idx + 1,
                            chrom=x.at[idx, "chr_name"],
                            original=s,
                            harmonized=t,
                            hm_pos=y.at[idx, "hm_pos"],
                            weight=left.at[idx],
                            integer_text=int(
                                y.at[idx, "hm_pos"].isascii()
                                and y.at[idx, "hm_pos"].isdigit()
                            ),
                        )
                    )
            for k in [
                col
                for col in x
                if col == "allelefrequency_effect"
                or col.startswith("allelefrequency_effect_")
            ]:
                for s, t in zip(x.pop(k), y.pop(k), strict=True):
                    if s != t:
                        if Decimal(s) != Decimal(t):
                            raise ValueError("Numeric frequency mismatch " + r["id"])
                        frequency_spellings += 1
            if set(x) != set(k for k in y if not k.startswith("hm_")) or not x.equals(
                y[list(x)]
            ):
                raise ValueError("Source fields differ " + r["id"])
            for s, t in zip(left, right, strict=True):
                if s == t:
                    continue
                u, v = Decimal(s), Decimal(t)
                if u == v:
                    continue
                changed += 1
                maximum = max(maximum, abs(u - v))
                binary += float(u) != float(v)
                sign += (u > 0) - (u < 0) != (v > 0) - (v < 0)
    if n != int(r["original_rows"]) or n != int(r["GRCh37_rows"]):
        raise ValueError("Row mismatch")
    if r["weight_changes"] or not diagnostics:
        if (changed, maximum, binary, sign) != tuple(
            Decimal(r[k] or "0")
            for k in "weight_changes max_abs_delta binary64_changes sign_changes".split()
        ):
            raise ValueError("Weight mismatch")
    if (changed or diagnostics) and r["comparison"] != "rows_differ":
        raise ValueError("Unflagged row difference")
    return dict(
        id=r["id"],
        header_original=header(a),
        header_mapped=header(b),
        rows_each=n,
        decimal_changes=changed,
        max_delta=maximum,
        binary64_changes=binary,
        sign_changes=sign,
        position_spellings=len(diagnostics),
        frequency_spellings=frequency_spellings,
    ), diagnostics


def publish_positions(path, positions):
    if positions:
        write(path, positions)
    else:
        temp = path.with_suffix(".part")
        temp.write_text(
            "id,ordinal,chrom,original,harmonized,hm_pos,weight,integer_text\n"
        )
        temp.replace(path)


def run(wait):
    jobs = plan()
    start = time.monotonic()
    completed = {}
    CHECKS.mkdir(exist_ok=True, parents=True)
    pending = {j["id"]: j for j in jobs}
    running = {}
    with ProcessPoolExecutor(2) as pool:
        while pending or running:
            for i in list(running):
                if running[i].done():
                    result, details = running.pop(i).result()
                    completed[i] = (result, details)
                    write(CHECKS / (i + ".csv"), [result])
                    print(
                        i,
                        result["decimal_changes"],
                        result["position_spellings"],
                        result["frequency_spellings"],
                        flush=True,
                    )
            for i in list(pending):
                if ready(pending[i], CACHE):
                    (row,) = read(CACHE / (i + ".csv"))
                    running[i] = pool.submit(recheck, row)
                    del pending[i]
            if not running and time.monotonic() - start >= wait:
                break
            if running or pending:
                time.sleep(3)
    if len(completed) != len(jobs):
        raise ValueError("Incomplete independent check")
    write(Path("results/recheck9.csv"), [completed[j["id"]][0] for j in jobs])
    positions = [d for j in jobs for d in completed[j["id"]][1]]
    publish_positions(Path("results/positions9.csv"), positions)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--wait", type=int, default=0)
    run(parser.parse_args().wait)
