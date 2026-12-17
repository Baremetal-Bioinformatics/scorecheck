"""Alternate scanner order across three paired timing runs on identical cached inputs."""

from verify7 import timed, check, run, read

if __name__ == "__main__":
    jobs = read("results/wave6.csv")
    for fn in [check, run, run, check, check, run]:
        out = timed(jobs, fn)
        for r, x in zip(jobs, out, strict=True):
            if fn == run:
                x = x[0]
            if {k: str(x.get(k, "")) for k in r} != r:
                raise ValueError(r["id"])
