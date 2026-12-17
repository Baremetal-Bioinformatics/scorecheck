"""Compare two related LDL scores with two assemblies and one reference locus."""

from pathlib import Path
import json
from audit5 import assemble, write
from intent import pinned
from source6 import catalog
from prsqc import rows
from catalog_scan import url
from mapping5 import extract

FOLDER = Path("cache/v6")
SCORES = {
    "PGS000340": "49cae2883055bce4104f094302890f1270050302ed5615ccd1f63a1cd8b83f09",
    "PGS003403": "3270b2f32e796bbef1302de40de3ea6d9e437035f82d24a4b358942f8f3f974d",
}
REFS = {
    "GRCh37": (
        "https://grch37.rest.ensembl.org/variation/human/rs6511720?content-type=application/json",
        "fbbbbb27787ab541aab46c2a034527752f656d3f415d9a6b81f549eb21712bc0",
    ),
    "GRCh38": (
        "https://rest.ensembl.org/variation/human/rs6511720?content-type=application/json",
        "cf2c293b896b7c2b560f75dc6ac86a592c77ac2cc7be255aee9402b558bba440",
    ),
}


def compare():
    FOLDER.mkdir(exist_ok=True, parents=True)
    refs = {}
    for assembly, (link, sha) in REFS.items():
        fn = "rs6511720.json" if assembly == "GRCh37" else "rs6511720.38.json"
        d = json.loads(pinned(FOLDER / fn, link, sha).read_text())
        c, p, a = extract(d, "rs6511720", assembly)
        if set(a.split("/")) != {"G", "T"}:
            raise ValueError("Alleles differ")
        refs[assembly] = c + ":" + p
    _, reports = assemble()
    for i, sha in SCORES.items():
        link = url(i, "GRCh37").replace("GRCh37", "GRCh38")
        meta = {}
        other = list(rows(pinned(FOLDER / (i + ".gz"), link, sha), meta))
        if meta["HmPOS_build"] != "GRCh38" or meta["pgs_id"] != i:
            raise ValueError(i)
        for r, s in zip(catalog(i, reports), other, strict=True):
            if any(r[k] != s[k] for k in r if not k.startswith("hm_")):
                raise ValueError("Source changed")
            if not (r["rsID"] == s["hm_rsID"] == r["hm_rsID"]):
                raise ValueError("Changed ID")
            marker = r["rsID"] == "rs6511720"
            if marker and {r["effect_allele"], r["other_allele"]} != {"G", "T"}:
                raise ValueError("Allele mismatch")
            yield dict(
                id=i,
                rsID=r["rsID"],
                declared_build=meta["genome_build"],
                original=r["chr_name"] + ":" + r["chr_position"],
                harmonized=r["hm_chr"] + ":" + r["hm_pos"],
                GRCh38=s["hm_chr"] + ":" + s["hm_pos"],
                ensembl=refs["GRCh37"] if marker else "",
                ensembl38=refs["GRCh38"] if marker else "",
            )


if __name__ == "__main__":
    write(Path("results/reference6.csv"), list(compare()))
