"""Score every variant with SpliceAI and write data/interim/spliceai.csv"""

import subprocess
import pandas as pd
from config import FINDLAY_CSV, SPLICEAI_CSV, INTERIM, GENOME_FASTA

VCF_IN = INTERIM / "variants.vcf"
VCF_OUT = INTERIM / "variants.spliceai.vcf"
ANNOTATION = "grch37"

def write_vcf(df: pd. DataFrame) -> None:
    """Write a minimal VCF of the variants for SpliceAI to score."""

    with VCF_IN.open("w") as fh:
        fh.write("##fileformat=VCFv4.2\n##contig=<ID=17>\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for r in df.itertuples():
            fh.write(f"{r.chrom}\t{r.pos}\t.\t{r.ref}\t{r.alt}\t.\t.\t.\n")
    print(f"wrote {VCF_IN} ({len(df)} variants)")

def run_spliceai() -> None:
    """Invoke the SpliceAI CLI on the VCF"""
    cmd = ["spliceai", "-I", str(VCF_IN), "-O", str(VCF_OUT), "-R", str(GENOME_FASTA), "-A", ANNOTATION]
    print(" ".join(cmd))
    subprocess.run(cmd, check=True)

def parse() -> pd.DataFrame:
    """Parse the four delta scores out of the INFO field and take the max."""
    rows = []
    with VCF_OUT.open() as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.rstrip("\n").split("\t")
            deltas = [float("nan")] * 4
            for entry in f[7].split(";"):
                if entry.startswith("SpliceAI="):
                    parts = entry[len("SpliceAI="):].split("|")
                    if len(parts) >= 6:
                        deltas = [float(x) for x in parts[2:6]]
                    break
            rows.append(dict(chrom=f[0], pos=int(f[1]), ref=f[3], alt=f[4], 
                             ds_ag=deltas[0], ds_a1=deltas[1],
                             ds_dg=deltas[2], ds_d1 = deltas[3]))
    out = pd.DataFrame(rows)
    out["spliceai_max_delta"] = out[["ds_ag", "ds_al", "ds_dg", "ds_dl"]].max(axis=1)
    return out

def main() -> None:
    df = pd.read_csv(FINDLAY_CSV)
    write_vcf(df[["chrom", "pos", "ref", "alt"]].drop_duplicates())
    run_spliceai()
    scored = parse()
    scored.to_csv(SPLICEAI_CSV, index = False)
    print(f"wrote {SPLICEAI_CSV} ({len(scored)} rows)")
    print(scored["spliceai_max_delta"].describe())

if __name__ == "__main__":
    main()