#!/usr/bin/env python3
"""Run the study's protein-guided NCBI EGAPx Brown Swiss annotation."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--genome",type=Path,required=True)
    p.add_argument("--egapx",type=Path,required=True,help="Path to EGAPx ui/egapx.py")
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    genome=a.genome.resolve(strict=True)
    script=a.egapx.resolve(strict=True)
    work=a.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    config=work/"brown_swiss_protein_guided.yaml"
    config.write_text(f"genome: {json.dumps(str(genome))}\ntaxid: 9913\nprotein_aligner_name: prosplign\n")
    subprocess.run([sys.executable,str(script),str(config),"--data-version","egapxsupportdata_20251017","--executor","singularity",
                    "--workdir",str(work/"nextflow"),"--output",str(a.output.resolve())],cwd=work,check=True)
if __name__=="__main__":
    main()
