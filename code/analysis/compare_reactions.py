#!/usr/bin/env python3
"""Summarize exact reaction identifier overlap from a TSV or a pair of MATLAB models."""
import argparse
import csv
from pathlib import Path

def model_ids(path, variable):
    import numpy as np
    from scipy.io import loadmat
    try:
        model = loadmat(path, variable_names=[variable], squeeze_me=True, struct_as_record=False)[variable]
        ids = [str(item) for item in np.atleast_1d(model.rxns)]
    except NotImplementedError:
        import h5py
        with h5py.File(path) as mat:
            ids = ["".join(chr(c) for c in np.asarray(mat[ref]).flat) for ref in mat[variable]["rxns"][()].flat]
    if len(ids) != len(set(ids)):
        raise ValueError(f"Duplicate reaction identifier in {path}")
    return set(ids)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("analysis",choices=["brown_swiss_v3","redgem"])
    p.add_argument("--models",nargs=4,metavar=("LEFT_MAT","LEFT_VARIABLE","RIGHT_MAT","RIGHT_VARIABLE"))
    a=p.parse_args()
    labels = ("generic_v3","brown_swiss_v3") if a.analysis=="brown_swiss_v3" else ("cow","human")
    if a.models:
        lp,lv,rp,rv=a.models
        left,right=model_ids(lp,lv),model_ids(rp,rv)
    else:
        path=Path(__file__).resolve().parents[2]/"data"/"workflow_inputs"/f"{a.analysis}_reaction_membership.tsv"
        with path.open() as f:
            rows=list(csv.DictReader(f,delimiter="\t"))
        if len({r["reaction_id"] for r in rows})!=len(rows):
            raise ValueError(f"Duplicate reaction in {path}")
        left,right=({r["reaction_id"] for r in rows if r[label]=="1"} for label in labels)
    print(f"{labels[0]}\t{len(left)}\n{labels[1]}\t{len(right)}\nshared\t{len(left&right)}\nleft_only\t{len(left-right)}\nright_only\t{len(right-left)}")
if __name__=="__main__":
    main()
