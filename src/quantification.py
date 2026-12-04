"""Educational RNA-seq abundance estimation using equivalence classes.

EM estimates fragment fractions under a simplified uniform-compatibility
likelihood. Effective-length correction converts fragment fractions to
relative transcript abundance (TPM). This is not a replacement for Salmon.
"""
import argparse
import csv
import json
import math
from pathlib import Path

def tpm(counts, lengths):
    if len(counts)!=len(lengths) or not counts:
        raise ValueError("Counts and lengths must have the same nonzero size")
    if any(not math.isfinite(x) or x<0 for x in counts):
        raise ValueError("Counts must be finite and nonnegative")
    if any(not math.isfinite(x) or x<=0 for x in lengths):
        raise ValueError("Effective lengths must be finite and positive")
    rates=[c/l for c,l in zip(counts,lengths)]
    total=math.fsum(rates)
    if total<=0:
        raise ValueError("Total abundance must be positive")
    return [1e6*r/total for r in rates]

def em(n, classes, tol=1e-10, max_iter=10000):
    """Each class is (compatible transcript indices, fragment count)."""
    if not isinstance(n,int) or n<=0 or not math.isfinite(tol) or tol<=0 or max_iter<1:
        raise ValueError("Invalid dimensions or convergence settings")
    classes=list(classes)
    for ids,c in classes:
        if not ids or len(set(ids))!=len(ids) or any(not isinstance(i,int) or not 0<=i<n for i in ids):
            raise ValueError("Invalid compatibility class")
        if not math.isfinite(c) or c<0:
            raise ValueError("Invalid fragment count")
    total=math.fsum(c for _,c in classes)
    if total<=0:
        raise ValueError("At least one fragment is required")
    classes=[(ids,c) for ids,c in classes if c>0]
    p=[1/n]*n
    def loglik(q):
        return math.fsum(c*math.log(math.fsum(q[i] for i in ids)) for ids,c in classes)
    history=[loglik(p)]
    for iteration in range(1,max_iter+1):
        assigned=[0.0]*n
        for ids,c in classes:
            denom=math.fsum(p[i] for i in ids)
            for i in ids:
                assigned[i]+=c*p[i]/denom
        q=[a/total for a in assigned]
        history.append(loglik(q))
        delta=max(abs(a-b) for a,b in zip(p,q))
        p=q
        if delta<tol:
            return dict(counts=[total*x for x in p],fractions=p,iterations=iteration,converged=True,loglik=history)
    return dict(counts=[total*x for x in p],fractions=p,iterations=max_iter,converged=False,loglik=history)

def run(input_file, output):
    data=json.loads(Path(input_file).read_text())
    names=[x["name"] for x in data["transcripts"]]
    if len(set(names))!=len(names):
        raise ValueError("Duplicate transcript names")
    lengths=[x["effective_length"] for x in data["transcripts"]]
    index={name:i for i,name in enumerate(names)}
    classes=[([index[n] for n in row["compatible"]],row["count"]) for row in data["classes"]]
    result=em(len(names),classes)
    if not result["converged"]:
        raise RuntimeError("EM did not converge")
    values=tpm(result["counts"],lengths)
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    with (output/"abundance.tsv").open("w",newline="") as handle:
        w=csv.writer(handle,delimiter="\t")
        w.writerow(["Name","EffectiveLength","EstimatedFragments","TPM"])
        for row in zip(names,lengths,result["counts"],values):
            w.writerow(row)
    (output/"convergence.json").write_text(json.dumps(result,indent=2)+"\n")
    print("Transcript\tEstimatedFragments\tTPM")
    for n,c,v in zip(names,result["counts"],values):
        print(f"{n}\t{c:.6f}\t{v:.6f}")
    print(f"Iterations: {result['iterations']}; TPM sum: {sum(values):.6f}")
    return result

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",default="examples/toy_equivalence_classes.json")
    p.add_argument("--out",default="results")
    a=p.parse_args();run(a.input,a.out)
