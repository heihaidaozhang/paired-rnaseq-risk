"""PairGuide command-line driver."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import numpy as np
import scipy
from . import __version__
from .core import allocations, calibrate, evaluate


def valid(ok,message):
    if not ok:
        raise ValueError(message)


def load(p, initial=()):
    with p.open(encoding="utf-8-sig",newline="") as f:
        reader=csv.reader(f)
        header=next(reader,[])
        valid(header and header[:len(initial)]==list(initial) and len(set(header))==len(header)
              and all(h and h.strip()==h for h in header), f"Check header in {p.name}")
        rows=[]
        for j,row in enumerate(reader,2):
            valid(len(row)==len(header) and all(v and v.strip()==v for v in row),
                  f"Missing, padded or extra fields in {p.name}, row {j}")
            rows.append(row)
        valid(rows,f"No records in {p.name}")
        return header,rows


def probability(values):
    x=np.asarray(values,dtype=float)
    valid(np.isfinite(x).all() and x.min()>=0 and x.max()<=1,"Probabilities must be finite in [0,1].")
    return x


def inputs(args):
    header,meta=load(args.pairs,("person","case","control"))
    valid(len(header)==3 and len(set(r[0] for r in meta))==len(meta),"Require one pair per distinct person.")
    samples=[r[j] for j in (1,2) for r in meta]
    head,rows=load(args.counts,("gene",))
    valid(len(samples)==len(set(samples)) and set(head[1:])==set(samples),
          "Sample columns must match the pairs exactly, with no sample reuse.")
    symbols={r[0]:i for i,r in enumerate(rows)}
    valid(len(symbols)==len(rows),"Duplicate count gene.")
    counts=np.asarray([r[1:] for r in rows],dtype=float)[:,[head.index(s)-1 for s in samples]]
    valid(np.isfinite(counts).all() and counts.min()>=0 and counts.max()<=2147483647 and
          np.equal(counts,np.floor(counts)).all() and np.min(counts.sum(0))>0,
          "Require nonnegative integer counts, 32-bit range and nonempty libraries.")
    header,rows=load(args.forecasts,("gene","direction"))
    names=header[2:]
    valid(len(names)>=2 and all(re.fullmatch(r"[A-Za-z][A-Za-z0-9._-]*",s) for s in names),
          "Supply at least two safe candidate names starting with a letter.")
    valid(len({r[0] for r in rows})==len(rows) and all(r[0] in symbols for r in rows),
          "Each forecast gene must be unique and found in counts.")
    valid(all(r[1] in ("1","-1","+1") for r in rows),"Direction must be 1 or -1.")
    genes=np.array([(symbols[r[0]]+1,int(r[1])) for r in rows],int)
    p=probability([r[2:] for r in rows])
    return names,p,counts,genes


def external(file,names,target):
    if file is None:
        return {}
    h,records=load(file,("study","panel","size","gene","label"))
    valid(h[5:]==names,"Development model names and order must match forecasts.")
    groups={}
    ids={}
    for study,panel,size,gene,label,*p in records:
        valid(study.casefold()!=target.casefold(),"The evaluation study cannot supply development labels.")
        valid(label in ("0","1") and int(size)>=3,"Bad development size or label.")
        key=(study,panel,int(size))
        panel_rows=ids.setdefault(key,{})
        valid(gene not in panel_rows,"Duplicate development gene in panel.")
        panel_rows[gene]=(p,int(label))
    for (study,panel,m),group in ids.items():
        pred,actual=zip(*group.values())
        groups.setdefault(m,{}).setdefault(study,[]).append((probability(pred),np.asarray(actual)))
    return groups


def edge(folder,counts,genes,jobs,args):
    np.savetxt(folder/"counts.tsv",counts,fmt="%d",delimiter="\t")
    np.savetxt(folder/"genes.tsv",genes,fmt="%d",delimiter="\t")
    with (folder/"jobs.tsv").open("w",encoding="ascii",newline="\n") as out:
        for sample in jobs:
            out.write("\t".join(str(i+1) for i in sample)+"\n")
    engine=shutil.which("Rscript")
    valid(engine, "Rscript was not found on PATH. Install R and edgeR first.")
    env=os.environ.copy()
    env.update(TMP=str(folder),TEMP=str(folder),TMPDIR=str(folder))
    if os.name=="nt":
        env.update(LANG="en_US.UTF-8",LC_ALL="en_US.UTF-8")
    subprocess.run([engine,"--vanilla",str(Path(__file__).with_name("paired.R")),str(folder),
                    str(args.fdr),str(args.logfc)],check=True,env=env)
    arr=(folder/"calls.txt").read_text(encoding="ascii").splitlines()
    valid(len(arr)==len(jobs) and all(len(x)==len(genes) and set(x)<={"0","1"} for x in arr),
          "Unexpected response from edgeR.")
    return [np.frombuffer(r.encode("ascii"),dtype=np.uint8)-48 for r in arr], \
           (folder/"version.txt").read_text(encoding="utf8").splitlines()


def save(p,rows):
    if not rows:
        return
    with p.open("w",encoding="utf-8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(args):
    sizes=sorted({int(s) for s in args.sizes.split(",")})
    guides=sorted({0}|{int(s) for s in args.guides.split(",")})
    needed=sorted(set(sizes)|set(guides[1:]))
    valid(min(needed)>=3 and len(sizes)>=2,"Supply at least two different target sizes. All panels need >=3 pairs.")
    valid(args.draws>0 and args.seed>=0,"Draws must be positive and seed nonnegative.")
    penalties=(args.brier_cost,args.rate_cost)
    valid(all(np.isfinite(p) and p>=0 for p in penalties),"Invalid guide costs.")
    valid(0<args.alpha<1 and 0<args.fdr<1 and np.isfinite(args.logfc) and args.logfc>=0,
          "Check --alpha, --fdr and --logfc.")
    valid(not args.out.exists(),"Output path already exists. Use a new directory.")
    names,p,X,genes=inputs(args)
    valid(args.default_model is None or args.default_model in names,"Unknown default model.")
    forced=None if args.default_model is None else names.index(args.default_model)
    dev=external(args.development,names,args.study)
    fitted,default,coefs=calibrate(dev,needed,p,forced)
    jobs,plans=allocations(X.shape[1]//2,sizes,guides,args.draws,args.seed,args.influence)
    print(f"Analysing {len(jobs)} distinct panels across {args.draws} draws.",flush=True)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.out.parent.resolve()) as work:
        labels,versions=edge(Path(work),X,genes,jobs,args)
    result=evaluate(names,p,fitted,default,labels,plans,sizes,guides,penalties,args.alpha)
    for row in coefs:
        row["model"]=names[row.pop("index")]
    result["calibration"]=coefs
    flags={key:v for key,v in vars(args).items() if not isinstance(v,Path)}
    fingerprints={}
    for key,file in vars(args).items():
        if isinstance(file,Path) and key!="out":
            with file.open("rb") as fh:
                fingerprints[key]=hashlib.file_digest(fh,"sha256").hexdigest()
    args.out.mkdir()
    for title,items in result.items():
        save(args.out/(title+".csv"),items)
    manifest=dict(version=__version__,python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__,
        R=versions[0],edgeR=versions[1],limma=versions[2],arguments=flags,sha256=fingerprints,
        models=names,people=X.shape[1]//2,native_genes=len(X),scored_genes=len(p),panel_fits=len(jobs),
        external_calibration=bool(dev),uncertainty="Monte Carlo over permutations conditional on the observed pool",
        interpretation="Retrospective policy comparison. Not a causal estimate or a claim of patient savings.")
    (args.out/"run.json").write_text(json.dumps(manifest,indent=2)+"\n",encoding="utf8")
    print(f"Results: {args.out/'summary.csv'}. Decisions are conditional on this observed pool.")


def main():
    ap=argparse.ArgumentParser(description="Compare fixed replication forecasts for paired RNA-seq.")
    ap.add_argument("--version",action="version",version=__version__)
    for option in ("counts","pairs","forecasts","out"):
        ap.add_argument("--"+option,type=Path,required=True)
    ap.add_argument("--study",required=True,help="Unique evaluation study ID")
    ap.add_argument("--development",type=Path,help="Independent panels for size-specific calibration")
    ap.add_argument("--default-model",help="Preselected no-guide model. Required without development data.")
    ap.add_argument("--sizes",default="6,12",help="Comma-separated nested evaluation sizes")
    ap.add_argument("--guides",default="0,6,12",help="Extra guide panel sizes, 0 always included")
    ap.add_argument("--draws",type=int,default=12)
    ap.add_argument("--seed",type=int,default=59001)
    ap.add_argument("--alpha",type=float,default=.05,help="Family-wise Monte Carlo error level")
    ap.add_argument("--fdr",type=float,default=.05,help="BH threshold")
    ap.add_argument("--logfc",type=float,default=0,help="Additional minimum absolute log2 fold change")
    for k in ("brier","rate"):
        ap.add_argument("--"+k+"-cost",type=float,default=0,help="Loss units per additional guide pair")
    ap.add_argument("--influence",action="store_true",help="Replace one first-draw slot at a time with the next donor")
    try:
        run(ap.parse_args())
    except (ValueError,OSError,csv.Error,subprocess.CalledProcessError) as exc:
        ap.error(str(exc))


if __name__=="__main__":
    main()

