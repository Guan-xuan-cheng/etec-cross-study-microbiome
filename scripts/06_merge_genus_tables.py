"""Conservatively join audited study genus tables on their common complete-lineage IDs."""
import argparse
import csv
import math
from pathlib import Path
from pig_io import write_tsv

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("study_outputs")
p.add_argument("output")
a = p.parse_args()
with open(a.study_outputs,encoding="utf-8-sig",newline="") as f:
    projects=list(csv.DictReader(f,delimiter="\t"))
if not projects:
    raise SystemExit("No audited studies listed in study_outputs.tsv")
yes={"1","true","yes"}
required={"study_id","genus_counts_path","taxonomy_version","taxonomy_md5","annotation_compatible_reviewed","independence_reviewed"}
if not required.issubset(projects[0]):
    raise SystemExit("Missing fields in study_outputs.tsv: "+str(required-set(projects[0])))
if len({r['study_id'] for r in projects}) != len(projects):
    raise SystemExit("Duplicate study_id")
for r in projects:
    for field in ("annotation_compatible_reviewed","independence_reviewed"):
        if r[field].strip().lower() not in yes:
            raise SystemExit("STOP: "+r['study_id']+" has an unresolved "+field)
    if not r['taxonomy_version'].strip() or len(r['taxonomy_md5'].strip())!=32:
        raise SystemExit("Record the actual taxonomy version and file MD5 for "+r['study_id'])
if len({(r['taxonomy_version'].strip(),r['taxonomy_md5'].strip().lower()) for r in projects})!=1:
    raise SystemExit("Different taxonomy versions/checksums; reconcile before joining")

all_data=[]; all_samples=[]; union=set(); common=None
for r in projects:
    with open(r['genus_counts_path'],encoding="utf-8-sig",newline="") as f:
        reader=csv.reader(f,delimiter="\t")
        header=next(reader)
        if not header or header[0]!='genus_id' or len(header)<2:
            raise ValueError("Expected genus_id then sample columns: "+r['genus_counts_path'])
        sample_ids=header[1:]
        if len(set(sample_ids))!=len(sample_ids) or set(sample_ids).intersection(all_samples):
            raise ValueError("Duplicate sample IDs within/across study tables")
        data={}
        for row in reader:
            if len(row)!=len(header) or not row[0] or row[0] in data:
                raise ValueError("Malformed or duplicate genus row in "+r['genus_counts_path'])
            vals=[]
            for x in row[1:]:
                value=float(x)
                if not math.isfinite(value) or value<0 or value!=int(value):
                    raise ValueError("Counts must be nonnegative integers")
                vals.append(int(value))
            data[row[0]]=vals
    if not data:
        raise ValueError("Empty genus table: "+r['genus_counts_path'])
    all_samples.extend(sample_ids); all_data.append(data)
    union.update(data)
    common=set(data) if common is None else common.intersection(data)
if not common:
    raise SystemExit("No shared genus identifiers. Review annotation compatibility.")
output=Path(a.output);output.parent.mkdir(parents=True,exist_ok=True)
with output.open('w',encoding='utf-8',newline='') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['genus_id']+all_samples)
    for g in sorted(common):
        w.writerow([g]+[v for d in all_data for v in d[g]])
log=[]
for g in sorted(union):
    present=[r['study_id'] for r,d in zip(projects,all_data) if g in d]
    log.append(dict(genus_id=g,listed_in_studies=';'.join(present),included_in_common_id_matrix=int(g in common),reason='shared_id' if g in common else 'not_listed_in_every_study_not_imputed'))
write_tsv(output.with_name(output.stem+'_join_audit.tsv'),log)
print("Joined studies:",len(projects),"Samples:",len(all_samples),"Shared genus IDs:",len(common))
print("Saved",output,"Missing rows were NOT replaced with zero. Prevalence filtering occurs in the statistical script.")
