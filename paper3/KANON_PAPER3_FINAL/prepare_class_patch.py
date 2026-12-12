#!/usr/bin/env python3
"""Prepare patch in a separate upstream checkout; report exact-source differences."""
from pathlib import Path
import sys, subprocess, hashlib, json
p=Path(__file__).resolve().parent
assert len(sys.argv)==2,'Usage: python prepare_class_patch.py /path/to/clean/CLASS-v3.2.3'
root=Path(sys.argv[1]).resolve(); assert (root/'source/perturbations.c').is_file()
assert 'KANON_PAPER3_MCMC_FINAL' not in str(root),'Never patch production tree'
patch=(p/'DAWN_P3_EVIDENCE/paper3/source/class_v3_2_3_ethos_tensor.patch').read_text().splitlines(keepends=True)
patch[0]='--- a/source/perturbations.c\n';patch[1]='+++ b/source/perturbations.c\n';s=''.join(patch)
subprocess.run(['git','apply','--check','-'],cwd=root,input=s,text=True,check=True)
subprocess.run(['git','apply','-'],cwd=root,input=s,text=True,check=True)
records=json.loads((p/'provenance/CLASS_UPSTREAM_SNAPSHOT_HASHES.json').read_text());diff=[];n=0
for r in records:
 name=r['path'].split('/class_v3_2_3_patched/',1)[1];f=root/name
 match=f.is_file() and hashlib.sha256(f.read_bytes()).hexdigest()==r['sha256']
 if match:n+=1
 else:diff.append(name)
assert 'source/perturbations.c' not in diff,'Patched source mismatch'
print(json.dumps({'patch_hash_matches':True,'archived_files_matching':n,'mismatches_or_missing':diff,'clean_build_certified':False},indent=2))
