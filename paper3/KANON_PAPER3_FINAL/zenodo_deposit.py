#!/usr/bin/env python3
"""Optional separate Paper III record, ONLY if automatic GitHub archiving is not used."""
import argparse,getpass,hashlib,json,os,zipfile,urllib.parse
from pathlib import Path
import requests
p=argparse.ArgumentParser();p.add_argument('--new-record',action='store_true',required=True);p.add_argument('--confirm-distribution',action='store_true',required=True);p.add_argument('--license',required=True);p.add_argument('--publish',action='store_true');a=p.parse_args()
root=Path(__file__).resolve().parent
for line in (root/'SHA256SUMS.txt').read_text().splitlines():
 h,n=line.split(None,1);assert hashlib.sha256((root/n.strip().removeprefix('./')).read_bytes()).hexdigest()==h,n
meta=json.loads((root/'PREPRINT_METADATA.json').read_text());scope=json.loads((root/'PACKAGE_SCOPE.json').read_text());assert scope['numerical_audit_pass']
# Keep upload state outside the hashed payload and never print/save tokens.
state=root.parent/'PAPER3_ZENODO_DRAFT.json';bundle=root.parent/'KANON_PAPER3_ZENODO_EVIDENCE.zip'
with zipfile.ZipFile(bundle,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
 for line in (root/'SHA256SUMS.txt').read_text().splitlines():
  _,n=line.split(None,1);n=n.strip().removeprefix('./');z.write(root/n,n)
 z.write(root/'SHA256SUMS.txt','SHA256SUMS.txt')
with zipfile.ZipFile(bundle) as z:assert z.testzip() is None
s=requests.Session();token=os.environ.get('ZENODO_TOKEN') or getpass.getpass('Zenodo access token (not echoed): ');assert token;s.headers.update({'Authorization':'Bearer '+token})
api='https://zenodo.org/api/deposit/depositions'
def ck(r):r.raise_for_status();return r.json()
if state.exists():
 d=ck(s.get(api+'/'+str(json.loads(state.read_text())['id']),timeout=60));assert not d.get('submitted'),'Existing record already published; do not duplicate'
else:
 d=ck(s.post(api,json={},timeout=60));state.write_text(json.dumps({'id':d['id'],'url':d['links'].get('html')},indent=2)+'\n')
url=api+'/'+str(d['id']);m={'title':meta['title'],'upload_type':'publication','publication_type':'preprint','creators':[{'name':'Karmiris, Panagiotis','affiliation':meta['affiliation']}],'description':'<p>Final Paper III: a calibrated charge-balanced asymmetric mixed dark-matter EFT with 215-system galactic tests, seven-dataset cosmology, and sixteen independently replayed MCMC chains. Includes explicit negative results and limitations. The full standalone CLASS build is not certified; upstream dependencies are acquired separately.</p>','access_right':'open','license':a.license,'keywords':meta['keywords'],'related_identifiers':[{'identifier':'https://github.com/KarmirisP/KANON','relation':'isSupplementedBy'},{'identifier':'10.5281/zenodo.24972188','relation':'cites'}]}
d=ck(s.put(url,json={'metadata':m},timeout=60));bucket=d['links']['bucket']
for f in (root/'KANON_PAPER3_FINAL.pdf',root/'KANON_PAPER3_FINAL_LATEX.zip',bundle):
 print('UPLOADING',f.name,f.stat().st_size,flush=True)
 with f.open('rb') as stream:r=ck(s.put(bucket+'/'+urllib.parse.quote(f.name,safe=''),data=stream,timeout=(60,1800)))
 assert r.get('checksum')=='md5:'+hashlib.md5(f.read_bytes()).hexdigest(),'Remote checksum absent or mismatch: '+f.name
 print('UPLOAD_VERIFIED',f.name,flush=True)
print('DRAFT',d['links'].get('html'),'RESERVED_DOI',d.get('metadata',{}).get('prereserve_doi'),flush=True)
if a.publish:
 d=ck(s.post(url+'/actions/publish',timeout=120));print('PUBLISH_RESPONSE',d.get('submitted'),d.get('doi'),d.get('links',{}).get('html'),flush=True)
else:print('Review draft and publish on Zenodo. Do not duplicate the automatic GitHub archive.',flush=True)
