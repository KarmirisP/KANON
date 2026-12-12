#!/usr/bin/env bash
# Uploads only this reviewed package on a new branch/tag; no production or main writes.
set -Eeuo pipefail
[[ $# -ge 1 && $# -le 2 && "$1" == --confirm-distribution && ( $# == 1 || "$2" == --publish ) ]] || { echo 'Usage: bash publish_paper3.sh --confirm-distribution [--publish]'; exit 2; }
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO=KarmirisP/KANON
TAG=paper3-final-20261212
BRANCH="release/$TAG"
BASE=ad413c6eaaccb44464fe5e1774a74eb2b2c1e3b4
for c in git gh sha256sum python3; do command -v "$c" >/dev/null; done
(cd "$ROOT"; sha256sum -c SHA256SUMS.txt >/dev/null)
python3 - "$ROOT" <<'PY'
import json,sys
from pathlib import Path
p=Path(sys.argv[1]);s=json.loads((p/'PACKAGE_SCOPE.json').read_text());d=json.loads((p/'CHAIN_AND_FIT_REPLAY.json').read_text());assert s['numerical_audit_pass'] and s['chain_count']==16 and len(d)==4 and all(v['strict_pass'] for v in d.values());assert sum(sum(v['production_rows_per_chain']) for v in d.values())==29080
PY
# Confirm token can read repository. No token is stored in this package.
gh auth status
gh repo view "$REPO" --json nameWithOwner,viewerPermission
URL="https://github.com/$REPO.git"
# Check the remote without treating a network failure as an absent ref.
REFS="$(git ls-remote "$URL" "refs/heads/$BRANCH" "refs/tags/$TAG")"
[[ -z "$REFS" ]] || { echo "Branch/tag already exists; refusing overwrite. Inspect GitHub before retrying."; exit 1; }
if gh release view "$TAG" -R "$REPO" >/dev/null 2>&1; then echo 'Release exists; refusing overwrite'; exit 1; fi
STAGE="$(mktemp -d "$HOME/KANON_P3_PUBLIC_XXXXXX")"
echo "STAGING_DIR=$STAGE"
git clone --filter=blob:none "$URL" "$STAGE/repo"
cd "$STAGE/repo"
git switch -c "$BRANCH" "$BASE"
git config core.autocrlf false
DEST=paper3/KANON_PAPER3_FINAL
[[ ! -e "$DEST" ]]; mkdir -p "$DEST"
# Copy exactly the hashed release files. Never copy secrets, untracked logs or tokens.
python3 - "$ROOT" "$DEST" <<'PY'
from pathlib import Path
import sys,shutil,hashlib
src,dst=map(Path,sys.argv[1:]);m=src/'SHA256SUMS.txt'
for line in m.read_text().splitlines():
    h,n=line.split(None,1);n=n.strip().removeprefix('./');r=Path(n);assert not r.is_absolute() and '..' not in r.parts
    f=src/r;assert not f.is_symlink() and f.is_file() and hashlib.sha256(f.read_bytes()).hexdigest()==h,n
    q=dst/r;q.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(f,q)
shutil.copyfile(m,dst/m.name)
PY
# Describe this release for the automatic Zenodo archive. No blanket relicensing of upstream code.
cp "$DEST/CITATION.cff" CITATION.cff
cp "$DEST/ZENODO_METADATA_FOR_GITHUB.json" .zenodo.json
git add -f "$DEST" CITATION.cff .zenodo.json
# Verify that every byte in the intended directory is actually staged (including raw chains).
python3 - "$DEST" <<'PY'
import hashlib,subprocess,sys
from pathlib import Path
p=Path(sys.argv[1]);n=0
for line in (p/'SHA256SUMS.txt').read_text().splitlines():
    h,f=line.split(None,1);q=p/f.strip().removeprefix('./');assert hashlib.sha256(subprocess.check_output(['git','show',':'+q.as_posix()])).hexdigest()==h,str(q);n+=1
print('STAGED_HASHES_VERIFIED',n,flush=True)
PY
git diff --cached --stat | tail -10
git commit -m 'Paper III: final manuscript and verified numerical reproducibility evidence'
git tag -a "$TAG" -m 'KANON Paper III numerical reproducibility release'
# Explicitly use the authenticated gh credential helper without global config changes.
git -c credential.helper= -c 'credential.helper=!gh auth git-credential' push --atomic origin "refs/heads/$BRANCH" "refs/tags/$TAG"
COMMIT="$(git rev-parse HEAD)"
REMOTE="$(git ls-remote "$URL" "refs/heads/$BRANCH" | awk '{print $1}')"
[[ "$COMMIT" == "$REMOTE" ]]
echo "REMOTE_COMMIT_VERIFIED=$COMMIT"
# GitHub source snapshots include all evidence because it is committed above.
# Build a release asset from exactly the committed payload, not the user's working directory.
(cd "$DEST"; python3 - "$STAGE/KANON_PAPER3_NUMERICAL_EVIDENCE.zip" <<'PY'
from pathlib import Path
import sys,zipfile
out=Path(sys.argv[1]);p=Path('.')
with zipfile.ZipFile(out,'x',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for f in sorted(p.rglob('*')):
        if f.is_file():z.write(f,f.as_posix())
with zipfile.ZipFile(out) as z:assert z.testzip() is None
PY
)
NOTES='Final Paper III manuscript and numerical reproducibility archive. All sixteen chains and audit evidence are in the tagged tree. Conditional EFT results; no full standalone CLASS build certificate. Upstream CLASS and third-party likelihoods acquired separately. Paper IV excluded.'
gh release create "$TAG" -R "$REPO" --verify-tag --draft --title 'KANON Paper III — final manuscript and numerical evidence' --notes "$NOTES" "$DEST/KANON_PAPER3_FINAL.pdf" "$DEST/KANON_PAPER3_FINAL_LATEX.zip" "$STAGE/KANON_PAPER3_NUMERICAL_EVIDENCE.zip"
if [[ ${2:-} == --publish ]]; then gh release edit "$TAG" -R "$REPO" --draft=false; fi
gh release view "$TAG" -R "$REPO" --json url,isDraft,tagName,assets
printf '\nRELEASE_TAG=%s\nRELEASE_URL=https://github.com/%s/releases/tag/%s\n' "$TAG" "$REPO" "$TAG"
echo 'Verify Zenodo GitHub integration and the resulting DOI; no DOI is assumed by this script.'
