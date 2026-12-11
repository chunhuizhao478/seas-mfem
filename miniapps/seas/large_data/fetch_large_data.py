#!/usr/bin/env python3
"""Restore the large files (gold raw outputs, large meshes) that live on Zenodo.

The files were removed from git and packed in zip files whose entries carry
their repo-relative paths (miniapps/seas/...). Unzipping at the repo root puts
every file back where it was. MANIFEST.sha256 (next to this script) lists the
sha256 and path of every file; each restored file is checked against it.

Usage (from anywhere inside the checkout):
  python3 miniapps/seas/large_data/fetch_large_data.py                 # all zips, from Zenodo
  python3 miniapps/seas/large_data/fetch_large_data.py seas-meshes     # one zip
  python3 miniapps/seas/large_data/fetch_large_data.py --from-dir DIR  # zips already downloaded
  python3 miniapps/seas/large_data/fetch_large_data.py --verify        # only check files on disk
  python3 miniapps/seas/large_data/fetch_large_data.py --list          # list the zips

Options: --cache DIR (where downloads are kept, default ~/.cache/seas-mfem-large-data),
--force (overwrite files on disk that differ from the manifest).
Standard library only.
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import urllib.request
import zipfile

ZENODO = "https://zenodo.org/"
TIMEOUT = 120  # seconds per network read

HERE = os.path.dirname(os.path.abspath(__file__))
MANIFEST = os.path.join(HERE, "MANIFEST.sha256")
RECORD = os.path.join(HERE, "zenodo.json")


def repo_root():
    out = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"],
                         capture_output=True, text=True)
    if out.returncode != 0:
        sys.exit("ERROR: not inside a git checkout: " + out.stderr.strip())
    return out.stdout.strip()


def sha256(path, bufsize=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(bufsize), b""):
            h.update(chunk)
    return h.hexdigest()


def read_manifest():
    want = {}
    with open(MANIFEST) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            digest, path = line.split("  ", 1)
            want[path] = digest
    return want


def read_record():
    with open(RECORD) as f:
        rec = json.load(f)
    if not rec.get("record_id"):
        sys.exit("ERROR: zenodo.json has no record_id yet (the record is not published); "
                 "use --from-dir with the zip files instead")
    return rec


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download(url, dest, expect_md5=None):
    if not url or not url.startswith(ZENODO):
        sys.exit(f"ERROR: refusing to download from {url!r} (not under {ZENODO})")
    tmp = dest + ".part"
    print(f"  downloading {url}")
    with urllib.request.urlopen(url, timeout=TIMEOUT) as r, open(tmp, "wb") as f:
        shutil.copyfileobj(r, f, 1 << 20)
    if expect_md5 and md5(tmp) != expect_md5:
        os.remove(tmp)
        sys.exit(f"ERROR: md5 of {url} does not match Zenodo's checksum")
    os.replace(tmp, dest)


def zenodo_files(rec):
    """name -> (url, md5) from the Zenodo REST API for the pinned record."""
    api = f"{ZENODO}api/records/{int(rec['record_id'])}"
    with urllib.request.urlopen(api, timeout=TIMEOUT) as r:
        meta = json.load(r)
    files = {}
    for e in meta.get("files", []):
        name = e.get("key") or e.get("filename")
        url = (e.get("links") or {}).get("self") or (e.get("links") or {}).get("content")
        md5 = (e.get("checksum") or "").replace("md5:", "") or None
        files[name] = (url, md5)
    return files


def extract(zpath, root, want, force):
    bad = 0
    with zipfile.ZipFile(zpath) as z:
        for info in z.infolist():
            if info.is_dir():
                continue
            path = info.filename
            if path.startswith("/") or ".." in path.split("/"):
                sys.exit(f"ERROR: unsafe path in {zpath}: {path}")
            if path not in want:
                sys.exit(f"ERROR: {path} in {os.path.basename(zpath)} is not in MANIFEST.sha256")
            dest = os.path.join(root, path)
            if os.path.exists(dest):
                if sha256(dest) == want[path]:
                    continue
                if not force:
                    print(f"  SKIP (differs from manifest; --force to overwrite): {path}")
                    bad += 1
                    continue
            os.makedirs(os.path.dirname(dest), exist_ok=True)
            tmp = dest + ".part"
            with z.open(info) as src, open(tmp, "wb") as out:
                shutil.copyfileobj(src, out, 1 << 20)
            if sha256(tmp) != want[path]:
                os.remove(tmp)
                print(f"  BAD sha256 after extraction (not written): {path}")
                bad += 1
                continue
            os.replace(tmp, dest)
    return bad


def verify(root, want, only=None):
    missing = bad = ok = 0
    for path, digest in sorted(want.items()):
        if only is not None and path not in only:
            continue
        p = os.path.join(root, path)
        if not os.path.exists(p):
            missing += 1
        elif sha256(p) != digest:
            bad += 1
            print(f"  BAD {path}")
        else:
            ok += 1
    print(f"verify: {ok} ok, {bad} bad, {missing} missing")
    return bad == 0 and missing == 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("zips", nargs="*", help="zip names (without .zip); default: all")
    ap.add_argument("--from-dir", help="directory that already holds the zip files")
    ap.add_argument("--cache", default=os.path.expanduser("~/.cache/seas-mfem-large-data"))
    ap.add_argument("--verify", action="store_true", help="only check the files on disk")
    ap.add_argument("--list", action="store_true", help="list the zips and exit")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--root", help="extract here instead of the git top level")
    a = ap.parse_args()

    want = read_manifest()
    with open(RECORD) as f:
        names = [z["name"] for z in json.load(f)["zips"]]
    if a.list:
        print("\n".join(names))
        return 0
    root = os.path.abspath(a.root) if a.root else repo_root()
    if a.verify:
        return 0 if verify(root, want) else 1
    sel = a.zips or names
    for n in sel:
        if n not in names:
            sys.exit(f"ERROR: unknown zip {n}; known: {', '.join(names)}")

    remote = None
    bad = 0
    for n in sel:
        fname = n + ".zip"
        if a.from_dir:
            zpath = os.path.join(a.from_dir, fname)
            if not os.path.exists(zpath):
                sys.exit(f"ERROR: {zpath} not found")
        else:
            if remote is None:
                remote = zenodo_files(read_record())
            if fname not in remote:
                sys.exit(f"ERROR: {fname} not in the Zenodo record")
            os.makedirs(a.cache, exist_ok=True)
            zpath = os.path.join(a.cache, fname)
            if os.path.exists(zpath) and remote[fname][1] and md5(zpath) != remote[fname][1]:
                print(f"  cached {zpath} does not match Zenodo's md5; downloading again")
                os.remove(zpath)
            if not os.path.exists(zpath):
                download(remote[fname][0], zpath, remote[fname][1])
        print(f"{fname}: extracting into {root}")
        bad += extract(zpath, root, want, a.force)
    if bad:
        print(f"ERROR: {bad} file(s) did not match MANIFEST.sha256")
        return 1
    print("done: all extracted files match MANIFEST.sha256")
    return 0


if __name__ == "__main__":
    sys.exit(main())
