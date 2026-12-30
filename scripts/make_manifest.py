"""Generate or verify deterministic SHA-256 manifest.json."""
import argparse
import hashlib
import json
import os
import sys


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_files(root: str) -> dict:
    entries = {}
    for dp, dns, fns in os.walk(root):
        dns[:] = sorted(d for d in dns if d not in (".git", "__pycache__"))
        for fn in sorted(fns):
            if fn in ("manifest.json",) or fn.endswith(".pyc") or fn == "crosscheck":
                continue
            full = os.path.join(dp, fn)
            rel = os.path.relpath(full, root).replace(os.sep, "/")
            entries[rel] = sha256_file(full)
    return entries


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--root", default=".")
    args = ap.parse_args()
    mpath = os.path.join(args.root, "manifest.json")
    if args.verify:
        with open(mpath) as f:
            man = json.load(f)
        expected = man["files"]
        for rel, digest in sorted(expected.items()):
            full = os.path.join(args.root, rel)
            if not os.path.exists(full):
                if args.root == ".":
                    print(f"MISSING: {rel}", file=sys.stderr)
                    sys.exit(1)
                continue
            actual = sha256_file(full)
            if actual != digest:
                print(f"HASH MISMATCH: {rel} expected={digest} actual={actual}", file=sys.stderr)
                sys.exit(1)
        print(f"manifest.json OK: {len(expected)} files verified")
    else:
        entries = collect_files(args.root)
        man = {"schema": "pc-2342-manifest/1", "count": len(entries), "files": entries}
        with open(mpath, "w") as f:
            json.dump(man, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"Wrote manifest.json ({len(entries)} files)")


if __name__ == "__main__":
    main()
