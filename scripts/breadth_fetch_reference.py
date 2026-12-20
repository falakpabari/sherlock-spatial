"""Breadth suite: download the Bruker CosMx-Cell-Profiles reference tables (not committed to this repo) from Bruker's repository at a pinned commit and verify sha256.
The files stay under Bruker's "Data License Agreement for Non-Commercial Use" (results/breadth_reference/LICENSE_Bruker_CosMx-Cell-Profiles.txt; www.nanostring.com).
Usage: python3 -I scripts/breadth_fetch_reference.py [--out data/bruker_cosmx]   (the default directory is git-ignored)"""
import argparse, hashlib, pathlib, urllib.request
COMMIT = "cbc4e32dc05511fb45297b7072f1410dab54919f"
URL = "https://raw.githubusercontent.com/Nanostring-Biostats/CosMx-Cell-Profiles/" + COMMIT + "/Human/{}/{}"
SHA256 = {
    "LungCancer_6k.profiles.csv": "15f18b491f94af6a11aa49e32af120c99bdf647bf59b0070278760247a9aa602",
    "LungCancer_6k.cellcounts.csv": "b08aa8e0cb9219d9baeea563c1dd2b6ecacb12f81cb3c5824e523773f0b177e6",
    "SkinCancer_6k.profiles.csv": "a8329d76baeb7f7fd7e05deae908a54bed73fdc6597390e2dae05098a5a1ab15",
    "SkinCancer_6k.cellcounts.csv": "b2cc492cb6b90c87916d4852a4435005eb7a06107a04348199aa149c9cb3b0ff",
}
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--out", default=str(pathlib.Path(__file__).resolve().parents[1] / "data" / "bruker_cosmx"))
    out = pathlib.Path(ap.parse_args().out); out.mkdir(parents=True, exist_ok=True)
    for name, sha in SHA256.items():
        path = out / name
        data = path.read_bytes() if path.exists() else urllib.request.urlopen(URL.format(name.split(".")[0], name), timeout=120).read()
        got = hashlib.sha256(data).hexdigest()
        if got != sha: raise SystemExit(f"sha256 mismatch for {name}: expected {sha}, got {got}")
        path.write_bytes(data); print(f"ok {path} ({len(data)} B)")
