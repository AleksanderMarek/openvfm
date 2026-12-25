"""Download the public dataset, check it and unpack it into `data/`.

    python3 scripts/dataset/download.py                    # both tests to identify from
    python3 scripts/dataset/download.py --parts fe_models  # only for drawing the images
    python3 scripts/dataset/download.py --check            # the files on disk, at any time

The SHA-256 of each zip is written below. A zip with another one is deleted and not
unpacked. `--check` compares each unpacked file with `SHA256SUMS`, which is in the dataset.
Files which are there already are checked and never overwritten. Needs Python 3.9 or newer
and no packages.
"""

from __future__ import annotations

import argparse
import hashlib
import shutil
import tempfile
import urllib.request
import zipfile
from pathlib import Path

VERSION = "1.0"
FOLDER = f"vfm_dataset_{VERSION}"
SUMS = "SHA256SUMS"
# Folder of the zips on Zenodo. Empty until the dataset is published.
SOURCE = ""
# SHA-256 of each zip, from `pack.py`.
PARTS = {
    "von_mises": "a5537ac174c0d7182696535604a64dc556675825deafa157abf2bc954b73a648",  # 95 MB
    "yld2000": "b4365785eabc05f748e5e6519c5361e5284ea10af23dd57087d717f204d50b8e",  # 102 MB
    "fe_models": "fff4b637685bcd7b1d386bd7dc52587f9d3db5a106d3176cac2380a39791d4c9",  # 56 MB
}
DEFAULT = ("von_mises", "yld2000")
DATA = Path(__file__).resolve().parents[2] / "data"


def sha256(file: Path) -> str:
    digest = hashlib.sha256()
    with open(file, "rb") as data:
        while block := data.read(1 << 20):
            digest.update(block)
    return digest.hexdigest()


def problems(dataset: Path, parts: list[str]) -> list[str]:
    """What differs from the checksums in these parts, file by file."""
    sums = dataset / SUMS
    if not sums.is_file():
        return [f"missing: {SUMS}"]
    listed = dict(reversed(li.split("  ", 1)) for li in sums.read_text().splitlines())
    chosen = {
        n: s for n, s in listed.items() if "/" not in n or n.split("/")[0] in parts
    }
    found = []
    for name, expected in chosen.items():
        file = dataset / name
        if not file.is_file():
            found.append(f"missing: {name}")
        elif sha256(file) != expected:
            found.append(f"changed: {name}")
    for part in parts:
        for file in sorted((dataset / part).rglob("*")):
            name = file.relative_to(dataset).as_posix()
            if file.is_file() and name not in listed:
                found.append(f"not in the dataset: {name}")
    return found


def fetch(source: str, name: str, target: Path) -> None:
    """From a web address or, for a test before the upload, from a folder."""
    if "://" not in source:
        shutil.copy(Path(source) / name, target)
        return
    with urllib.request.urlopen(f"{source.rstrip('/')}/{name}", timeout=60) as answer:
        with open(target, "wb") as out:
            shutil.copyfileobj(answer, out, 1 << 20)


def install(source: str, part: str, expected: str, data: Path) -> None:
    """All of it or nothing: the part appears in `data` only after both checks."""
    data.mkdir(parents=True, exist_ok=True)
    dataset = data / FOLDER
    with tempfile.TemporaryDirectory(dir=data, prefix=".download-") as folder:
        file = Path(folder) / f"{part}.zip"
        print(f"{part}: download", flush=True)
        fetch(source, file.name, file)
        if (found := sha256(file)) != expected:
            raise SystemExit(
                f"{part}.zip is damaged or another version, so it was deleted.\n"
                f"  SHA-256 expected {expected}\n  SHA-256 found    {found}"
            )
        with zipfile.ZipFile(file) as archive:
            archive.extractall(folder)
        unpacked = Path(folder) / FOLDER
        if wrong := problems(unpacked, [part]):
            raise SystemExit("\n".join([f"{part}: unpacking failed", *wrong[:10]]))
        dataset.mkdir(exist_ok=True)
        for item in unpacked.iterdir():
            if not (dataset / item.name).exists():
                item.rename(dataset / item.name)
    print(f"{part}: correct, in {dataset / part}", flush=True)


def main(arguments: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--parts", nargs="+", choices=PARTS, metavar="PART")
    parser.add_argument("--check", action="store_true", help="only check files on disk")
    parser.add_argument("--data", type=Path, default=DATA, help="[default: data/]")
    parser.add_argument("--source", default=SOURCE, help="other address or folder")
    args = parser.parse_args(arguments)
    dataset = args.data / FOLDER

    if args.check:
        parts = args.parts or [p for p in PARTS if (dataset / p).exists()]
        if not parts:
            raise SystemExit(f"no dataset in {dataset}")
    else:
        parts = args.parts or list(DEFAULT)
    present = [p for p in parts if args.check or (dataset / p).exists()]
    if wrong := problems(dataset, present) if present else []:
        more = [f"and {len(wrong) - 20} more"] if len(wrong) > 20 else []
        advice = f"Move {dataset} away and download again to get the original files."
        raise SystemExit("\n".join([*wrong[:20], *more, advice]))
    for part in present:
        print(f"{part}: all files are correct")
    missing = [p for p in parts if p not in present]
    if missing and not args.source:
        raise SystemExit("the dataset is not published yet; give its zips by --source")
    for part in missing:
        install(args.source, part, PARTS[part], args.data)


if __name__ == "__main__":
    main()
