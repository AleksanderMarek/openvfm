"""Checksums and zip files of the dataset which `make_dataset.py` wrote.

    python3 scripts/dataset/pack.py data/public_dataset_whole --output <new folder>

Writes `SHA256SUMS` into the dataset and one zip for each part. Every zip also holds the
README, the settings and the checksums. The same files give the same zips. The lines it
prints belong in `PARTS` of `download.py`.
"""

import argparse
import zipfile
from pathlib import Path

from download import FOLDER, PARTS, SUMS, sha256

COMMON = ("README.md", "settings.toml", SUMS)


def pack(dataset: Path, target: Path, part: str) -> None:
    files = [dataset / name for name in COMMON]
    files += sorted(p for p in (dataset / part).rglob("*") if p.is_file())
    with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as out:
        for file in files:
            # A fixed date and fixed rights, so that only the content matters.
            name = f"{FOLDER}/{file.relative_to(dataset).as_posix()}"
            info = zipfile.ZipInfo(name, (1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            out.writestr(info, file.read_bytes())


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("dataset", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True)

    known = {"README.md", "settings.toml", *PARTS}
    if extra := {p.name for p in args.dataset.iterdir()} - known - {SUMS}:
        raise SystemExit(f"not a part of the dataset: {', '.join(sorted(extra))}")
    files = sorted(p for p in args.dataset.rglob("*") if p.is_file() and p.name != SUMS)
    (args.dataset / SUMS).write_text(
        "".join(
            f"{sha256(p)}  {p.relative_to(args.dataset).as_posix()}\n" for p in files
        )
    )
    for part in PARTS:
        target = args.output / f"{part}.zip"
        pack(args.dataset, target, part)
        print(
            f'    "{part}": "{sha256(target)}",  # {target.stat().st_size / 1e6:.0f} MB'
        )


if __name__ == "__main__":
    main()
