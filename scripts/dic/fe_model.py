"""One small file of a solved CalculiX model, from which the images can be made without
CalculiX.

    uv run --project scripts/dic scripts/dic/fe_model.py <working folder> <output>.npz

The working folder is that of `specimen.py --work <folder>` in scripts/fe. The file holds
the mesh, the displacements of its nodes and the force at every load step, the outline of
the sheet and its thickness, in double precision. `images.py`, `stereo_images.py` and
`make_images.py` read it.
"""

import argparse
from pathlib import Path

from images import read_working_folder, write_fe_model


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("folder", type=Path, help="of CalculiX")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    model = read_working_folder(args.folder)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    write_fe_model(args.output, model)
    steps, nodes, _ = model.displacements.shape
    print(
        f"{nodes} nodes, {steps} load steps, {args.output.stat().st_size / 1e6:.2f} MB"
    )


if __name__ == "__main__":
    main()
