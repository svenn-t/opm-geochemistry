"""Write GRID.INC for SPE10_SEAWATER.DATA.

Usage: python prepare_case.py PATH_TO/opm-data/spe10model2
"""
import sys
from pathlib import Path

NX, NY = 60, 220
FIRST, LAST = 36, 45  # layers of SPE10 model 2
FT = 0.3048  # m


def read_layers(path, keyword):
    """
    Read a keyword in layers FIRST to LAST

    Parameters
    ----------
    path : Path
        SPE10 include file
    keyword : str
        Keyword to read, e.g. PORO

    Returns
    -------
    list[float]
        One value per cell
    """
    lines = [line.split("--")[0] for line in path.read_text().splitlines()]
    text = "\n" + "\n".join(lines)
    start = text.index("\n" + keyword) + len(keyword) + 1
    values = text[start:text.index("/", start)].split()
    return [float(v) for v in values[(FIRST - 1) * NX * NY:LAST * NX * NY]]


def main():
    """
    Write the grid keywords to GRID.INC, next to this script

    The keywords are DX, DY, DZ, TOPS, PORO, PERMX, PERMY and PERMZ. The folder with the SPE10
    files is given on the command line.
    """
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    spe10 = Path(sys.argv[1])
    num_cells = NX * NY * (LAST - FIRST + 1)

    with open(Path(__file__).resolve().parent / "GRID.INC", "w") as f:
        for keyword, size in (("DX", 20.0), ("DY", 10.0), ("DZ", 2.0)):
            f.write(f"{keyword}\n    {num_cells}*{size * FT:.4f} /\n\n")
        top = (12000.0 + 2.0 * (FIRST - 1)) * FT
        f.write(f"TOPS\n    {NX * NY}*{top:.4f} /\n\n")

        for keyword in ("PORO", "PERMX", "PERMY", "PERMZ"):
            name = "PHI" if keyword == "PORO" else "PERM"
            values = read_layers(spe10 / f"SPE10MODEL2_{name}.INC", keyword)
            f.write(f"{keyword}\n")
            for i in range(0, num_cells, 8):
                f.write("    " + " ".join(f"{v:.6g}" for v in values[i:i + 8]) + "\n")
            f.write("/\n\n")


if __name__ == "__main__":
    main()
