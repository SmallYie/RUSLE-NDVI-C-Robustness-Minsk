"""Rebuild the original Supplementary_Material_S1.zip from verified files.

Run from a checkout of this repository with Python 3.10+. The output name
must be unused. The submission archive used CPython's ZIP_DEFLATED level 9.
"""
import hashlib
from pathlib import Path
import sys
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from verify_s1 import CHECKSUMS, HERE, verify

ARCHIVE_SHA256 = "f1a968ce280588f0cec010277ee56e6d79a0806f4b2a7b51ab53c7071b74ed19"
# The source ZIP stored local times to two-second precision.
TIMES = {
    "LICENSE_code.txt": (12, 55, 54),
    "FIG3A_RUSLE_VDK_Official5Class_SI_2024.tif": (12, 47, 42),
    "FIG3B_RUSLE_LINEAR_Official5Class_SI_2024.tif": (12, 48, 54),
    "FIG3C_RUSLE_ClassDifference_LINEAR_minus_VDK_SI_2024.tif": (12, 50, 2),
    "README.md": (13, 4, 12),
}


def main():
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("Supplementary_Material_S1.zip")
    verify(lambda name: (HERE / "S1" / name).read_bytes())
    entries = [line.split("  ", 1)[1] for line in CHECKSUMS.read_text(
        encoding="utf-8-sig").splitlines() if line.strip()]
    names = sorted((name for name in entries if name.startswith("S1/")),
                   key=str.casefold)
    with ZipFile(target, "x") as out:
        for name in names:
            path = HERE / name
            time = TIMES.get(path.name, (12, 56, 24))
            entry = ZipInfo(name, (2026, 12, 12, *time))
            entry.create_system = 0
            entry.external_attr = 0o100666 << 16
            out.writestr(entry, path.read_bytes(), compress_type=ZIP_DEFLATED, compresslevel=9)
    digest = hashlib.sha256(target.read_bytes()).hexdigest()
    print(target, digest)
    if digest != ARCHIVE_SHA256:
        with ZipFile(target) as archive:
            verify(lambda name: archive.read("S1/" + name))
        raise SystemExit("The member checksums match, but ZIP bytes differ. "
                         "DEFLATE output can vary across compression libraries.")
    print("The rebuilt ZIP matches the original submission archive byte for byte.")


if __name__ == "__main__":
    main()
