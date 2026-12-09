"""Extract the aggregation toolchain (GTAP12b/GTAP/*, without the year folders) of the GTAP 12b
package into a new empty folder, with a receipt. Nothing is run."""
import hashlib, io, json, sys, zipfile
from pathlib import Path

source, target = Path(sys.argv[1]), Path(sys.argv[2])
assert not target.exists() or not any(target.iterdir()), "target must be new or empty"
target.mkdir(parents=True, exist_ok=True)
outer = zipfile.ZipFile(source)
inner_name = [n for n in outer.namelist() if n.lower().endswith(".pkg")]
package = zipfile.ZipFile(io.BytesIO(outer.read(inner_name[0]))) if inner_name else outer
kept = {}
for info in package.infolist():
    if info.is_dir():
        continue
    parts = info.filename.replace("\\", "/").split("/")
    leaf = parts[-1]
    # only the program folder itself: GTAP12b/GTAP/<file>, not the year subfolders
    if len(parts) == 3 and parts[1] == "GTAP":
        assert "/" not in leaf and "\\" not in leaf and leaf not in (".", "..")
        blob = package.read(info)
        (target / leaf).write_bytes(blob)
        kept[leaf] = {"bytes": len(blob), "sha256": hashlib.sha256(blob).hexdigest()}
(target / "extract_receipt.json").write_text(json.dumps({"source": str(source), "extracted": kept}, indent=1),
                                             encoding="utf-8")
print(f"extracted {len(kept)} files to {target}")
