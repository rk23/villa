"""List the public object versions used by Villa's native range cache."""

import json
import struct
import sys
import zlib
from pathlib import Path

root = Path(sys.argv[1] if len(sys.argv) == 2 else ".")
cfg = json.loads((root / "configs" / "stock-grid.json").read_text())
grid = root / cfg["normal_grid_path"]
source = json.loads((grid / "normal-grids-remote.json").read_text())["url"]
entries = []
for cache in sorted(grid.rglob("*.grid.ranges")):
    with cache.open("rb") as stream:
        header = stream.read(28)
        magic, fmt, size, _, length = struct.unpack("<4sIQQI", header)
        if magic != b"VCGR" or fmt != 1 or length > 1024:
            raise ValueError(f"Unrecognized grid cache header: {cache.name}")
        version = stream.read(length)
        (crc,) = struct.unpack("<I", stream.read(4))
        if crc != zlib.crc32(header + version):
            raise ValueError(f"Bad grid cache header: {cache.name}")
    path = cache.relative_to(grid).with_suffix("").as_posix()
    entries.append({"path": path, "bytes": size, "etag": version.decode()})
if not entries:
    raise SystemExit("No native range-cache inputs were found.")
print(
    json.dumps(
        {"source": source, "slice_count": len(entries), "slices": entries}, indent=2
    )
)
