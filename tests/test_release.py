"""Run with python3 tests/test_release.py BUILD_DIR after building COSMA."""

import csv
import itertools
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

bin_dir = Path(sys.argv[1]).resolve() / "bin"
here = Path(__file__).resolve().parent


def run(*args):
    return subprocess.run(args, cwd=work, text=True, capture_output=True, check=True)


with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    eoc = work / "data.eoc"
    run(bin_dir / "eoc_preprocess", here / "data.graph", eoc)
    content = eoc.read_bytes()
    offset = content.index(b"EOCGLB02")
    entries, = struct.unpack_from("=Q", content, offset + 8)
    counts = dict(struct.iter_unpack("=Qq", content[offset + 16:]))
    assert entries == len(counts) == 29
    assert [counts[k] for k in (58, 63, 1048575)] == [60, 60, 120]

    for exe, mode in itertools.product(("orcost", "orcost_large"), ("eoc", "cfl")):
        command = [bin_dir / exe, here / "data.graph", here / "query.graph",
                   "--data-edge-orbit", eoc, "--filter", mode, "--output-dir", work]
        run(*command)
        with (work / "data_query.csv").open() as stream:
            assert int(next(csv.DictReader(stream))["matches"]) == 60

    # Exercise both sides of the independent-vertex cutoff and more than
    # one mask word. Unique labels give each query exactly one embedding.
    for size in (63, 64, 65, 128):
        edges = [(i, i + 1) for i in range(size - 1)] + [(0, 2)]
        degrees = [0] * size
        for u, v in edges:
            degrees[u] += 1
            degrees[v] += 1
        graph = work / f"tail{size}.graph"
        graph.write_text(f"t {size} {len(edges)}\n" +
                         "".join(f"v {u} {u} {d}\n" for u, d in enumerate(degrees)) +
                         "".join(f"e {u} {v}\n" for u, v in edges))
        stats = graph.with_suffix(".eoc")
        run(bin_dir / "eoc_preprocess", graph, stats)
        exe = "orcost" if size <= 64 else "orcost_large"
        run(bin_dir / exe, graph, graph, "--data-edge-orbit", stats, "--output-dir", work)
        with (work / f"tail{size}_tail{size}.csv").open() as stream:
            assert int(next(csv.DictReader(stream))["matches"]) == 1

    eoc.write_bytes(content[:offset] + b"EOCGLB01" + content[offset + 8:])
    for mode in ("eoc", "cfl"):
        result = subprocess.run([bin_dir / "orcost", here / "data.graph", here / "query.graph",
                                 "--data-edge-orbit", eoc, "--filter", mode],
                                cwd=work, text=True, capture_output=True)
        assert result.returncode and "regenerate" in result.stderr
print("Global counts, both filter paths, both binaries and legacy-format checks passed.")
