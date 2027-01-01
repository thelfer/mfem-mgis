#!/usr/bin/env python3
"""Audit default-communicator usage in the mfem-mgis library.

The library shall not use the default communicator (``MPI_COMM_WORLD``) nor
the MFEM world communicator (``mfem::Mpi::World``, ``mfem::Mpi::WorldSize``):
every collective operation is carried over the communicator of the mesh or of
the finite element space, retrieved with ``getMPICommunicator`` or with
``mfem::ParMesh::GetComm`` / ``mfem::FiniteElementSpace::GetComm``. This
script reports every such usage site found in ``src/`` and ``include/``; the
tests and the benchmarks are not inspected.

The job-level operations which have no mesh nor finite element space in scope
are provisional exceptions (issue #638): they are reported and classified but
not counted as violations. The classification is provisional: issue #638
settles the exact scope of the exception.

The script is warn-only: it prints the report and exits with a zero status.
With ``--strict`` it exits with a nonzero status when a usage site which does
not fall into a provisional exception is found.

Usage:
    python3 tools/audit_communicators.py [--strict] [source_root]

``source_root`` defaults to the repository root (the parent of this script's
directory).
"""

import argparse
import re
import sys
from pathlib import Path

# reuse the comment/string/preprocessor blanking of the exception audit tool
from audit_exceptions import strip_comments_strings, strip_preprocessor

# the patterns designating the default communicator
PATTERNS = [
    (re.compile(r"\bMPI_COMM_WORLD\b"), "MPI_COMM_WORLD"),
    (re.compile(r"\bMpi::World\w*"), "mfem::Mpi::World"),
    (re.compile(r"\bGetWorld\s*\("), "GetWorld()"),
]

# provisional exceptions (issue #638): files whose default-communicator usage
# sites are job-level operations or create the mesh. The mapping is
# provisional: issue #638 settles the exact scope.
PROVISIONAL_EXCEPTIONS = {
    "src/Config.cxx": "initialization and abort (job-level)",
    "src/Profiler.cxx": "profiling reductions (job-level)",
    "src/MeshDiscretization.cxx": "creation of the mesh",
    "include/MFEMMGIS/PartialQuadratureSpace.hxx":
        "default member initializer, overwritten by getMPICommunicator",
}


def audit_file(path):
    """Return the list of usage sites: (line, pattern, text)."""
    raw = path.read_text(errors="replace")
    text = strip_comments_strings(strip_preprocessor(raw))
    raw_lines = raw.split("\n")
    # line number of every offset
    line_of = lambda off: text.count("\n", 0, off) + 1  # noqa: E731
    sites = []
    seen = set()
    for pattern, name in PATTERNS:
        for m in pattern.finditer(text):
            line = line_of(m.start())
            if (line, name) in seen:
                continue
            seen.add((line, name))
            txt = (raw_lines[line - 1].strip()[:100]
                   if line <= len(raw_lines) else "")
            sites.append((line, name, txt))
    sites.sort()
    return sites


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--strict", action="store_true",
                        help="exit nonzero when an unclassified site is found")
    parser.add_argument("source_root", nargs="?", default=None)
    args = parser.parse_args()

    root = (Path(args.source_root).resolve() if args.source_root
            else Path(__file__).resolve().parent.parent)
    files = (sorted((root / "src").rglob("*.cxx"))
             + sorted((root / "include").rglob("*.hxx"))
             + sorted((root / "include").rglob("*.ixx")))

    categories = {}
    unclassified = []
    total = 0
    for f in files:
        rel = str(f.relative_to(root))
        for line, name, txt in audit_file(f):
            total += 1
            category = PROVISIONAL_EXCEPTIONS.get(rel)
            if category is None:
                categories["UNCLASSIFIED"] = categories.get("UNCLASSIFIED", 0) + 1
                unclassified.append(f"{rel}:{line} [{name}]\n    txt: {txt}")
            else:
                categories[category] = categories.get(category, 0) + 1
            print(f"{rel}:{line} [{name}]"
                  f" ({category if category else 'UNCLASSIFIED'})")
            print(f"    txt: {txt}")

    print("=== summary:", categories)
    print(f"=== {total} default-communicator usage sites,"
          f" {len(unclassified)} unclassified")
    if args.strict and unclassified:
        print(f"=== STRICT: {len(unclassified)} unclassified site(s); the"
              " library shall not use the default communicator outside the"
              " job-level operations (see issue #638)")
        sys.exit(1)


if __name__ == "__main__":
    main()