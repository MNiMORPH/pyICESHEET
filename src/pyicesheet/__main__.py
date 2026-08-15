"""Command-line entry: ``python -m pyicesheet CONFIG.yml``.

Run a reconstruction described by a YAML config (see :mod:`pyicesheet.run`).
"""

from __future__ import annotations

import sys

from .run import load_config, run


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if len(argv) != 1 or argv[0] in ("-h", "--help"):
        print("usage: python -m pyicesheet CONFIG.yml", file=sys.stderr)
        return 0 if argv[:1] in (["-h"], ["--help"]) else 2
    surface = run(load_config(argv[0]))
    n = getattr(surface, "surface", getattr(surface, "elevation", None))
    import numpy as np
    print(f"reconstruction done: max surface {np.nanmax(n):.0f} m")
    return 0


if __name__ == "__main__":
    sys.exit(main())
