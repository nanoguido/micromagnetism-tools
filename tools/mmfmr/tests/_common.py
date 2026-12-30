"""Makes the package importable when the tests are run as standalone scripts."""
import os
import sys

TOOLS = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if TOOLS not in sys.path:
    sys.path.insert(0, TOOLS)

SCRATCH = os.environ.get("MMFMR_TMP")


def tmpdir(name):
    import tempfile
    base = SCRATCH or None
    if base:
        os.makedirs(base, exist_ok=True)
    return tempfile.mkdtemp(prefix=f"mmfmr_{name}_", dir=base)


def run_all(ns):
    fails = 0
    for k, f in sorted(ns.items()):
        if k.startswith("test_") and callable(f):
            try:
                f()
                print(f"PASS {k}")
            except Exception as e:  # noqa: BLE001
                fails += 1
                import traceback
                traceback.print_exc()
                print(f"FAIL {k}: {e}")
    sys.exit(1 if fails else 0)
