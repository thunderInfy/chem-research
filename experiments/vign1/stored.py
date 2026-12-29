"""Stores what `check_frame.local` returns, so that `march` can be repeated in minutes. For diagnosis only: nothing here is a verdict,
and check_frame.py never reads these files.

    uv run python experiments/vign1/stored.py store CERTIFICATE.json {h2,gri30-c2,gri30,gri30-10atm} [--jobs 2]
    uv run python experiments/vign1/stored.py march CERTIFICATE.json {h2,gri30-c2,gri30,gri30-10atm} [--rows DIR] [--calls CALLS.npz]

One file per subinterval in out/rows-<certificate>-<checker>, the first 16 hex digits of the two SHA-256. `store` skips what is there.
`march` needs rows made by the same checker; with --rows, by another one whose `local` was compared by hand."""
import argparse
import json
import multiprocessing
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import check_frame as cf  # noqa: E402
from chemcert.source import Source  # noqa: E402
from check import Model, ball, reactor_of  # noqa: E402
from scaling import CASES  # noqa: E402

OUT = Path(__file__).resolve().parents[2] / "out"
JOB = {}


def file_of(folder, k):
    return folder / f"{k:05d}.npz"


def _store(k):
    path = file_of(JOB["folder"], k)
    if path.exists():
        return k, 0.0
    begin = time.process_time()
    rows = cf.local(JOB["model"], JOB["chain"], k)
    partial = path.with_suffix(f".{os.getpid()}.tmp")
    with open(partial, "wb") as file:
        np.savez_compressed(file, **{key: np.array([row[key] for row in rows]) for key in rows[0]})
    partial.replace(path)
    return k, time.process_time() - begin


def load(folder, count):
    """The rows of `local`, for as long as there are files."""
    for k in range(count):
        path = file_of(folder, k)
        if not path.exists():
            print(f"no row for subinterval {k} yet", flush=True)
            return
        with np.load(path) as data:
            data = {key: data[key] for key in data.files}
        yield [{key: v[u] for key, v in data.items()} for u in range(len(data["d"]))]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("what", choices=("store", "march"))
    parser.add_argument("certificate")
    parser.add_argument("case", choices=CASES)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--rows", type=Path)
    parser.add_argument("--calls", help="write the arguments of the last calls of `euler` here")
    args = parser.parse_args()
    source, checker = Source.read(args.certificate), Source.read(cf.__file__)
    certificate = json.loads(source.text)
    problem = certificate["problem"]
    model = Model(reactor_of(problem, *map(Source.read, CASES[args.case][0])))
    chain = cf.Chain(certificate, len(model.start))
    folder = args.rows or OUT / f"rows-{source.sha256[:16]}-{checker.sha256[:16]}"
    begin = time.perf_counter()
    if args.what == "store":
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "check_frame.py").write_bytes(checker.data)
        JOB.update(model=model, chain=chain, folder=folder)
        spent = 0.0
        with multiprocessing.get_context("fork").Pool(args.jobs) as pool:
            for k, seconds in pool.imap(_store, range(len(chain.where))):
                spent += seconds
                if k % 20 == 0:
                    print(f"{k} of {len(chain.where)}, {spent:.0f} CPU s, {time.perf_counter() - begin:.0f} s", flush=True)
        print(f"done, {spent:.0f} CPU s", flush=True)
        return 0
    calls, euler = [], cf.euler

    def recorded(a, d, left, h):
        calls.append((a, d, left, h))
        del calls[:-16]
        return euler(a, d, left, h)
    cf.euler = recorded
    try:
        margins = cf.march(chain, model.start, load(folder, len(chain.where)), ball(Fraction(problem["t0"]) + Fraction(problem["rise"])),
                           certificate["a"], certificate["b"])
        print("march passes on the stored rows (not a verdict)")
        for name, (value, where) in margins.items():
            print(f"  {name} {value:.2e}, {where}")
    except cf.Rejected as error:
        print(f"march: {error}")
    print(f"{time.perf_counter() - begin:.0f} s")
    if args.calls:
        np.savez(args.calls, **{key: np.array(v) for key, v in zip(("a", "d", "left", "h"), zip(*calls))})
    return 0


if __name__ == "__main__":
    sys.exit(main())
