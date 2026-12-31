"""Why our enclosure of tau at R = 0.9 is 8e-7 wide: the bound for the far end of the last integral. One to two minutes in two processes.

    uv run python experiments/h2_vectors_blind_2/loose_tau.py > experiments/h2_vectors_blind_2/rerun/loose_tau

The quadrature of h2_check.py ends at x1 = 1 + exp(HIGH), HIGH = 5; `ends` bounds the rest. Here HIGH and the precision are set to other
values in this process only. The program itself is not changed, and the bound that we state is the one with HIGH = 5."""
import json
from concurrent.futures import ProcessPoolExecutor

from compare import CERTIFICATES

CASES = ("1.2", 5, 256), ("0.9", 5, 256), ("0.9", 5, 384), ("0.9", 6, 256)
INTEGRALS = "uu", "uHu", "r uu", "r uHu", "r HuHu"    # the order in which energy_and_tau computes them


def run(case):
    from chemcert.twoel import h2_check
    R, h2_check.HIGH, h2_check.PREC = case
    far, ends = [], h2_check.ends

    def recorded(*arguments):
        both = ends(*arguments)
        far.append(f"{float(both[1].upper()):.1e}")
        return both

    h2_check.ends = recorded
    try:
        data, lines = (CERTIFICATES / f"h2-depth-R{R}.json").read_bytes(), []
        lower, _ = h2_check.interval(h2_check.read(data), lines)
    finally:
        h2_check.ends = ends    # the next case may run in the same process
    tau, = (line.strip() for line in lines if " <= tau <= " in line)
    return (f"R = {R}, exponent {json.loads(data)['exponent']}, HIGH = {case[1]}, {case[2]} bits: L >= {float(lower):.10f}, {tau}\n"
            "    bounds for the far end: " + ", ".join(f"{name} {x}" for name, x in zip(INTEGRALS, far, strict=True)))


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as pool:
        print(*pool.map(run, CASES), sep="\n")
