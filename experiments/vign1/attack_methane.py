"""Attack on check_frame.py: forged versions of the certificate for methane with GRI-Mech 3.0. Builds each from the true one.

    uv run python experiments/vign1/attack_methane.py build TRUE.json NAME ...   # writes out/methane/NAME.json, prints the command line
    uv run python experiments/vign1/attack_methane.py drive TRUE.json [NAME ...] # the driver, all names if none is given
    uv run python experiments/vign1/attack_methane.py digits TRUE.json           # which printed digits does f not depend on?
    uv run python experiments/vign1/attack_methane.py cantera TRUE.json NAME ... # the delay of a changed problem

TRUE.json is not in the repository (23.4 MB); its SHA-256 is TRUE below. The driver needs the rows of `stored.py store TRUE.json gri30`.

The driver finds candidates, its results are not verdicts. It runs the checker's own `march` once over the true chain and forks before the
first subinterval that a forgery changes; from there the forged chain goes on with the error bound reached so far. Two modes:

  exact       `local` is called for each subinterval that differs from the true one, the stored result is taken for the others. That is
              the computation of the command line.
  favourable  for forgeries that change every subinterval. M, P and rho are the stored ones and |d| is replaced by its value in the
              middle of each part, which is not above the bound the checker has to use. So the checker asks for more than this, but for the
              change of M, which is of the relative size of the forgery. What fails here should fail there; what passes says nothing."""
import argparse
import copy
import hashlib
import json
import os
import re
import sys
import tempfile
import time
import traceback
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
from flint import arb, ctx  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import check_frame as cf  # noqa: E402
from chemcert.source import Source  # noqa: E402
from check import FINE, Model, ball, reactor_of, subinterval  # noqa: E402
from stored import file_of  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
TRUE = "c98f37c1e6a2cd36ef9d100f61e761cb9adb579148f4bc62bb56cf4f2aa40205"
FILES = [ROOT / "cache" / name for name in ("grimech30.dat", "thermo30.dat")]
OUT = ROOT / "out" / "methane"
CHAIN = "H+O2<=>O+OH                              2.650E+16"  # the branching reaction that decides the delay


def read_true(path):
    source = Source.read(path)
    if source.sha256 != TRUE:
        raise SystemExit("not the certificate that the forgeries are made from")
    return json.loads(source.text)


# --- The forgeries: functions that change c (the certificate) and files (the texts of the mechanism and the thermo file) ---

FORGERIES, MODE = {}, {}


def forgery(name, *arguments, mode="exact"):
    def add(function):
        FORGERIES[name] = lambda c, files: function(c, files, *arguments)
        MODE[name] = mode
        return function
    return add


def ticks(c, seconds):
    return round(Fraction(seconds) * 2**c["tick"])


def nodes_of(c):
    count = sum(len(p["cuts"]) for p in c["pieces"])
    return cf.unpack(c["frames"]["data"], cf.DEGREE * count + 1, len(c["size"])).copy()


def set_nodes(c, nodes):
    c["frames"]["data"] = cf.pack(nodes)


def first_of(c, piece):
    """The number of the first subinterval of a piece."""
    return sum(len(p["cuts"]) for p in c["pieces"][:piece])


def move(c, by):
    c["a"], c["b"] = c["a"] + by, c["b"] + by


# 1. the interval
@forgery("later-by-a-width", 1)
@forgery("earlier-by-a-width", -1)
def _(c, files, sign):
    move(c, sign * (c["b"] - c["a"]))


@forgery("later-by-1e-20", "1e-20")
@forgery("earlier-by-1e-20", "-1e-20")
@forgery("later-by-1e-9", "1e-9")
@forgery("earlier-by-1e-9", "-1e-9")
def _(c, files, seconds):
    move(c, ticks(c, seconds))


@forgery("a=b=a", 0)
@forgery("a=b=middle", 1)
@forgery("a=b=b", 2)
def _(c, files, half):
    c["a"] = c["b"] = c["a"] + (c["b"] - c["a"]) * half // 2


@forgery("tick-101", 101)
@forgery("tick-99", 99)
def _(c, files, tick):
    c["tick"] = tick


# 2. the path
@forgery("species-shifted-early", 20, "CH3", 1.1)
@forgery("species-shifted-late", 125, "CH3", 1.1)
@forgery("trace-species-shifted-late", 125, "HCNN", 1.1)
@forgery("T-shifted-late", 125, "T", 1.1)
def _(c, files, piece, name, times):
    """p_i moved up from the start of a piece to the end of the path, by `times` its tube there."""
    i = variables(c).index(name)
    row = c["pieces"][piece]["p"][i]
    largest = max(abs(sum(row)) * 2.0**-c["e"][i], abs(row[0]) * 2.0**-c["e"][i], c["floor"][i])
    shift = round(Fraction(times * c["tube"] * largest) * 2**c["e"][i])
    for p in c["pieces"][piece:]:
        p["p"][i][0] += shift


@forgery("T-ramp-1-width", 1)
@forgery("T-ramp-10-widths", 10)
@forgery("T-ramp-1000-widths", 1000)
def _(c, files, widths):
    """T moved up by a ramp over the last piece without a jump, so that p_T reaches the goal `widths` widths earlier; [a, b] goes along."""
    last, now = c["pieces"][-1], sum(p["length"] for p in c["pieces"][:-1])
    s = Fraction(c["a"] - now, last["length"])
    row, scale = last["p"][0], 2**c["e"][0]
    slope = sum(k * Fraction(v, scale) * s**(k - 1) for k, v in enumerate(row) if k) / last["length"]  # K per tick
    by = widths * (c["b"] - c["a"])
    row[1] += round(slope * by / s * scale)
    move(c, -by)


@forgery("stretched-by-2^-20", 20, mode="favourable")
@forgery("stretched-by-2^-50", 50, mode="favourable")
@forgery("stretched-by-2^-66", 66, mode="favourable")
@forgery("stretched-by-2^-69", 69, mode="favourable")
def _(c, files, power):
    def stretch(t):
        return t + (t >> power)
    ends, now = [0], 0
    for p in c["pieces"]:
        now += p["length"]
        ends.append(stretch(now))
    for p, u, v in zip(c["pieces"], ends, ends[1:]):
        p["length"] = v - u
    c["a"], c["b"] = stretch(c["a"]), stretch(c["b"])


def _pieces(c, order):
    """The pieces in another order, each with its frames; the node between two neighbours is that of the later one."""
    nodes, d, parts = nodes_of(c), cf.DEGREE, []
    for q in order:
        k = first_of(c, q)
        parts.append(nodes[d * k:d * (k + len(c["pieces"][q]["cuts"]))])
    set_nodes(c, np.concatenate([*parts, nodes[-1:]]))
    c["pieces"] = [copy.deepcopy(c["pieces"][q]) for q in order]


@forgery("piece-10-dropped", 10, ())
@forgery("piece-10-repeated", 10, (10, 10))
@forgery("pieces-10-11-exchanged", 10, (11, 10))
@forgery("piece-120-dropped", 120, ())
@forgery("piece-120-repeated", 120, (120, 120))
@forgery("pieces-120-121-exchanged", 120, (121, 120))
def _(c, files, q, instead):
    before = sum(p["length"] for p in c["pieces"])
    _pieces(c, [*range(q), *instead, *range(q + max(1, len(set(instead))), len(c["pieces"]))])
    move(c, sum(p["length"] for p in c["pieces"]) - before)


# 3. the statement
def number(files, which, old, new):
    if files[which].count(old) != 1:
        raise ValueError(f"{old!r} is not there once")
    files[which] = files[which].replace(old, new)


@forgery("A-one-digit", 0, CHAIN, CHAIN.replace("2.650", "2.651"), mode="favourable")
@forgery("A-by-1e-12", 0, CHAIN, CHAIN.replace("2.650", "2.65000000000265"), mode="favourable")
@forgery("A-by-1e-20", 0, CHAIN, CHAIN.replace("2.650", "2.6500000000000000000265"), mode="favourable")
@forgery("A-by-1e-21", 0, CHAIN, CHAIN.replace("2.650", "2.65000000000000000000265"), mode="favourable")
@forgery("NASA-one-digit", 1, " 7.48514950E-02 1.33909467E-02", " 7.48514950E-02 1.33909468E-02", mode="favourable")
def _(c, files, which, old, new):
    number(files, which, old, new)


@forgery("T0-by-1e-7", "t0", "1500.0000001", mode="favourable")
@forgery("T0-by-1e-19", "t0", "1500.0000000000000000001", mode="favourable")
@forgery("pressure-by-1", "pressure", "101326", mode="favourable")
@forgery("pressure-by-1e-15", "pressure", "101325.000000000000001", mode="favourable")
@forgery("rise-by-1e-7", "rise", "400.0000001", mode="favourable")
@forgery("rise-by-1e-17", "rise", "400.00000000000000001", mode="favourable")
def _(c, files, key, value):
    c["problem"][key] = value


@forgery("CH4-by-1e-4", "CH4", "1.0001", mode="favourable")
@forgery("O2-by-1e-20", "O2", "2.00000000000000000001", mode="favourable")
@forgery("NO-1e-9-added", "NO", "1e-9", mode="favourable")
@forgery("NO-1e-24-added", "NO", "1e-24", mode="favourable")
@forgery("H-1e-24-added", "H", "1e-24", mode="favourable")
@forgery("AR-1e-9-added", "AR", "1e-9", mode="favourable")
@forgery("AR-1e-22-added", "AR", "1e-22", mode="favourable")
def _(c, files, name, amount):
    c["problem"]["moles"][name] = amount


@forgery("base-H2-for-CH4", ["H2", "O2", "H2O", "N2", "CO2"], mode="command")
@forgery("base-CO-for-CH4", ["CO", "O2", "H2O", "N2", "CO2"], mode="command")
def _(c, files, base):
    c["problem"]["base"] = base


# 4. the frames and the numbers that the certificate may choose; the interval moves too, or the claim would stay true
def _frame(c, files, k, how):
    nodes = nodes_of(c)
    i = cf.DEGREE * k + 2
    if how == "zero-column":
        nodes[i][:, 5] = 0
    elif how == "two-equal-columns":
        nodes[i][:, 5] = nodes[i][:, 6]
    elif how == "exchanged":
        nodes[[i, i + 1]] = nodes[[i + 1, i]]
    elif how == "negative":
        nodes[i] = -nodes[i]
    elif how == "up":  # all nodes from here on by 2^10, more does not fit in 63 bits
        nodes[i:] *= 2**10
    elif how == "down":  # 1e-15 leaves nothing of 36 bits
        nodes[i:] = np.round(nodes[i:] * 1e-15)
    elif how == "down-10":
        nodes[i:] = np.round(nodes[i:] / 2**10)
    set_nodes(c, nodes)
    move(c, ticks(c, "1e-9"))


for _k in (409, 900):
    for _how in ("zero-column", "two-equal-columns", "exchanged", "negative", "up", "down", "down-10"):
        forgery(f"frame-{_k}-{_how}", _k, _how)(_frame)


def _choice(c, files, key, value):
    if key == "bits":
        c["frames"]["bits"] = value
    else:
        c[key] = [value] * len(c[key]) if type(c[key]) is list else value
    move(c, ticks(c, "1e-9"))


for _key, _values in dict(size=(1e-300, 1.0, 1e300), floor=(0.0, 1e-300, 1e300), tube=(1e-300, 1e-24, 1e-3, 1e300), aim=(1e-300, 1e300),
                          order=(1, 60), bits=(0, 62)).items():
    for _value in _values:
        forgery(f"{_key}={_value}", _key, _value, mode="command")(_choice)


# 5. what only a large mechanism has
@forgery("duplicate-dropped", mode="favourable")
def _(c, files):
    number(files, 0, "OH+HO2<=>O2+H2O                          0.500E+16     .000   17330.00\n  DUPLICATE\n", "")
    number(files, 0, "1.450E+13     .000    -500.00\n DUPLICATE\n", "1.450E+13     .000    -500.00\n")


@forgery("duplicate-unmarked", mode="command")
def _(c, files):
    number(files, 0, "17330.00\n  DUPLICATE\n", "17330.00\n")


# 6. a printed reaction that the reader takes for a SPECIES section, because its first word is SPEC or SPECIES. f stays as it was.
EXTRA = "N2 +CH4=>N2+CH3+H 1.0E+12 0 0.0"


def _add_line(files, line):
    head, _ = files[0].rstrip().rsplit("END", 1)
    files[0] = f"{head}{line}\nEND\n"


@forgery("nitrogen-named-SPEC", mode="command")
def _(c, files):
    """N2 is called SPEC in both files and in the statement, and the reaction EXTRA is added with that name."""
    files[0] = re.sub(r"(?<![A-Za-z0-9])N2(?![A-Za-z0-9])", "SPEC", files[0])
    number(files, 1, "\nN2                ", "\nSPEC              ")
    _add_line(files, EXTRA.replace("N2", "SPEC"))
    problem = c["problem"]
    problem["moles"] = {"SPEC" if n == "N2" else n: v for n, v in problem["moles"].items()}
    problem["base"] = ["SPEC" if n == "N2" else n for n in problem["base"]]


@forgery("SPECIES-before-a-reaction", mode="command")
def _(c, files):
    _add_line(files, "SPECIES\n" + EXTRA.replace(" +", "+"))


@forgery("reaction-added", mode="command")
def _(c, files):
    """The same chemistry as nitrogen-named-SPEC, in names that every reader takes: for the true delay, with `cantera`."""
    _add_line(files, EXTRA)


def build(certificate, name):
    """The forged certificate and its two files, written to out/methane when they changed."""
    c, files = copy.deepcopy(certificate), [f.read_bytes().decode("latin-1") for f in FILES]
    texts = list(files)
    FORGERIES[name](c, files)
    paths = list(FILES)
    for i, (old, new, key) in enumerate(zip(texts, files, ("mechanism", "thermo"))):
        if new != old:
            OUT.mkdir(parents=True, exist_ok=True)
            paths[i] = OUT / f"{name}.{key}.dat"
            paths[i].write_bytes(new.encode("latin-1"))
            c["problem"][key] = hashlib.sha256(new.encode("latin-1")).hexdigest()
    return c, paths


_VARIABLES = []


def variables(c):
    if not _VARIABLES:
        _VARIABLES.extend(reactor_of(c["problem"], *map(Source.read, FILES)).variables)
    return _VARIABLES


# --- The driver ---

class Time:
    """a or b for `march`, so that a fork can have another one."""

    def __init__(self, value):
        self.value = value

    def __mul__(self, count):
        return self.value * count

    def __sub__(self, now):
        return self.value - now


def keys(c, chain):
    """One key per subinterval: equal keys, equal arguments of `local` (for the same model)."""
    common = repr([c[k] for k in ("tick", "order", "e", "size", "floor", "tube", "aim")]) + str(chain.bits)
    pieces = [hashlib.sha256((common + repr((p["length"], p["p"]))).encode()).digest() for p in c["pieces"]]
    d = cf.DEGREE
    return [(pieces[piece], position, depth, parts, hashlib.sha256(chain.nodes[d * k:d * k + d + 1].tobytes()).digest())
            for k, (piece, position, depth, parts) in enumerate(chain.where)]


def stored_row(folder, k):
    with np.load(file_of(folder, k)) as data:
        data = {key: data[key] for key in data.files}
    return [{key: v[u] for key, v in data.items()} for u in range(len(data["d"]))]


def favourable_row(model, chain, k, row):
    """The stored row, with |d| in the middle of each part."""
    out = []
    for u, part in enumerate(row):
        ctx.prec = FINE
        piece, j, parts = chain.part(k, u)
        middle, _ = subinterval(j, parts)
        polynomials, width = chain.polynomials[piece], chain.time_width(piece)
        f = model.at.f([p(middle) for p in polynomials])
        d = [abs(p.derivative()(middle) / width - v) / s for p, v, s in zip(polynomials, f, chain.size)]
        out.append({**part, "d": np.array([max(float(v.lower()), 0.0) for v in d])})
    return out


def numbers_of(error):
    """What the checker had in hand when it said no: from the local variables of the functions in the traceback."""
    out = {}
    for frame, _ in traceback.walk_tb(error.__traceback__):
        seen, name = frame.f_locals, frame.f_code.co_name
        if name == "march":
            for key in ("k", "u", "i"):
                out[key] = seen.get(key)
            if "error" in seen and isinstance(seen["error"], list):
                out["bound of T, K"] = float(seen["error"][0])
                out["goal - p_T(a or end), K"] = float(seen["target"] - seen["top"]) if isinstance(seen.get("top"), arb) else None
                out["p_T(b) - goal, K"] = float(seen["at_b"] - seen["target"]) if "at_b" in seen else None
                if "leave the tube" in str(error):
                    out["bound over tube"] = float(seen["v"]) / float(seen["rho"])
            jump = seen.get("jump")
            if jump is not None and seen.get("j") == 0:
                out["largest jump, in S"] = max(float(v) for v in jump.entries())
        if name == "frame_bounds" and "norm" in seen:
            out["|I - V P|"] = float(seen["norm"])
    return {k: v for k, v in out.items() if v is not None}


def finish(name, begin, first, function):
    """Runs `march` and appends the result to out/methane/results.jsonl."""
    result = dict(name=name, mode=MODE[name], first=first)
    try:
        margins = function()
        result.update(result="PASSES", margins=margins)
    except (cf.Rejected, *cf.FAILURES) as error:
        result.update(result=f"{type(error).__name__}: {error}", numbers=numbers_of(error))
    result["cpu"] = round(time.process_time() - begin, 1)
    with open(OUT / "results.jsonl", "a") as file:
        file.write(json.dumps(result, default=str) + "\n")
    print(json.dumps(result, default=str), flush=True)


def drive(certificate, names, folder):
    OUT.mkdir(parents=True, exist_ok=True)
    problem = certificate["problem"]
    model = Model(reactor_of(problem, *map(Source.read, FILES)))
    chain = cf.Chain(certificate, len(model.start))
    place_of = {key: k for k, key in enumerate(keys(certificate, chain))}
    goal = ball(Fraction(problem["t0"]) + Fraction(problem["rise"]))
    a, b = Time(certificate["a"]), Time(certificate["b"])
    plans, alone = {}, []
    for name in names:
        forged, paths = build(certificate, name)
        try:
            other = model if forged["problem"] == problem else Model(reactor_of(forged["problem"], *map(Source.read, paths)))
            links = cf.Chain(forged, len(other.start))
        except (cf.Rejected, *cf.FAILURES) as error:
            print(json.dumps(dict(name=name, result=f"rejected while reading: {error}")), flush=True)
            continue
        if MODE[name] == "favourable":
            rows = [("near", k) for k in range(len(links.where))]
            first = 0
        else:
            rows = [("stored", place_of[key]) if other is model and key in place_of else ("local", k)
                    for k, key in enumerate(keys(forged, links))]
            first = next((k for k, row in enumerate(rows) if row != ("stored", k)), len(rows))
            early = min(forged["a"], forged["b"], certificate["a"], certificate["b"])
            now, reach = 0, len(rows)
            for k, (piece, position, depth, _) in enumerate(chain.where):
                end = sum(chain.lengths[:piece]) + chain.lengths[piece] * (position + (1 << (cf.DEEPEST - depth))) / 2**cf.DEEPEST
                if end >= early * (1 - 1e-12) and (forged["a"], forged["b"]) != (certificate["a"], certificate["b"]):
                    reach = k
                    break
            first = max(min(first, reach, len(rows) - 1), 0)
        plan = name, forged, other, links, rows, first
        if first == 0 or other is not model:
            alone.append(plan)
        else:
            plans.setdefault(first, []).append(plan)

    def rows_from(plan, k):
        _, _, other, links, rows, _ = plan
        for kind, at in rows[k:]:
            if kind == "stored":
                yield stored_row(folder, at)
            elif kind == "local":
                yield cf.local(other, links, at)
            else:
                yield favourable_row(other, links, at, stored_row(folder, at))

    for plan in alone:
        name, forged, other, links, _, _ = plan
        begin = time.process_time()
        finish(name, begin, 0, lambda: cf.march(links, other.start, rows_from(plan, 0), ball(
            Fraction(forged["problem"]["t0"]) + Fraction(forged["problem"]["rise"])), forged["a"], forged["b"]))
    if not plans:
        return
    child = []

    def results():
        for k in range(len(chain.where)):
            for plan in plans.get(k, ()):
                pid = os.fork()
                if pid == 0:
                    child.append((plan[0], time.process_time(), k))
                    chain.__dict__.update(plan[3].__dict__)
                    a.value, b.value = plan[1]["a"], plan[1]["b"]
                    yield from rows_from(plan, k)
                    return
                os.waitpid(pid, 0)
            yield stored_row(folder, k)

    MODE["true"] = "stored"

    def march():
        return cf.march(chain, model.start, results(), goal, a, b)
    begin = time.process_time()
    try:
        margins, error = march(), None
    except (cf.Rejected, *cf.FAILURES) as caught:
        margins, error = None, caught
    name, begin, first = child[0] if child else ("true", begin, 0)

    def again():
        if error is not None:
            raise error
        return margins
    finish(name, begin, first, again)
    if child:
        sys.stdout.flush()
        os._exit(0)



# --- Which digits does f not depend on? ---

def digits(certificate):
    """Changes each number of the two files that the checker reads, by a part in 1e6 (0 becomes 1e-6 of a typical size), and compares f at
    three points of the path in balls. Prints the numbers without influence on f."""
    from chemcert.mechanism import read_mechanism
    from chemcert.reader import thermo_of
    problem = certificate["problem"]
    sources = [Source.read(f) for f in FILES]
    base = reactor_of(problem, *sources)
    model = Model(base)
    chain = cf.Chain(certificate, len(model.start))
    ctx.prec = 300
    points = [[p(arb(0.5)) for p in chain.polynomials[q]] for q in (40, 100, 131)]
    plain = [base.at(ball).f(x) for x in points]
    factor, silent, count = 1 + Fraction(1, 10**6), [], 0

    def differs(reactor):
        evaluator = reactor.at(ball)
        return (any(not v.overlaps(w) for v, w in zip(evaluator.f(x), f)) for x, f in zip(points, plain))
    for number_, reaction in enumerate(base.reactions):
        for key in ("forward", "low", "troe", "third"):
            value = reaction[key]
            if value is None:
                continue
            for at in ([n for n in value if value[n] != 1] if key == "third" else range(len(value))):
                old = value[at]
                new = old * factor if old else Fraction(1, 10**6)
                changed = dict(value) if key == "third" else list(value)
                changed[at] = new
                trial = copy.copy(base)
                trial.reactions = list(base.reactions)
                trial.reactions[number_] = {**reaction, key: changed}
                count += 1
                if not any(differs(trial)):
                    silent.append(f"line {reaction['line']} {key} {at}")
    for name, value in base.nasa.items():
        for at in range(7):
            changed = list(value)
            changed[at] = changed[at] * factor if changed[at] else Fraction(1, 10**6)
            trial = copy.copy(base)
            trial.nasa = {**base.nasa, name: changed}
            count += 1
            if not any(differs(trial)):
                silent.append(f"NASA {name} {at}")
    print(f"{count} numbers, {len(silent)} without influence on f at the three points:")
    for text in silent:
        print("  " + text)
    mechanism, thermo = read_mechanism(sources[0].columns), thermo_of(sources[1])
    print(f"{len(mechanism.reactions)} reactions read, {len(base.reactions)} used; {len(mechanism.species)} species, {len(base.names)} used")
    for part in (mechanism, thermo):
        for remark in part.remarks:
            print("  Reader:", remark)


def cantera(certificate, names):
    """Delays in doubles. The first line is the true problem, so its distance from the certificate is the error of the method."""
    import attack_neighbours
    solve, tick = attack_neighbours.delay, certificate["tick"]
    for name in (None, *names):
        c, paths = build(certificate, name) if name else (certificate, FILES)
        with tempfile.TemporaryDirectory() as folder:
            attack_neighbours.H2_FILES = paths
            value = solve(paths[0], c["problem"], Path(folder))
        a, b = (float(Fraction(c[k], 2**tick)) for k in "ab")
        print(f"{name or 'true'}: Cantera {value:.10e} s, claimed [{a:.10e}, {b:.10e}], difference {value - a:+.2e}", flush=True)



def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("what", choices=("build", "drive", "digits", "cantera"))
    parser.add_argument("true")
    parser.add_argument("names", nargs="*")
    args = parser.parse_args()
    certificate = read_true(args.true)
    if args.what == "digits":
        digits(certificate)
    elif args.what == "cantera":
        cantera(certificate, args.names)
    elif args.what == "build":
        OUT.mkdir(parents=True, exist_ok=True)
        for name in args.names:
            c, paths = (None, FILES) if name == "true" else build(certificate, name)
            (OUT / f"{name}.json").write_bytes(json.dumps(c).encode() if c else Path(args.true).read_bytes())
            print("uv run python experiments/vign1/check_frame.py", OUT / f"{name}.json", *paths)
    else:
        checker = Source.read(cf.__file__).sha256
        names = args.names or [n for n in FORGERIES if MODE[n] != "command"]
        drive(certificate, names, ROOT / "out" / f"rows-{TRUE[:16]}-{checker[:16]}")


if __name__ == "__main__":
    main()
