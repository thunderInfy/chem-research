"""The reactor model of the ignition-delay certificates: right-hand side and Jacobian over any number type. Trusted.

Adiabatic, constant volume, homogeneous, ideal gas, mass action. Concentrations in mol/cm3, T in K, t in s:

  c_k' = omega_k(T, c),   T' = -sum_k u_k omega_k / sum_k c_k (cp_k - R),   u_k = h_k - R T.

Every number comes from the printed decimals, read exactly by chemcert.mechanism and chemcert.reader. Constants: R =
8.31446261815324 J/(mol K), 1 cal = 4.184 J, standard pressure 101325 Pa.

Elements and energy are conserved exactly, so the state is x = (T, c of the free species). The base species (one per element
that reacts, plus one) follow from the conserved amounts, which are linear in c at a given T:
  c_base = p + s N,  p = particular solution of the element balances with p = 0 for the last base species,
  N = the reaction among the base species,  s = (U0 - sum_k u_k(T) c_k with p for the base) / sum_base N_k u_k(T).
Inert species keep their initial amounts. No concentration has to be positive for any of this. Every denominator has to be
nonzero, which the balls show (`inverse`). A falloff reaction without TROE may have [M] = 0: its rate is 0 there. With TROE the
logarithm of Pr is taken, so Pr has to be positive, and the balls show that too (`log`).

`inverse` accepts either sign. The sum of c_k (cp_k - R) is positive on the way because it is positive at t = 0, continuous, and
nonzero on every box (notes/theorems-kinetics.md, gap G13). Reactor tests the sign at t = 0, in exact fractions.

One NASA range is used: the high one for every species with Tmid <= T0, the low one for the others. `t_low` and `t_high` bound
the temperatures where that is what the file says for every species that the mechanism declares, also for one that takes no part and
is dropped (gap G15). `range` says it in words, with the species that set the ends. The caller has to show that T stays there.

The functions work for floats, flint.arb and flint.arb_series. This file imports no search code."""
import math
from fractions import Fraction

from flint import arb_series

from chemcert.balance_check import ENERGY_IN_KELVIN, GAS_CONSTANT, STANDARD_PRESSURE
from chemcert.mechanism import parse_rate_number, undeclared_repeats

R = GAS_CONSTANT


def exp(x):
    """A float below about 5e-324 is 0. `log` and `inverse` refuse that 0."""
    return math.exp(x) if isinstance(x, float) else x.exp()


def _lead(x):
    return x[0] if isinstance(x, arb_series) else x


def _finite(x):
    """x. Raises ArithmeticError if it is a float that overflowed."""
    if isinstance(x, float) and not math.isfinite(x):
        raise ArithmeticError("a denominator too close to zero for a float")
    return x


def log(x):
    """Raises ArithmeticError unless the argument is proven positive."""
    if not _lead(x) > 0:
        raise ArithmeticError("the logarithm of a number that is not proven positive (a float can be 0 by underflow)")
    return math.log(x) if isinstance(x, float) else x.log()


def inverse(x):
    """Raises ArithmeticError unless the argument is proven nonzero. (In arb, 0 times an unbounded ball is 0, so a
    division by zero need not show in the result.)"""
    if not (_lead(x) > 0 or _lead(x) < 0):
        raise ArithmeticError("a denominator that is not proven nonzero (a float can be 0 by underflow)")
    return _finite(1 / x)


class D:
    """A value with its derivatives with respect to named variables; those not listed are zero."""
    __slots__ = ("v", "d")

    def __init__(self, v, d=None):
        self.v, self.d = v, d or {}

    def __mul__(self, o):
        if not isinstance(o, D):
            return D(self.v * o, {k: x * o for k, x in self.d.items()})
        d = {k: x * o.v for k, x in self.d.items()}
        for k, x in o.d.items():
            d[k] = d[k] + self.v * x if k in d else self.v * x
        return D(self.v * o.v, d)

    def __add__(self, o):
        if not isinstance(o, D):
            return D(self.v + o, self.d)
        d = dict(self.d)
        for k, x in o.d.items():
            d[k] = d[k] + x if k in d else x
        return D(self.v + o.v, d)

    def __neg__(self):
        return D(-self.v, {k: -x for k, x in self.d.items()})

    def __sub__(self, o):
        return self + (-o)

    def chain(self, value, slope):
        return D(value, {k: slope * x for k, x in self.d.items()})

    def inv(self):
        i = inverse(self.v)
        return self.chain(i, -_finite(i * i))

    def exp(self):
        e = exp(self.v)
        return self.chain(e, e)

    def log(self):
        return self.chain(log(self.v), inverse(self.v))


def _solve(matrix, right):
    """Exact solution of a square rational system; right is a list of columns' entries per row."""
    n = len(matrix)
    rows = [list(map(Fraction, a)) + list(map(Fraction, b)) for a, b in zip(matrix, right)]
    for i in range(n):
        pivot = next((r for r in range(i, n) if rows[r][i]), None)
        if pivot is None:
            raise ValueError("the base species do not determine the elements")
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for r in range(n):
            if r != i and rows[r][i]:
                rows[r] = [x - rows[r][i] * y for x, y in zip(rows[r], rows[i])]
    return [row[n:] for row in rows]


def some(names):
    return ", ".join(names[:3]) + (f" and {len(names) - 3} more" if len(names) > 3 else "")


def cards(mechanism, thermo):
    """Declared species -> its thermo data. Every one needs them, also one that takes no part: its temperature range counts."""
    missing = [n for n in mechanism.species if n not in thermo.species]
    if missing:
        raise ValueError(f"{some(missing)} (declared in the mechanism): no data in the thermo file, so the temperature range is not known")
    return {n: thermo.species[n] for n in mechanism.species}


class Reactor:
    """Exact data. `at(convert)` returns the functions over one number type; convert maps a Fraction to a scalar."""

    def __init__(self, mechanism, thermo, t0, pressure, moles, base):
        """t0 in K, pressure in Pa, moles: relative initial amounts, base: the base species, all exact."""
        self.t0 = Fraction(t0)
        species = [n for n in mechanism.species]
        if {"T", "m"} & set(species):  # keys and spellings of the temperature and of the third body, (+m)
            raise ValueError("a species named T or m is not supported")
        active = {n for r in mechanism.reactions for n in r.nu}
        self.active = [n for n in species if n in active]
        self.base = list(base)
        self.free = [n for n in self.active if n not in self.base]
        involved = {n for r in mechanism.reactions for n in (*r.left, *r.right)}
        self.inert = [n for n in species if n not in active and (moles.get(n) or n in involved)]
        self.names = self.active + self.inert
        if not set(self.base) <= active or not set(moles) <= set(self.names):
            raise ValueError("a base species that does not react, or a species that is not in the mechanism")
        self.variables = ["T", *self.free]
        total = sum(map(Fraction, moles.values()))
        density = Fraction(pressure) / (R * self.t0) / 10**6
        self.start = {n: Fraction(moles.get(n, 0)) / total * density for n in self.names}

        declared = cards(mechanism, thermo)
        data = {n: declared[n] for n in self.names}
        for n, s in data.items():
            if s.phase != "G":
                raise ValueError(f"species {n} has the phase {s.phase!r} in the thermo file: only gases, phase 'G', are supported")
        up = {n: s.tmid.value <= self.t0 for n, s in declared.items()}
        self.nasa = {n: [a.value for a in (s.high if up[n] else s.low)] for n, s in data.items()}
        self._set_range({n: (s.tmid.value, s.thigh.value) if up[n] else (s.tlow.value, s.tmid.value) for n, s in declared.items()})
        self._check_heat()

        elements = sorted({e for n in self.active for e, c in data[n].composition.items() if c})
        count = {n: [Fraction(data[n].composition.get(e, 0)) for e in elements] for n in self.active}
        for r in mechanism.reactions:
            for e in range(len(elements)):
                if sum(v * count[n][e] for n, v in r.nu.items()):
                    raise ValueError(f"line {r.line} does not balance")
        if len(self.base) != len(elements) + 1:
            raise ValueError("need one base species more than elements")
        *first, last = self.base
        others = [last, *self.free]
        solved = _solve([[count[b][e] for b in first] for e in range(len(elements))],
                        [[count[n][e] for n in others]
                         + [sum(self.start[n] * count[n][e] for n in self.active)] for e in range(len(elements))])
        # c_first = amount - sum over others of share * c
        self.amount = {b: row[-1] for b, row in zip(first, solved)}
        self.share = {b: dict(zip(others, row)) for b, row in zip(first, solved)}
        self.amount[last], self.share[last] = Fraction(0), {}
        self.formation = {**{b: -self.share[b][last] for b in first}, last: Fraction(1)}  # N

        repeated = undeclared_repeats(mechanism.reactions)
        if repeated:
            raise ValueError(f"the same reaction on lines {repeated[0]}, not all marked DUPLICATE")
        self.reactions = [self._reaction(r, ENERGY_IN_KELVIN[mechanism.energy_unit]) for r in mechanism.reactions]

    def _set_range(self, ends):
        """t_low and t_high, from the lower and the upper end of the chosen set of every declared species; T > 0 in any case."""
        self.t_low, self.t_high = max(Fraction(0), *(a for a, _ in ends.values())), min(b for _, b in ends.values())
        lowest, highest = [n for n, (a, _) in ends.items() if a == self.t_low], [n for n, (_, b) in ends.items() if b == self.t_high]
        self.range = (f"({float(self.t_low):.10g}, {float(self.t_high):.10g}) K of the declared species: the lower end is that of "
                      f"{some(lowest) or 'no species, but 0 K'}, the upper end is that of {some(highest)}")

    def _check_heat(self):
        """Raises ValueError unless the sum of c_k (cp_k - R) at the start is positive. Exact."""
        parts = {n: self.start[n] * (sum(a * self.t0**k for k, a in enumerate(self.nasa[n][:5])) - 1) for n in self.names}
        total, lowest = sum(parts.values()), min(parts, key=parts.get)
        if total <= 0:
            raise ValueError(f"the heat capacity of the gas at the start, sum of c_k (cp_k - R), is not positive: {float(total * R):.4g} J/(cm3 K) at "
                             f"{float(self.t0):.10g} K; the lowest part is that of {lowest}, {float(parts[lowest] * R):.4g}")

    def _reaction(self, r, kelvin):
        def rate(k):
            return k.a.value, k.n.value, k.e.value * kelvin

        def numbers(text):
            return [parse_rate_number(t).value for t in text.split()]

        out = dict(line=r.line, nu={n: v for n, v in r.nu.items()}, low=None, troe=None, reverse=None, forward=rate(r.forward),
                   left={n: v for n, v in r.left.items() if n != "M"}, right={n: v for n, v in r.right.items() if n != "M"})
        for side in ("left", "right"):
            if any(v.denominator != 1 or v < 1 for v in out[side].values()):
                raise ValueError(f"line {r.line}: coefficients that are not positive integers")
        if r.orders or r.left.get("M", 0) > 1:
            raise ValueError(f"line {r.line}: orders other than mass action")
        data = dict(zip(r.keywords, r.data))
        if len(data) != len(r.keywords) or set(data) - {"LOW", "TROE"} or r.falloff != ("LOW" in data) or "TROE" in data and not r.falloff:
            raise ValueError(f"line {r.line}: this rate form is not supported")
        if r.falloff and r.collider != "M":
            raise ValueError(f"line {r.line}: a falloff reaction with one named collider is not supported")
        if r.falloff and ("M" in r.left or "M" in r.right):
            raise ValueError(f"line {r.line}: a falloff reaction with a third body besides (+M) is not supported")
        if "LOW" in data:
            a, n, e = numbers(data["LOW"])
            out["low"] = (a, n, e * kelvin)
        if "TROE" in data:
            out["troe"] = numbers(data["TROE"])
            if len(out["troe"]) not in (3, 4) or not all(out["troe"][1:3]):
                raise ValueError(f"line {r.line}: TROE needs three or four parameters, T*** and T* nonzero")
            if out["troe"][3:] == [0]:
                raise ValueError(f"line {r.line}: TROE with T** = 0 can be read in two ways: the formula has a term exp(-T**/T) = 1, "
                                 "Cantera leaves it out. Write three parameters if there is no such term")
        out["third"] = ({n: r.efficiencies.get(n, Fraction(1)) for n in self.names}
                        if r.falloff or "M" in r.left else None)
        out["thermal"] = r.arrow != "=>" and not r.reverse
        if r.reverse:
            if r.falloff:
                raise ValueError(f"line {r.line}: REV on a falloff reaction is not supported")
            out["reverse"] = rate(r.reverse) if r.reverse.a.value else None
        if any(k is not None and k[0] <= 0 for k in (out["forward"], out["low"], out["reverse"])):
            raise ValueError(f"line {r.line}: a pre-exponential factor that is not positive")
        return out

    def at(self, convert):
        return Evaluator(self, convert)


class Evaluator:
    def __init__(self, reactor, convert):
        self.r = r = reactor
        self.q = q = convert
        self.nasa = {n: [q(a) for a in v] for n, v in r.nasa.items()}
        self.gas = q(R)
        self.rates = []
        for x in r.reactions:
            y = dict(x)
            for key in ("forward", "low", "reverse"):
                if x[key]:
                    y[key] = (log(q(x[key][0])), q(x[key][1]), q(x[key][2]))
            y["nu"] = {n: q(v) for n, v in x["nu"].items()}
            y["third"] = None if x["third"] is None else {n: q(v) for n, v in x["third"].items() if v}  # {}: [M] = 0
            y["kc"] = sum(x["nu"].values())
            self.rates.append(y)
        self.ln_c0 = log(q(STANDARD_PRESSURE / R / 10**6))  # standard concentration times T
        self.ln10 = log(q(Fraction(10)))
        u0 = [(n, self._u(n, q(r.t0))) for n in r.names]
        self.energy = sum((q(r.start[n]) * u for n, u in u0), q(Fraction(0)))
        self.amount = {n: q(v) for n, v in r.amount.items()}
        self.share = {b: {n: q(v) for n, v in s.items() if v} for b, s in r.share.items()}
        self.formation = {n: q(v) for n, v in r.formation.items()}
        self.inert = {n: q(r.start[n]) for n in r.inert}

    # NASA polynomials: u/R, cv/R, and h/RT - s/R
    def _u(self, n, t):
        a = self.nasa[n]
        q = self.q
        p = a[4] * q(Fraction(1, 5))
        for k in (3, 2, 1):
            p = p * t + a[k] * q(Fraction(1, k + 1))
        return (p * t + (a[0] - 1)) * t + a[5]

    def _cv(self, n, t):
        a = self.nasa[n]
        p = a[4]
        for k in (3, 2, 1):
            p = p * t + a[k]
        return p * t + (a[0] - 1)

    def _cv_slope(self, n, t):
        a = self.nasa[n]
        q = self.q
        return ((a[4] * q(Fraction(4)) * t + a[3] * q(Fraction(3))) * t + a[2] * q(Fraction(2))) * t + a[1]

    def _g(self, n, t, ln_t, i):
        """g/RT and its derivative, which is -h/(R T^2)."""
        a, q = self.nasa[n], self.q
        p = a[4] * q(Fraction(-1, 20))
        for k in (3, 2, 1):
            p = p * t + a[k] * q(Fraction(-1, k * (k + 1)))
        value = p * t + a[0] - a[0] * ln_t + a[5] * i - a[6]
        return value, -(self._u(n, t) + t) * i * i

    def amounts(self, x):
        """All concentrations from x, with derivatives {variable: value}."""
        r, t, zero = self.r, x[0], self.q(Fraction(0))
        free = dict(zip(r.free, x[1:]))
        u = {n: self._u(n, t) for n in r.names}
        cv = {n: self._cv(n, t) for n in r.names}
        part = {b: self.amount[b] - sum((s * free[n] for n, s in self.share[b].items() if n in free), zero) for b in r.base}
        given = {**free, **part, **self.inert}
        i = inverse(sum((self.formation[b] * u[b] for b in r.base), zero))
        s = (self.energy - sum((given[n] * u[n] for n in r.names), zero)) * i
        c = {n: given[n] + self.formation[n] * s if n in part else given[n] for n in r.names}
        # ds/dT = -(sum c_k cv_k)/sum N u; ds/dfree = -(u_free - sum_b share u_b)/sum N u
        heat = sum((c[n] * cv[n] for n in r.names), zero)
        slope = {"T": -(heat * i)}
        for n in r.free:
            slope[n] = -(u[n] - sum((self.share[b][n] * u[b] for b in r.base if n in self.share[b]), zero)) * i
        dc = {n: {n: self.q(Fraction(1))} for n in r.free}
        for b in r.base:
            dc[b] = {v: self.formation[b] * d - (self.share[b][v] if v in self.share[b] else zero) for v, d in slope.items()}
        return c, dc, u, cv, heat

    def _arrhenius(self, k, ln_t, i):
        """k(T), and its logarithmic derivative."""
        value = exp(k[0] + k[1] * ln_t - k[2] * i)
        return value, (k[1] + k[2] * i) * i

    def f(self, x, jacobian=False):
        """x' as a list, and with jacobian=True also the matrix d x_i'/d x_j."""
        r, q, zero = self.r, self.q, self.q(Fraction(0))
        t = x[0]
        c, dc, u, cv, heat = self.amounts(x)
        i, ln_t = inverse(t), log(t)
        omega = {n: zero for n in r.active}
        full = {n: {} for n in r.active}  # derivatives by T and all active concentrations
        g = {}
        if any(y["thermal"] for y in self.rates):
            g = {n: self._g(n, t, ln_t, i) for y in self.rates if y["thermal"] for n in y["nu"]}
        for y in self.rates:
            # rate constant, with derivatives by T and by M
            value, slope = self._arrhenius(y["forward"], ln_t, i)
            kf = D(value, {"T": value * slope})
            m = None
            if y["third"] is not None:
                m = D(sum((e * c[n] for n, e in y["third"].items()), zero), {"M": q(Fraction(1))})
            if y["low"]:
                kf = self._falloff(y, kf, m, t, ln_t, i)
            elif m is not None:
                kf = kf * m
            terms = [(kf, y["left"], False)]
            if y["thermal"]:
                ln_kc = zero
                d = zero
                for n, v in y["nu"].items():
                    ln_kc, d = ln_kc - v * g[n][0], d - v * g[n][1]
                if y["kc"]:
                    ln_kc = ln_kc + q(y["kc"]) * (self.ln_c0 - ln_t)
                    d = d - q(y["kc"]) * i
                e = exp(-ln_kc)
                terms.append((kf * D(e, {"T": -(e * d)}), y["right"], True))
            elif y["reverse"]:
                value, slope = self._arrhenius(y["reverse"], ln_t, i)
                kr = D(value, {"T": value * slope})
                terms.append((kr if m is None else kr * m, y["right"], True))
            for rate, side, backwards in terms:
                for n, order in side.items():
                    for _ in range(int(order)):
                        rate = rate * D(c[n], {n: q(Fraction(1))})
                if backwards:
                    rate = -rate
                for n, v in y["nu"].items():
                    omega[n] = omega[n] + v * rate.v
                if jacobian:
                    by_m = rate.d.pop("M", None)
                    if by_m is not None:
                        for n, e in y["third"].items():
                            if n in omega:
                                rate.d[n] = rate.d[n] + by_m * e if n in rate.d else by_m * e
                    for n, v in y["nu"].items():
                        row = full[n]
                        for k, s in rate.d.items():
                            row[k] = row[k] + v * s if k in row else v * s
        over = inverse(heat)
        dt = -(sum((u[n] * omega[n] for n in r.active), zero) * over)
        out = [dt, *(omega[n] for n in r.free)]
        if not jacobian:
            return out
        # chain rule to the variables of x
        reduced = {}
        for n, row in full.items():
            new = {v: zero for v in r.variables}
            if "T" in row:
                new["T"] = row["T"]
            for k, s in row.items():
                if k in dc:  # not T, and not an inert species that stands on both sides: its amount is constant
                    for v, e in dc[k].items():
                        new[v] = new[v] + s * e
            reduced[n] = new
        rows = []
        first = {}
        for v in r.variables:
            top = sum((u[n] * reduced[n][v] for n in r.active), zero)
            bottom = sum((cv[n] * dc[n][v] for n in r.active if v in dc[n]), zero)
            if v == "T":
                top = top + sum((cv[n] * omega[n] for n in r.active), zero)
                bottom = bottom + sum((c[n] * self._cv_slope(n, t) for n in r.names), zero)
            first[v] = -((top + dt * bottom) * over)
        rows.append([first[v] for v in r.variables])
        rows += [[reduced[n][v] for v in r.variables] for n in r.free]
        return out, rows

    def _falloff(self, y, high, m, t, ln_t, i):
        """k_inf Pr/(1 + Pr) F, F = 1 without TROE. log10 F = log10 Fcent / (1 + ((l + c)/(n - 0.14 (l + c)))^2)."""
        q = self.q
        value, slope = self._arrhenius(y["low"], ln_t, i)
        low = D(value, {"T": value * slope}) * m
        k = high * low * (high + low).inv()
        if not y["troe"]:
            return k
        a, t3, t1, *t2 = y["troe"]
        td = D(t, {"T": q(Fraction(1))})
        center = (td * q(-1 / t3)).exp() * q(1 - a) + (td * q(-1 / t1)).exp() * q(a)
        if t2:
            center = center + (td.inv() * q(-t2[0])).exp()
        by = inverse(self.ln10)
        lf = center.log() * by
        lp = (low * high.inv()).log() * by
        x = lp + lf * q(Fraction("-0.67")) + q(Fraction("-0.4"))
        n = lf * q(Fraction("-1.27")) + q(Fraction("0.75"))
        w = x * (n - x * q(Fraction("0.14"))).inv()
        return k * (lf * (w * w + q(Fraction(1))).inv() * self.ln10).exp()
