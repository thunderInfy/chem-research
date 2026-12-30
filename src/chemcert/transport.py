"""Reader for CHEMKIN transport files, and atomic weights. Part of the trusted base of chemcert.collision_check.

Format: R. J. Kee et al., "A Fortran computer code package for the evaluation of gas-phase multicomponent transport
properties", Sandia report SAND86-8246 (1986). One line per species: name, shape (0 atom, 1 linear, 2 nonlinear),
eps/kB in K, sigma in Angstrom, dipole moment, polarizability, rotational relaxation number. Only eps/kB and sigma are
used, but all six numbers must be there. Text after them is ignored, as is everything after "!". In a file that also
holds other sections, the entries follow a line TRANSPORT or TRANSPORT ALL."""
from dataclasses import dataclass
from fractions import Fraction

from chemcert.reader import Number, ReadError, _lines, _listed, _number, _outside

# Standard atomic weights in g/mol, conventional or abridged values: T. Prohaska et al., "Standard atomic weights of the
# elements 2021 (IUPAC Technical Report)", Pure Appl. Chem. 94 (2022) 573-600, doi 10.1515/pac-2019-0603.
ATOMIC_WEIGHTS = {symbol: Fraction(value) for symbol, value in {
    "H": "1.008", "HE": "4.0026", "C": "12.011", "N": "14.007", "O": "15.999", "F": "18.998", "NE": "20.180",
    "SI": "28.085", "P": "30.974", "S": "32.06", "CL": "35.45", "AR": "39.95", "BR": "79.904", "KR": "83.798",
    "I": "126.90"}.items()}


DIFFER = "several transport entries that differ"
UNREADABLE = "a transport line of this name cannot be read"


@dataclass(frozen=True)
class LennardJones:
    line: int
    eps: Number  # eps/kB in K
    sigma: Number  # in Angstrom


class Transport:
    """Names are matched exactly, or else ignoring case if only one name fits. A species for which several names fit, or with
    several entries of different value, has no data that count: see entries_of. What holds for every entry can still be said: see
    all_of. Entries of one name with equal values can differ in the digits printed. Nothing says which of them counts, so what is
    claimed within the digits must hold for each. skipped: the first words of the lines that could not be read. A species with
    such a line, in any case, has no data that count, not even for all_of: the line could be one more entry."""

    def __init__(self, entries, remarks=(), skipped=()):
        self.entries, self.remarks = entries, tuple(remarks)  # name -> list of LennardJones
        self._skipped = {name.upper() for name in skipped}
        self._folded = {}
        for name in entries:
            self._folded.setdefault(name.upper(), []).append(name)

    def _names(self, name):
        """The names of entries that fit this one."""
        return [name] if name in self.entries else self._folded.get(name.upper(), [])

    def entries_of(self, name):
        """([LennardJones, ...], None), all with the same values, or ([], reason)."""
        if name.upper() in self._skipped:
            return [], UNREADABLE
        names = self._names(name)
        if not names:
            return [], "no transport data"
        if len(names) > 1:
            return [], "several names fit"
        found = self.entries[names[0]]
        if len({(e.eps.value, e.sigma.value) for e in found}) > 1:
            return [], DIFFER
        if found[0].eps.value <= 0 or found[0].sigma.value <= 0:
            return [], "eps or sigma is not positive"
        return found, None

    def all_of(self, name):
        """([LennardJones, ...], None), every entry of the species, whose values may differ, or ([], reason). If they differ, each must
        be positive."""
        found, reason = self.entries_of(name)
        if reason != DIFFER:
            return found, reason
        found = self.entries[self._names(name)[0]]
        if any(e.eps.value <= 0 or e.sigma.value <= 0 for e in found):
            return [], DIFFER
        return found, None

    def find(self, name):
        """(LennardJones, None) or (None, reason). For the values: other entries with the same can have other digits."""
        found, reason = self.entries_of(name)
        return (found[0], None) if found else (None, reason)

    def ignoring_case(self, species):
        """{name: name of its entries} of the species that are matched only if case is ignored."""
        fits = {name: self._names(name) for name in species if name not in self.entries and name.upper() not in self._skipped}
        return {name: names[0] for name, names in fits.items() if len(names) == 1}


def transport_of(source):
    """Read a transport file, a Source."""
    with source.named():
        return read_transport(source.columns)


def read_transport(text):
    """Reads up to END. A line that is not an entry is skipped and listed: some files hold notes between the entries. A
    species with a skipped line has no data that count, whatever its other lines say, so nothing is claimed about it."""
    entries, skipped, lines = {}, {}, list(_lines(text))  # skipped: {line: first word}
    starts = [i for i, (_, content) in enumerate(lines)
              if content.upper().split() in (["TRANSPORT"], ["TRANSPORT", "ALL"])]
    if len(starts) > 1:
        raise ReadError(lines[starts[1]][0], None, "TRANSPORT", "a second TRANSPORT section")
    first = starts[0] + 1 if starts else 0
    after_end = []
    for position, (line, content) in enumerate(lines[first:], first):
        name, *data = content.split()
        if name.upper() == "END":
            after_end = lines[position + 1:]
            break
        try:
            shape, eps, sigma = [_number(x, line, name, "transport") for x in data[:6]][:3]
            valid = len(data) >= 6 and shape.value in (0, 1, 2)
        except ValueError:  # fewer than three numbers, or not a number
            valid = False
        if valid:
            entries.setdefault(name, []).append(LennardJones(line, eps, sigma))
        else:
            skipped[line] = name
    remarks = [f"{len(skipped)} lines are not transport entries and were skipped: "
               f"{_listed([str(k) for k in skipped])}"] if skipped else []
    repeated = [n for n, found in entries.items() if len(found) > 1]
    differ = [n for n in repeated if len({(e.eps.value, e.sigma.value) for e in entries[n]}) > 1]
    if repeated:
        remarks.append(f"{len(repeated)} species with several transport entries: {_listed(repeated)}; "
                       f"with different eps or sigma: {_listed(differ) or 'none'}")
    if not starts:  # with a TRANSPORT line, the rest of the file is other sections
        remarks += _outside(after_end, "after the END of the transport entries")
    return Transport(entries, remarks, skipped.values())
