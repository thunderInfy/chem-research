# chem-research

Computational chemistry research: methods, software, numerical analysis and papers.
Work in progress; nothing here is peer reviewed.

## chemcert

`chemcert` reads a CHEMKIN NASA-7 thermo file and decides, for each species, the claims below. Each verdict comes with
a certificate that a separate program re-checks against the input file.

| Claim | Question |
|---|---|
| `compatible with continuity` | Do any coefficients that round to the printed digits make cp, h and s all continuous at Tmid? |
| `g/RT-jump` | How large is the jump of g/RT at Tmid with the printed coefficients? (an interval that contains it) |
| `cp/R>0` | Is cp/R positive on the whole stated temperature range? |
| `cp/R>=5/2 as printed` | Gas species only: is cp/R at least 5/2 on the whole range? |
| `compatible with cp/R>=5/2` | The same, but do any coefficients that round to the printed digits satisfy it? |
| `ln-Kc-jumps` | With a reaction file: the jump of ln Kc at Tmid for each reversible reaction without its own `REV` rate. |

### What a verdict means

- `VERIFIED`: the claim holds under the printed assumptions, and the checker accepted the certificate.
- `REFUTED`: the claim is false under the same assumptions, and the checker accepted the certificate.
- `UNKNOWN`: neither was proved. A reason is given.

The two `compatible with ...` claims are about the rounding intervals, not the printed numbers. `VERIFIED` there means
that some coefficients that round to the printed digits have the property; the printed polynomial itself may not.
The two do not combine: for a species compatible with continuity and compatible with cp/R >= 5/2, we have not shown that
one set of coefficients does both.

No tolerance decides a verdict. `REFUTED` for `compatible with continuity` means that the file is inconsistent with
its own digits. It does not mean that the jump is large enough to matter: for that, give your own limit with
`--threshold`, which is compared with the g/RT and ln Kc jumps. There is no default limit.

### Assumptions

Each certificate lists its own. The main ones:

- Tmid and the range limits are exact as printed.
- Coefficients were rounded to nearest (`--rounding truncate` assumes truncation instead).
- A zero printed with an exponent (`0.00000000E+00`) is exactly zero. Refutations of the two `compatible with ...`
  claims are repeated with such zeros treated as rounded ("wide zeros"). The table marks a verdict "flips with wide
  zeros" when the search then finds no refutation. **The checker does not verify that none exists.** If the certificate
  does contain a wide-zeros refutation, the checker verifies it.
- Cantera YAML files can be read, but they drop trailing zeros, so the number of printed digits is unreliable. The
  certificates say so. Use the original CHEMKIN file for the continuity claim.

### What you have to trust

- `src/chemcert/check.py`, the checker. It does not import the search code, scipy or Cantera.
- `src/chemcert/reader.py`, the file reader (and `yaml_reader.py` for YAML). **The checker uses the same reader as the
  search, so a misread file would go unnoticed by both.** We compared its values with Cantera's own conversion of
  GRI-Mech 3.0 and found no difference.
- Python's integers and fractions, and python-flint's ball arithmetic (used only for ln Tmid).

`search.py`, which finds the certificates, does not need to be trusted.

### How to run

You need [uv](https://docs.astral.sh/uv/).

```sh
# download the input files into cache/ and check their sha256
uv run python -I tools/fetch.py
# print the table for GRI-Mech 3.0 and write the certificates
uv run python -m chemcert cache/thermo30.dat --reactions cache/grimech30.dat --out out/gri30.json
# check the certificates
uv run python -m chemcert.check out/gri30.json cache/thermo30.dat --reactions cache/grimech30.dat
```

Results: [notes/gri30-thermo.md](notes/gri30-thermo.md).

`python3 -I tools/check.py` is the merge check, run locally and on CI. It runs the tests with the locked dependencies.
CI runs `tools/fetch.py` first. Tests whose downloaded file is missing are skipped and listed with the reason, so a
download failure does not fail the build. A file with the wrong sha256 is never used: it is set aside as
`NAME.unverified`.
