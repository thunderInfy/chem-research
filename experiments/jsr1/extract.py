"""Write measured.csv from the authors' spreadsheet (cache/song2019-sm2.xlsx, see data/inputs.toml), sheet 'Neat CH4'.

    python3 -I experiments/jsr1/extract.py

Every value is copied as stored, with its cell. Prints the carbon in the measured species of each row."""
import re
import zipfile
from pathlib import Path
from xml.etree import ElementTree

HERE = Path(__file__).resolve().parent
SHEET = HERE.parents[1] / "cache" / "song2019-sm2.xlsx"
TAG = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
COLUMNS = dict(CH4="BCD", CO="EFG", CO2="HIJ", C2H4="KLM", C2H6="NOP", H2O="QRS", CH2O="TUV")   # phi = 0.5, 1, 2 in each
CARBON = dict(CH4=1, CO=1, CO2=1, C2H4=2, C2H6=2, CH2O=1)
HEAD = """# Mole fractions in a jet-stirred reactor: 1 % CH4 and 4, 2 or 1 % O2 (phi 0.5, 1, 2) in Ar, 800 Torr, 1.5 s.
# Source: Song et al., Proc. Combust. Inst. 37 (2019) 667-675, doi 10.1016/j.proci.2018.06.115, supplement SM2, sheet "Neat CH4",
# https://ars.els-cdn.com/content/image/1-s2.0-S1540748918302980-mmc2.xlsx, CC BY 4.0, accessed 2026-12-29. cell = cell of that sheet.
# error = relative uncertainty stated in the article (p. 668) and SM1 (pp. 5-6): 5 % for the GC, "10-15 %" for H2O and CH2O; larger one here.
phi,T_K,species,x,error,cell
"""


def cells():
    with zipfile.ZipFile(SHEET) as z:
        strings = ["".join(t.text or "" for t in s.iter(TAG + "t")) for s in ElementTree.fromstring(z.read("xl/sharedStrings.xml"))]
        for c in ElementTree.fromstring(z.read("xl/worksheets/sheet1.xml")).iter(TAG + "c"):
            if (v := c.find(TAG + "v")) is not None:
                yield c.get("r"), strings[int(v.text)] if c.get("t") == "s" else v.text


def main():
    sheet = dict(cells())
    assert sheet["A1"].strip() == "Combustion of neat CH4"
    for species, columns in COLUMNS.items():
        assert sheet[f"{columns[0]}10"].strip() == species and [sheet[f"{c}13"] for c in columns] == ["Phi=0.5", "Phi=1", "Phi=2"]
    lines = []
    for k, phi in enumerate(("0.5", "1", "2")):
        for row in range(14, 37):
            found = {s: sheet[f"{c[k]}{row}"] for s, c in COLUMNS.items() if f"{c[k]}{row}" in sheet}
            for s, x in found.items():
                assert re.fullmatch(r"[\d.E-]+", x)
                lines.append(f"{phi},{sheet[f'A{row}']},{s},{float(x):.7g},{0.15 if s in ('H2O', 'CH2O') else 0.05},{COLUMNS[s][k]}{row}\n")
            if "CH4" in found:
                print(phi, sheet[f"A{row}"], "carbon %.3f %%" % (100 * sum(n * float(found.get(s, 0)) for s, n in CARBON.items())))
    (HERE / "measured.csv").write_text(HEAD + "".join(lines))


if __name__ == "__main__":
    main()
