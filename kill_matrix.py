"""Erzeugt aus mutation_ergebnisse.json die Kill-Matrix (LaTeX) und eine Auswertung je Testverfahren.

Aufruf:  ~/qrisp-env/bin/python kill_matrix.py
Ausgabe: results/kill_matrix.tex  +  Zusammenfassung auf der Konsole
"""

import json
from pathlib import Path

HIER = Path(__file__).parent
daten = json.loads((HIER / "results" / "mutation_ergebnisse.json").read_text())

REQS = ["CG0007", "CG0008", "CG0009", "CG0010", "CG0011"]
TECH = {"positiv": "P", "negativ": "N", "grenzwert": "B", "aequivalenz": "E"}
mutanten = list(daten)  # Reihenfolge M1..M12
kuerzel = [m.split("_")[0] for m in mutanten]


def testfall(nodeid):
    klasse, name = nodeid.split("::")
    req = klasse.replace("Test", "")
    tech = next(v for k, v in TECH.items() if f"test_{k}" in name)
    return req, tech


# getoetet[(req, tech)] = Menge der Mutanten, die dieser Testfall erkennt
getoetet = {(r, t): set() for r in REQS for t in TECH.values()}
for m, info in daten.items():
    for nodeid, outcome in info["alle"].items():
        if outcome != "passed":
            getoetet[testfall(nodeid.split("[")[0])].add(m)

zeilen = []
for r in REQS:
    for i, t in enumerate(TECH.values()):
        zellen = ["\\cmark" if m in getoetet[(r, t)] else "" for m in mutanten]
        req_label = f"\\multirow{{4}}{{*}}{{CG-{r[2:]}}}" if i == 0 else ""
        zeilen.append(f"{req_label} & {t} & " + " & ".join(zellen) + f" & {len(getoetet[(r, t)])} \\\\")
    zeilen.append("\\midrule")
zeilen.pop()

erkannt = [m for m in mutanten if any(m in s for s in getoetet.values())]
summe = ["\\cmark" if m in erkannt else "--" for m in mutanten]

tex = [
    "\\begin{tabular}{@{}ll" + "c" * len(mutanten) + "c@{}}",
    "\\toprule",
    "Req. & T & " + " & ".join(k.replace("M", "M") for k in kuerzel) + " & $\\Sigma$ \\\\",
    "\\midrule",
    *zeilen,
    "\\midrule",
    "\\multicolumn{2}{@{}l}{killed} & " + " & ".join(summe) + f" & {len(erkannt)}/{len(mutanten)} \\\\",
    "\\bottomrule",
    "\\end{tabular}",
]
(HIER / "results" / "kill_matrix.tex").write_text("\n".join(tex) + "\n")

print(f"Mutanten erkannt: {len(erkannt)}/{len(mutanten)}")
print("Nicht erkannt:", [m for m in mutanten if m not in erkannt])
print("\nJe Testverfahren (Vereinigung ueber alle Anforderungen):")
for t in TECH.values():
    menge = set().union(*(getoetet[(r, t)] for r in REQS))
    andere = set().union(*(getoetet[(r, u)] for r in REQS for u in TECH.values() if u != t))
    print(f"  {t}: {len(menge):2d} Mutanten {sorted(menge)}  | nur von {t}: {sorted(menge - andere)}")
print("\nTestfaelle ohne einzige Erkennung:", [f"{r}-{t}" for (r, t), s in getoetet.items() if not s])
print("Kills je Testfall gesamt:", sum(len(s) for s in getoetet.values()))
