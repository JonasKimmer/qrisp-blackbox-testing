"""Kleine Mutationsanalyse: Welche Testfaelle erkennen gezielt eingebaute Fehler?

Jede Mutante ersetzt eine Qrisp-Funktion (nur zur Laufzeit, Qrisp selbst bleibt
unveraendert) und fuehrt dann test_anforderungen.py aus.

Aufruf:  ~/qrisp-env/bin/python mutation_analysis.py
"""

import json
import subprocess
import sys
from pathlib import Path

HIER = Path(__file__).parent

MUTANTEN = {
    "M1_s_swap": "S und S-Dagger vertauscht",
    "M2_svt_scale": "Polynom p wird zu 2p",
    "M3_svt_sign": "Polynom p wird zu -p",
    "M4_svt_parity_ignored": "parity wird ignoriert (immer odd)",
    "M5_rsa_identity": "rsa_encrypt/rsa_decrypt geben Eingabe unveraendert zurueck",
    "M6_s_as_z": "S wird als Z-Gatter ausgefuehrt",
    "M7_sdg_noop": "S-Dagger tut nichts (Identitaet)",
    "M8_svt_kind_ignored": "kind wird ignoriert (immer Monombasis)",
    "M9_rsa_wrong_exponent": "rsa_encrypt nutzt Exponent e+2",
    "M10_svt_truncate": "hoechster Polynomkoeffizient wird verworfen",
    "M11_s_no_validation": "S ignoriert ungueltige Eingaben stillschweigend",
    "M12_parity_no_validation": "ungueltige parity wird als odd behandelt",
}


class MutantPlugin:
    def __init__(self, name):
        self.name = name
        self.ergebnisse = {}

    def pytest_collection_modifyitems(self, session, config, items):
        import numpy as np
        from qrisp.block_encodings import BlockEncoding

        mod = items[0].module
        orig_svt = BlockEncoding.svt
        n = self.name
        if n == "M1_s_swap":
            orig_s, orig_sdg = mod.s, mod.s_dg
            mod.s, mod.s_dg = orig_sdg, orig_s
        elif n == "M2_svt_scale":
            BlockEncoding.svt = lambda self, p, *a, **k: orig_svt(self, 2 * np.asarray(p, float), *a, **k)
        elif n == "M3_svt_sign":
            BlockEncoding.svt = lambda self, p, *a, **k: orig_svt(self, -1 * np.asarray(p, float), *a, **k)
        elif n == "M4_svt_parity_ignored":
            def svt(self, p, kind="Polynomial", parity="odd"):
                if parity not in ("odd", "even"):
                    return orig_svt(self, p, kind=kind, parity=parity)  # Validierung bleibt
                return orig_svt(self, p, kind=kind, parity="odd")
            BlockEncoding.svt = svt
        elif n == "M5_rsa_identity":
            mod.rsa_encrypt = lambda e, N, m: m
            mod.rsa_decrypt = lambda e, N, c, backend=None: c
        elif n == "M6_s_as_z":
            from qrisp import z
            mod.s = z
        elif n == "M7_sdg_noop":
            mod.s_dg = lambda q: None
        elif n == "M8_svt_kind_ignored":
            def svt(self, p, kind="Polynomial", parity="odd"):
                if kind not in ("Polynomial", "Chebyshev"):
                    return orig_svt(self, p, kind=kind, parity=parity)
                return orig_svt(self, p, kind="Polynomial", parity=parity)
            BlockEncoding.svt = svt
        elif n == "M9_rsa_wrong_exponent":
            mod.rsa_encrypt = lambda e, N, m: pow(m, e + 2, N)
        elif n == "M10_svt_truncate":
            def svt(self, p, *a, **k):
                p = np.asarray(p, float)
                return orig_svt(self, p[:-1] if p.size > 1 else p, *a, **k)
            BlockEncoding.svt = svt
        elif n == "M11_s_no_validation":
            orig_s = mod.s
            from qrisp import QuantumVariable
            from qrisp.circuit import Qubit

            def s_lax(q):
                if isinstance(q, (Qubit, QuantumVariable, list)):
                    return orig_s(q)
                return None  # Fehler wird verschluckt
            mod.s = s_lax
        elif n == "M12_parity_no_validation":
            def svt(self, p, kind="Polynomial", parity="odd"):
                return orig_svt(self, p, kind=kind, parity=parity if parity in ("odd", "even") else "odd")
            BlockEncoding.svt = svt

    def _log(self, zeile):
        # pytest faengt stdout ab, daher direkt in eine Protokolldatei schreiben
        with open(HIER / f".mut_{self.name}.log", "a") as f:
            f.write(zeile + "\n")

    def pytest_runtest_logstart(self, nodeid, location):
        self._log("@@START@@" + nodeid.split("::", 1)[1])

    def pytest_runtest_logreport(self, report):
        if report.when == "call" or (report.when == "setup" and report.outcome != "passed"):
            self._log(f"@@T@@{report.nodeid.split('::', 1)[1]}@@{report.outcome}")


def einzel_lauf(name):
    import pytest

    plugin = MutantPlugin(name)
    pytest.main(
        ["-q", "-p", "no:cacheprovider", "--timeout=60", str(HIER / "test_anforderungen.py")],
        plugins=[plugin],
    )


def auswerten(out: str) -> dict:
    """Liest die Testergebnisse; ein gestarteter, nie beendeter Test gilt als 'timeout'."""
    ergebnisse, letzter_start = {}, None
    for l in out.splitlines():
        if l.startswith("@@START@@"):
            letzter_start = l[len("@@START@@"):]
        elif l.startswith("@@T@@"):
            t, o = l[len("@@T@@"):].rsplit("@@", 1)
            ergebnisse[t] = o
    if letzter_start and letzter_start not in ergebnisse:
        ergebnisse[letzter_start] = "timeout"
    return ergebnisse


def main():
    gesamt = {}
    for name, beschreibung in MUTANTEN.items():
        log = HIER / f".mut_{name}.log"
        log.unlink(missing_ok=True)
        try:
            subprocess.run([sys.executable, __file__, name], capture_output=True, cwd=HIER, timeout=900)
        except subprocess.TimeoutExpired:
            pass
        ergebnisse = auswerten(log.read_text() if log.exists() else "")
        log.unlink(missing_ok=True)
        getoetet = sorted(f"{t} [{o}]" for t, o in ergebnisse.items() if o != "passed")
        gesamt[name] = {"beschreibung": beschreibung, "erkannt_von": getoetet, "alle": ergebnisse}
        print(f"\n{name} ({beschreibung}): {'ERKANNT' if getoetet else 'NICHT ERKANNT'}")
        for t in getoetet:
            print("   -", t)
    (HIER / "results" / "mutation_ergebnisse.json").write_text(json.dumps(gesamt, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    if len(sys.argv) > 1:
        einzel_lauf(sys.argv[1])
    else:
        main()
