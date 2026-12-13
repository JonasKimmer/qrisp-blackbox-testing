"""Zwei Zusatzexperimente zu RQ2 (Orakelstaerke), ergaenzend zur Mutationsanalyse.

E1  Kohaerente Kombination: Wird die Mutation M3 (svt(-p) statt svt(p)) sichtbar,
    wenn das Block-Encoding als Summand einer LCU verwendet wird?
    Verglichen wird svt(p) + svt(q) mit der klassischen Referenz p(A) + q(A).
    Zum Vergleich auch M2 (svt(2p)).

E2  Nicht-normaler Operator: Fuer A = 3I + C (normal) liefern V p(S) V^+ und
    U p(S) U^+ dieselben Betraege. Fuer einen nicht-normalen Operator
    A2 = 2C + X_0 sollte der Even-Test die Orientierung unterscheiden.

Ausfuehren:  ~/qrisp-env/bin/python experimente_rq2.py
"""

import json

import numpy as np
from qrisp import QuantumFloat, prepare, terminal_sampling, x
from qrisp.block_encodings import BlockEncoding

TOL = 1e-4
B = np.array([1.0, 0.0, 0.0, 0.0])

# --- Operatoren ------------------------------------------------------------
C = np.eye(4, k=1)
C[3, 0] = 1  # qv -= 1  :  |k> -> |k-1 mod 4>
X0 = np.zeros((4, 4))
for k in range(4):
    X0[k ^ 1, k] = 1  # x(qv[0]) : |k> -> |k xor 1>

A1 = 3 * np.eye(4) + C  # Operator aus den Testfaellen (normal)
A2 = 2 * C + X0  # nicht-normal


def be_A1():
    def U0(qv):
        pass

    def U1(qv):
        qv -= 1

    return BlockEncoding.from_lcu(np.array([3, 1]), [U0, U1])


def be_A2():
    def U0(qv):
        qv -= 1

    def U1(qv):
        x(qv[0])

    return BlockEncoding.from_lcu(np.array([2, 1]), [U0, U1])


def quanten(be):
    def operand_prep():
        qv = QuantumFloat(2)
        prepare(qv, B)
        return qv

    @terminal_sampling
    def main():
        return be.apply_rus(operand_prep)()

    res = main()
    return np.sqrt([res.get(i, 0) for i in range(4)])


def norm_betrag(v):
    return np.abs(v) / np.linalg.norm(v)


def svd_teile(A):
    U, S, Vh = np.linalg.svd(A)
    return U, S, Vh.conj().T


def ref_odd(A, koeff):
    U, S, V = svd_teile(A)
    return U @ np.diag(np.polynomial.polynomial.polyval(S, koeff)) @ V.conj().T @ B


def ref_even(A, koeff, links="V"):
    U, S, V = svd_teile(A)
    L = V if links == "V" else U
    return L @ np.diag(np.polynomial.polynomial.polyval(S, koeff)) @ L.conj().T @ B


erg = {}

# --- E1 --------------------------------------------------------------------
print("E1: kohaerente Kombination svt(p) + svt(q) auf A1")
faelle = [("x", [0, 1], "x^3", [0, 0, 0, 1]), ("x+x^3", [0, 1, 0, 1], "x", [0, 1])]
e1 = []
for pn, pk, qn, qk in faelle:
    pk, qk = np.array(pk, float), np.array(qk, float)
    ref = norm_betrag(ref_odd(A1, pk) + ref_odd(A1, qk))
    zeile = {"p": pn, "q": qn, "ref": ref.round(4).tolist()}
    for name, faktor in [("original", 1), ("M3 (-p)", -1), ("M2 (2p)", 2)]:
        be = be_A1().svt(faktor * pk) + be_A1().svt(qk)
        out = quanten(be)
        d = float(np.max(np.abs(out - ref)))
        zeile[name] = {"betraege": out.round(4).tolist(), "max_abw": d, "erkannt": d > TOL}
        print(f"  p={pn:6s} q={qn:4s} {name:9s} {out.round(4)}  max|d|={d:.2e}  erkannt={d > TOL}")
    print(f"  Referenz p+q               {ref.round(4)}")
    e1.append(zeile)
erg["E1"] = e1

# --- E2 --------------------------------------------------------------------
print("\nE2: Orientierung des geraden Anteils, p = 1 + x^2")
pe = np.array([1, 0, 1], float)
e2 = []
for name, A, be_f in [("A1 = 3I + C (normal)", A1, be_A1), ("A2 = 2C + X0 (nicht-normal)", A2, be_A2)]:
    normal = bool(np.allclose(A @ A.T, A.T @ A))
    U, S, V = svd_teile(A)
    rV = norm_betrag(ref_even(A, pe, "V"))
    rU = norm_betrag(ref_even(A, pe, "U"))
    out = quanten(be_f().svt(pe, parity="even"))
    dV, dU = float(np.max(np.abs(out - rV))), float(np.max(np.abs(out - rU)))
    unterscheidbar = float(np.max(np.abs(rV - rU)))
    print(f"  {name}: normal={normal}, Singulaerwerte={S.round(4)}, alpha={be_f().alpha}")
    print(f"    Ref V p V^+ {rV.round(4)}   Ref U p U^+ {rU.round(4)}   max|V-U|={unterscheidbar:.2e}")
    print(f"    Qrisp       {out.round(4)}   Abw. zu V: {dV:.2e}   Abw. zu U: {dU:.2e}")
    e2.append({"operator": name, "normal": normal, "singulaerwerte": S.round(4).tolist(),
               "ref_V": rV.round(4).tolist(), "ref_U": rU.round(4).tolist(),
               "qrisp": out.round(4).tolist(), "abw_V": dV, "abw_U": dU,
               "max_V_minus_U": unterscheidbar})
erg["E2"] = e2

with open("results/experimente_rq2.json", "w") as f:
    json.dump(erg, f, indent=2)
print("\nErgebnisse in results/experimente_rq2.json")
