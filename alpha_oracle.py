"""Experiment zu Leitlinie G4: Erkennt eine zusaetzliche Pruefung des Normierungsfaktors alpha
die Mutanten M2 (2p) und M3 (-p), die das Amplituden-Orakel O1 nicht sieht?

Fuer jedes Polynom aus den QSVT-Testfaellen wird alpha des korrekten Block-Encodings als
Referenz (Regressionsorakel) gespeichert und mit alpha unter der Mutante verglichen.
Aufruf: ~/qrisp-env/bin/python alpha_oracle.py
"""

import numpy as np

import test_anforderungen as T

FAELLE = [  # (Testfall, Koeffizienten, kind, parity)
    ("CG-0007 P", [0, 1, 0, 1], "Polynomial", "odd"),
    ("CG-0007 B", [0, 1], "Polynomial", "odd"),
    ("CG-0007 E (mono)", [0, 0, 0, 1], "Polynomial", "odd"),
    ("CG-0007 E (cheb)", [0, 0.75, 0, 0.25], "Chebyshev", "odd"),
    ("CG-0008 P", [1, 0, 1], "Polynomial", "even"),
    ("CG-0008 B", [1], "Polynomial", "even"),
    ("CG-0008 E (full)", [0, 1, 1, 1], "Polynomial", "odd"),
    ("CG-0008 E (odd)", [0, 1, 0, 1], "Polynomial", "odd"),
]


def alpha(p, kind, parity):
    return T.be_von_A().svt(np.array(p, float), kind=kind, parity=parity).alpha


print(f"{'Testfall':18s} {'alpha(p)':>10s} {'alpha(2p)':>10s} {'alpha(-p)':>10s}  M2   M3")
m2 = m3 = 0
for name, p, kind, par in FAELLE:
    a = alpha(p, kind, par)
    a2 = alpha(2 * np.array(p, float), kind, par)
    a3 = alpha(-1 * np.array(p, float), kind, par)
    k2, k3 = not np.isclose(a, a2), not np.isclose(a, a3)
    m2 += k2
    m3 += k3
    print(f"{name:18s} {a:10.4f} {a2:10.4f} {a3:10.4f}  {'kill' if k2 else '-':4s} {'kill' if k3 else '-'}")
print(f"\nM2 erkannt in {m2}/{len(FAELLE)} Faellen, M3 erkannt in {m3}/{len(FAELLE)} Faellen")

# Pruefung der Beziehung alpha = |p(alpha_A)| / 0.99 (alpha_A = 4) an zwei weiteren Polynomen
print("\nBeziehung alpha = |p(4)|/0.99:")
for name, p in [("x - x^3", [0, 1, 0, -1]), ("3x - x^3/8", [0, 3, 0, -1 / 8])]:
    a = alpha(p, "Polynomial", "odd")
    erwartet = abs(np.polynomial.polynomial.polyval(4, p)) / 0.99
    print(f"  {name:12s} alpha = {a:8.4f}   |p(4)|/0.99 = {erwartet:8.4f}   gleich: {np.isclose(a, erwartet)}")
