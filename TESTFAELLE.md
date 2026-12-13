# Testfälle CG-0007 bis CG-0011

System under Test: **Qrisp 0.9.10** (Python 3.12) · Testcode: `test_anforderungen.py` · Ergebnis: **20/20 bestanden**

Gemeinsamer Testaufbau für CG-0007/0008: Operator A = 3·I + Shift (4×4, nicht hermitesch), als Block-Encoding per `BlockEncoding.from_lcu([3,1], [I, Shift])`, Startzustand |b⟩ = (1,0,0,0). Referenz wird klassisch über die SVD A = U Σ V† berechnet.

| ID | Anf. | Art | Eingabe | Erwartetes Ergebnis | Status |
|---|---|---|---|---|---|
| TC-0007-P | CG-0007 | Positiv | `svt([0,1,0,1])` (p = x + x³) | Rückgabe ist `BlockEncoding`; Ergebnis = U p(Σ) V† \|b⟩ | ✅ |
| TC-0007-N | CG-0007 | Negativ | `svt([])` (leere Koeffizienten) | Exception (`IndexError`) | ✅ |
| TC-0007-G | CG-0007 | Grenzwert | `svt([0,1])` (Grad 1, p = x) | Ergebnis ∝ A\|b⟩ | ✅ |
| TC-0007-Ä | CG-0007 | Äquivalenz | x³ als Monom `[0,0,0,1]` vs. Chebyshev `[0,¾,0,¼]` | Beide Darstellungen liefern dasselbe Ergebnis | ✅ |
| TC-0008-P | CG-0008 | Positiv | `svt([1,0,1], parity="even")` | Ergebnis = V p(Σ) V† \|b⟩ | ✅ |
| TC-0008-N | CG-0008 | Negativ | `parity="mixed"` | `ValueError` („Parity must be either 'even' or 'odd'“) | ✅ |
| TC-0008-G | CG-0008 | Grenzwert | `svt([1], parity="even")` (Grad 0) | Identität: \|b⟩ bleibt \|b⟩ | ✅ |
| TC-0008-Ä | CG-0008 | Äquivalenz | `parity="odd"` mit x+x²+x³ vs. x+x³ | Gleiches Ergebnis, gerader Anteil wird ignoriert | ✅ |
| TC-0009-P | CG-0009 | Positiv | e=7, N=33, m=8 | verschlüsselt 2, entschlüsselt 8 | ✅ |
| TC-0009-N | CG-0009 | Negativ | `rsa_encrypt_string(7, 65, "Ä")` | `UnicodeEncodeError` | ✅ |
| TC-0009-G | CG-0009 | Grenzwert | e=7, N=33, m ∈ {0, 1, 32 (=N−1)} | Rundreise ergibt jeweils m | ✅ |
| TC-0009-Ä | CG-0009 | Äquivalenz | ASCII-Text „Eintracht“, e=7, N=65 | Bitstring ≠ Klartext; Entschlüsselung = „Eintracht“ | ✅ |
| TC-0010-P | CG-0010 | Positiv | S auf \|+⟩ | (\|0⟩ + i\|1⟩)/√2 | ✅ |
| TC-0010-N | CG-0010 | Negativ | `s(5)`, `s("q0")`, `s(None)` | Exception („Couldn't find QuantumSession“) | ✅ |
| TC-0010-G | CG-0010 | Grenzwert | S auf Basiszustände \|0⟩, \|1⟩ | \|0⟩ → \|0⟩, \|1⟩ → i\|1⟩ | ✅ |
| TC-0010-Ä | CG-0010 | Äquivalenz | S vs. T·T vs. P(π/2) auf \|+⟩ | Identische Zustände | ✅ |
| TC-0011-P | CG-0011 | Positiv | S† auf \|+⟩ | (\|0⟩ − i\|1⟩)/√2 | ✅ |
| TC-0011-N | CG-0011 | Negativ | `s_dg(5)`, `s_dg("q0")`, `s_dg(None)` | Exception („Couldn't find QuantumSession“) | ✅ |
| TC-0011-G | CG-0011 | Grenzwert | S† auf Basiszustände \|0⟩, \|1⟩ | \|0⟩ → \|0⟩, \|1⟩ → −i\|1⟩ | ✅ |
| TC-0011-Ä | CG-0011 | Äquivalenz | S† vs. S·S·S vs. P(−π/2); S·S† | Identische Zustände; S·S† = I | ✅ |

## Beobachtungen / Befunde

1. **CG-0009 – fehlende Eingabeprüfung:** `rsa_encrypt` akzeptiert Nachrichten außerhalb von 0 ≤ m < N ohne Fehler (z. B. m = 40 bei N = 33 → 28, m = −1 → 32). Diese Werte lassen sich nicht korrekt zurückentschlüsseln. Die Anforderung legt kein Verhalten dafür fest. Deshalb ist dies kein Testfall, sondern ein Hinweis.
2. **CG-0009 – Laufzeit:** Die Entschlüsselung berechnet den privaten Schlüssel mit Shors Algorithmus. Auf dem Simulator geht das nur für sehr kleine N (33, 65) und dauert jeweils einige Sekunden.
3. **CG-0009 – Auffüllen beim Text:** Laut einem Kommentar im Qrisp-Code (`crypto_tools.py`) kann das Auffüllen des letzten Blocks bei manchen Textlängen ein zusätzliches Zeichen erzeugen. Bei „Eintracht“, „SGE“ und „Hallo“ trat das nicht auf.
4. **CG-0007/0008 – Anforderungstext:** p_even(A) = V p_even(Σ) V† (nicht U … V†). Die Anforderung nennt nur „basierend auf der SVD“. Die Tests nehmen die Qrisp-Dokumentation als Referenz.
