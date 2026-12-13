"""Testfaelle zu CG-0007 bis CG-0011 (je 4: positiv, negativ, Grenzwert, Aequivalenz).

Getestet wird Qrisp direkt (System under Test = Qrisp 0.9.10).
Ausfuehren:  ~/qrisp-env/bin/python -m pytest -v
"""

import numpy as np
import pytest
from qrisp import (
    QuantumFloat,
    QuantumVariable,
    h,
    p,
    prepare,
    s,
    s_dg,
    t,
    terminal_sampling,
    x,
)
from qrisp.block_encodings import BlockEncoding
from qrisp.shor import rsa_decrypt, rsa_decrypt_string, rsa_encrypt, rsa_encrypt_string

# ==========================================================================
# Hilfsfunktionen
# ==========================================================================

# Testoperator A = 3*I + Shift (nicht hermitesch, Singulaerwerte in [2, 4])
A = np.eye(4, k=1) + 3 * np.eye(4)
A[3, 0] = 1
B = np.array([1.0, 0.0, 0.0, 0.0])  # Startzustand |b>


def be_von_A() -> BlockEncoding:
    """Block-Encoding von A als Linearkombination unitaerer Operatoren (LCU)."""

    def U0(qv):
        pass

    def U1(qv):
        qv -= 1

    return BlockEncoding.from_lcu(np.array([3, 1]), [U0, U1])


def quanten_amplituden(be: BlockEncoding) -> np.ndarray:
    """Wendet das Block-Encoding auf |b> an und gibt die gemessenen Amplitudenbetraege zurueck."""

    def operand_prep():
        qv = QuantumFloat(2)
        prepare(qv, B)
        return qv

    @terminal_sampling
    def main():
        return be.apply_rus(operand_prep)()

    res = main()
    return np.sqrt([res.get(i, 0) for i in range(4)])


def klassische_amplituden(koeff, parity: str) -> np.ndarray:
    """Referenz: p_odd(A) = U p(Σ) V†,  p_even(A) = V p(Σ) V† (klassisch per SVD)."""
    U, S, Vh = np.linalg.svd(A)
    links = U if parity == "odd" else Vh.conj().T
    v = links @ np.diag(np.polynomial.polynomial.polyval(S, koeff)) @ Vh @ B
    return np.abs(v) / np.linalg.norm(v)


def einzelqubit_zustand(vorbereitung, *gatter) -> np.ndarray:
    """Bereitet ein Qubit vor, wendet die Gatter nacheinander an, gibt den Zustandsvektor zurueck."""
    qv = QuantumVariable(1)
    vorbereitung(qv)
    for g in gatter:
        g(qv[0])
    return qv.qs.statevector("array")


PLUS = np.array([1, 1]) / np.sqrt(2)  # |+>
TOL = 1e-4


# ==========================================================================
# CG-0007  BlockEncoding fuer Polynomtransformation p(A) (SVD-basiert)
# ==========================================================================
class TestCG0007:
    def test_positiv_x_plus_x3_entspricht_svd(self):
        """TC-0007-P: p(x)=x+x³ liefert BlockEncoding, Ergebnis = U p(Σ) V† |b>."""
        poly = [0.0, 1.0, 0.0, 1.0]
        be = be_von_A().svt(np.array(poly))
        assert isinstance(be, BlockEncoding)
        np.testing.assert_allclose(quanten_amplituden(be), klassische_amplituden(poly, "odd"), atol=TOL)

    def test_negativ_leere_koeffizienten(self):
        """TC-0007-N: leeres Koeffizienten-Array wird abgelehnt."""
        with pytest.raises((IndexError, ValueError)):
            be_von_A().svt(np.array([]))

    def test_grenzwert_polynom_grad_1(self):
        """TC-0007-G: kleinster sinnvoller Grad, p(x)=x -> Ergebnis proportional zu A|b>."""
        be = be_von_A().svt(np.array([0.0, 1.0]))
        erwartet = np.abs(A @ B) / np.linalg.norm(A @ B)
        np.testing.assert_allclose(quanten_amplituden(be), erwartet, atol=TOL)

    def test_aequivalenz_chebyshev_gleich_monombasis(self):
        """TC-0007-Ä: x³ in Monombasis ≡ 3/4·T1 + 1/4·T3 in Chebyshev-Basis."""
        be_mono = be_von_A().svt(np.array([0.0, 0.0, 0.0, 1.0]), kind="Polynomial")
        be_cheb = be_von_A().svt(np.array([0.0, 0.75, 0.0, 0.25]), kind="Chebyshev")
        np.testing.assert_allclose(quanten_amplituden(be_mono), quanten_amplituden(be_cheb), atol=TOL)


# ==========================================================================
# CG-0008  Parameter parity waehlt p_odd(A) bzw. p_even(A)
# ==========================================================================
class TestCG0008:
    def test_positiv_parity_even(self):
        """TC-0008-P: parity='even' mit p(x)=1+x² liefert V p(Σ) V† |b>."""
        poly = [1.0, 0.0, 1.0]
        be = be_von_A().svt(np.array(poly), parity="even")
        np.testing.assert_allclose(quanten_amplituden(be), klassische_amplituden(poly, "even"), atol=TOL)

    def test_negativ_ungueltige_parity(self):
        """TC-0008-N: parity='mixed' wird mit ValueError abgelehnt."""
        with pytest.raises(ValueError, match="(?i)parity"):
            be_von_A().svt(np.array([0.0, 1.0]), parity="mixed")

    def test_grenzwert_konstantes_polynom_even(self):
        """TC-0008-G: Grad 0, p(x)=1 mit parity='even' -> Identitaet, |b> bleibt |b>."""
        be = be_von_A().svt(np.array([1.0]), parity="even")
        np.testing.assert_allclose(quanten_amplituden(be), np.abs(B), atol=TOL)

    def test_aequivalenz_gerade_terme_werden_bei_odd_ignoriert(self):
        """TC-0008-Ä: parity='odd' mit x+x²+x³ ≡ x+x³ (gerader Anteil x² faellt weg)."""
        be_voll = be_von_A().svt(np.array([0.0, 1.0, 1.0, 1.0]), parity="odd")
        be_odd = be_von_A().svt(np.array([0.0, 1.0, 0.0, 1.0]), parity="odd")
        np.testing.assert_allclose(quanten_amplituden(be_voll), quanten_amplituden(be_odd), atol=TOL)


# ==========================================================================
# CG-0009  RSA verschluesseln / entschluesseln
# ==========================================================================
class TestCG0009:
    def test_positiv_zahl_hin_und_zurueck(self):
        """TC-0009-P: (e=7, N=33): 8 -> 2 -> 8."""
        c = rsa_encrypt(7, 33, 8)
        assert c == 2
        assert rsa_decrypt(7, 33, c) == 8

    def test_negativ_nicht_ascii_text(self):
        """TC-0009-N: Text mit Nicht-ASCII-Zeichen ('Ä') wird abgelehnt."""
        with pytest.raises(UnicodeEncodeError):
            rsa_encrypt_string(7, 65, "Ä")

    @pytest.mark.parametrize("m", [0, 1, 32])
    def test_grenzwert_rand_des_wertebereichs(self, m):
        """TC-0009-G: Raender des gueltigen Bereichs 0 <= m < N (0, 1, N-1) bei N=33."""
        assert rsa_decrypt(7, 33, rsa_encrypt(7, 33, m)) == m

    def test_aequivalenz_ascii_text(self):
        """TC-0009-Ä: Repraesentant der Klasse 'gueltiger ASCII-Text' wird korrekt wiederhergestellt."""
        text = "Eintracht"
        c = rsa_encrypt_string(7, 65, text)
        assert set(c) <= {"0", "1"} and c != text
        assert rsa_decrypt_string(7, 65, c) == text


# ==========================================================================
# CG-0010  S-Gatter
# ==========================================================================
class TestCG0010:
    def test_positiv_plus_wird_plus_i(self):
        """TC-0010-P: S|+> = (|0> + i|1>)/√2."""
        np.testing.assert_allclose(einzelqubit_zustand(h, s), np.array([1, 1j]) / np.sqrt(2), atol=1e-6)

    @pytest.mark.parametrize("ungueltig", [5, "q0", None])
    def test_negativ_kein_qubit(self, ungueltig):
        """TC-0010-N: S auf Nicht-Qubit-Eingabe wirft eine Exception."""
        with pytest.raises(Exception):
            s(ungueltig)

    def test_grenzwert_basiszustaende(self):
        """TC-0010-G: Pole der Bloch-Kugel: S|0> = |0>, S|1> = i|1>."""
        np.testing.assert_allclose(einzelqubit_zustand(lambda q: None, s), [1, 0], atol=1e-6)
        np.testing.assert_allclose(einzelqubit_zustand(x, s), [0, 1j], atol=1e-6)

    def test_aequivalenz_s_gleich_t_t_gleich_phase_pi_halbe(self):
        """TC-0010-Ä: S ≡ T·T ≡ P(π/2)."""
        ref = einzelqubit_zustand(h, s)
        np.testing.assert_allclose(einzelqubit_zustand(h, t, t), ref, atol=1e-6)
        np.testing.assert_allclose(einzelqubit_zustand(h, lambda q: p(np.pi / 2, q)), ref, atol=1e-6)


# ==========================================================================
# CG-0011  S-Dagger-Gatter
# ==========================================================================
class TestCG0011:
    def test_positiv_plus_wird_minus_i(self):
        """TC-0011-P: S†|+> = (|0> - i|1>)/√2."""
        np.testing.assert_allclose(einzelqubit_zustand(h, s_dg), np.array([1, -1j]) / np.sqrt(2), atol=1e-6)

    @pytest.mark.parametrize("ungueltig", [5, "q0", None])
    def test_negativ_kein_qubit(self, ungueltig):
        """TC-0011-N: S† auf Nicht-Qubit-Eingabe wirft eine Exception."""
        with pytest.raises(Exception):
            s_dg(ungueltig)

    def test_grenzwert_basiszustaende(self):
        """TC-0011-G: Pole der Bloch-Kugel: S†|0> = |0>, S†|1> = -i|1>."""
        np.testing.assert_allclose(einzelqubit_zustand(lambda q: None, s_dg), [1, 0], atol=1e-6)
        np.testing.assert_allclose(einzelqubit_zustand(x, s_dg), [0, -1j], atol=1e-6)

    def test_aequivalenz_s_dagger_gleich_s_hoch_3_und_inverse(self):
        """TC-0011-Ä: S† ≡ S·S·S ≡ P(-π/2), und S·S† = I."""
        ref = einzelqubit_zustand(h, s_dg)
        np.testing.assert_allclose(einzelqubit_zustand(h, s, s, s), ref, atol=1e-6)
        np.testing.assert_allclose(einzelqubit_zustand(h, lambda q: p(-np.pi / 2, q)), ref, atol=1e-6)
        np.testing.assert_allclose(einzelqubit_zustand(h, s, s_dg), PLUS, atol=1e-6)
