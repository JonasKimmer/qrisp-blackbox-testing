# Black-Box Testing of Qrisp Requirements

Code and raw data for the paper *"Oracles Matter More Than Techniques: A Case Study of
Black-Box Testing on Requirements of the Quantum Framework Qrisp"*
(Advanced Methods in Scientific Research, Hochschule RheinMain, WS 2026/27).

The study applies positive, negative, boundary and equivalence tests to five
requirements of [Qrisp](https://qrisp.eu) 0.9.10 (CG-0007 to CG-0011: quantum singular
value transformation, RSA, S and S† gates), and evaluates the test suite with a
mutation analysis and follow-up checks.

## Contents

| File | Purpose | Paper |
|---|---|---|
| `test_anforderungen.py` | 20 test cases (26 executions) as a pytest suite, one class per requirement | Table IV |
| `TESTFAELLE.md` | Test case documentation (German) | Table IV |
| `mutation_analysis.py` | Injects 12 mutants by monkey-patching and re-runs the suite per mutant | Sec. III-G, IV-E |
| `kill_matrix.py` | Builds the kill matrix and per-technique counts from the mutation results | Table VI, Fig. 2 |
| `alpha_oracle.py` | Checks the normalisation factor α under M2/M3 and its predictability | Sec. IV-F |
| `experimente_rq2.py` | Follow-up experiments E1 (coherent use) and E2 (non-normal operator) | Sec. IV-F, Table VII |
| `results/` | Raw results: `mutation_ergebnisse.json`, `experimente_rq2.json`, `kill_matrix.tex` | |

Identifiers and comments are in German (e.g. *Aequivalenz* = equivalence,
*Grenzwert* = boundary, *erwartet* = expected); the listing in the paper uses
translated identifiers.

## Setup

Tested with Python 3.12.12 on macOS (arm64).

```bash
python3.12 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Reproducing the results

```bash
pytest -v test_anforderungen.py   # all 26 executions pass, about 20-25 s
python mutation_analysis.py       # 12 mutants, writes results/mutation_ergebnisse.json
python kill_matrix.py             # writes results/kill_matrix.tex, prints per-technique counts
python alpha_oracle.py            # normalisation-factor check
python experimente_rq2.py         # E1 and E2, writes results/experimente_rq2.json
```

The Qrisp simulator is noise-free and deterministic, so repeated runs yield
identical results. The mutants only replace functions at run time; the installed
Qrisp package is not modified.
