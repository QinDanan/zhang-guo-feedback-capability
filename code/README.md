# Reproducing the research result

**Paper** [December 3, 2026 preprint](../paper/paper.pdf), Theorem 1 and Section 5.

**Tested environment** Python 3.12.16, NumPy 2.3.5, and SymPy 1.14.0.

**Input** The verification parameters and random seed are defined in the script. No external data is required.

From the repository root:

```sh
python3 -m pip install -r code/requirements.txt
python3 code/verify_icm2002_feedback_disproof.py
```

**Expected output** `ALL TESTS PASSED`. The script writes `icm2002_feedback_disproof_certificate.json` in the current working directory. Compare it with the [archived certificate](../artifacts/icm2002_feedback_disproof_certificate.json). The `elapsed_seconds` field depends on runtime, and floating-point diagnostics may vary by environment.

**Check coverage** The verifier checks the rational inequalities for orders 3, 4, 5, 6, 8, and 10 and the symbolic first-order identities for orders 3 through 12. It also runs 5,000 numerical trials of the geometric lemma and 18 closed-loop simulations against six example controllers. The paper provides the all-orders proof.
