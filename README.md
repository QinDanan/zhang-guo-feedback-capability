# Disproof of the Sharpness of the Zhang–Guo (2002) / ICM 2002 Feedback Capability Bound for All Orders p ≥ 3

For every integer system order $p\ge 3$, this preprint shows that global causal feedback stabilization can already fail strictly below the Zhang–Guo bound for uncertain discrete-time nonlinear systems.

**Manuscript** [Read the paper (PDF)](paper/paper.pdf)

**Status** Public preprint · **Zenodo version** 1.0.0 · 2026-12-03

## Problem and prior work

The model allows an unknown nonlinear update rule with Lipschitz constant at most $L$ in the $\ell_1$ norm. [Zhang and Guo (2002)](https://doi.org/10.1109/9.995051) proved that global stabilization is impossible at or above a bound $L_p^{\mathrm{ZG}}$. In his [ICM 2002 invited lecture](https://arxiv.org/abs/math/0305011), Lei Guo asked whether the bound is sharp for orders $p\ge 2$. [Ma (2008)](https://doi.org/10.1080/00207170701218333) extended the bound to coordinate-dependent Lipschitz constants.

## Main result

Theorem 1 gives an explicit positive gap $\varepsilon_p$ for every integer $p\ge 3$. For every causal feedback law and every initial history, some update rule with Lipschitz constant at most $L_p^{\mathrm{ZG}}-\varepsilon_p$ produces an unbounded trajectory even with zero disturbance. For $p=3$, the accompanying certificate verifies failure at $L=56349/40000=1.408725$, below the Zhang–Guo bound of approximately $1.41326383$.

**Scope** The paper disproves sharpness for $p\ge 3$. The exact threshold, including the order-two case discussed in Remark 1, remains open in the manuscript.

## Reproduce

The [verification instructions](code/README.md) cover the Python verifier and the [JSON certificate](artifacts/icm2002_feedback_disproof_certificate.json). The exact rational checks cover $p\in\{3,4,5,6,8,10\}$.

## Records and versions

- [Zenodo version 1.0.0](https://doi.org/10.5281/zenodo.24771605) · Preferred paper record. The repository PDF matches the deposited file.

## Citation

See [CITATION.cff](CITATION.cff) for the preprint citation. Include the Git commit when referring to a specific version of the verifier or certificate.

## License

See [LICENSES.md](LICENSES.md) for the manuscript and software licenses.
