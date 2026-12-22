# Absolute PPT and absolute separability for two qutrits

This repository contains a computer-assisted proof that every absolutely PPT state on $\mathbb C^3\otimes\mathbb C^3$ is absolutely separable. The two conditions therefore coincide for two qutrits.

A state is absolutely PPT if its partial transpose is positive semidefinite after every global unitary conjugation. It is absolutely separable if every such conjugate is separable.

The proof combines spectral inequalities for block-positive witnesses with finite interval and matrix-polynomial checks. The verification programs use integer and rational arithmetic.

## Repository contents

- [`main.tex`](main.tex) contains the complete proof and a table matching the computational claims to the verification scripts.
- [`verify.py`](verify.py) runs the full verification or selected tasks.
- [`checks/`](checks/) contains the verification programs and the integer certificate data.
- [`SHA256SUMS.txt`](SHA256SUMS.txt) gives the checksums of the proof and verification files.

## Reproduce the verification

Use Python 3.12 with assertions enabled. The standard library is sufficient. From the repository root, run

```bash
python -B verify.py --jobs 3
```

To list the tasks or run an individual check, use

```bash
python -B verify.py --list
python -B verify.py --only variance
```
