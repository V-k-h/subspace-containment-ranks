# subspace-containment-ranks

Programs that check every computational statement in the paper

> Vijaykumar Singh, *The 2-rank of subspace containment matrices* (submitted).

The paper determines the 2-rank of the incidence matrices of subspaces of F_2^n in fixed codimension, gives a
three-row defect certified by computer, and studies the same question over other finite fields. The folder
[`programs/`](programs/) contains the programs; [`programs/README.md`](programs/README.md) lists each computational
statement of the paper with the program that checks it, the requirements and the running times.

## Quick start

```sh
python3 programs/run_all.py          # all computer-dependent results, about 6 minutes, peak memory about 5 GB
python3 programs/run_all.py --full   # also the two larger corroborating checks
python3 programs/run_all.py --no-sage
```

Requirements: Python 3 with NumPy, a C compiler with OpenMP (set `CC` if it is not `cc` or `gcc`), and SageMath 10
for the incidence-rank and other-field programs (set `SAGE` if `sage` is not on the `PATH`).

## License

MIT; see [LICENSE](LICENSE).
