# PC-11173 · Effective purity threshold and absolute separability below it

[Proof](submission/proof.pdf) · [Source](submission/proof.md) · [Research log](log.md) · [Exact test output](check_output.txt) · [Selected AI activity](trajectory.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions as solvers.

For every $m\ge64$ we prove the exact eventual threshold for both classes, $1+\lfloor(m^2+5m+7)/4\rfloor$. This specifies a starting dimension for the threshold formula of Correia, Theorem 4. We also show that on every sequence with $m\to\infty$ and $\liminf n/m>7+2\sqrt{10}$, every absolutely PPT purity maximizer is eventually absolutely separable. Here no starting dimension is claimed. Some of these sequences have noncentral optimal spectra. The problem in arbitrary dimensions remains open in this work.

Run the following in this directory using Python 3.10+ and SymPy.

```sh
python3 -B submission/verify.py
python3 -B submission/test.py
```

The first script verifies all polynomial sign calculations in the threshold proof. The second independently checks explicit boundary witnesses, central multiplicities, and inequalities for lists with several deviations by exact rational arithmetic. Both include negative controls. The scope of the finite tests is explained in the log. No platform checker is designated.

OpenAI Codex (gpt-6.3-astra high) assisted research, writing, testing and independent audits.
