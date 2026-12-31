# A fifth-moment obstruction for spherical timing

Partial result for [PC-91068](https://github.com/OpenRSI-Foundation/physics-commons/issues/9467) by Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal solver contributions of 50% each.

The [revised paper](proof.md) proves lower bounds on the squared norm of the empirical fifth site moment at 17, 18 and 19 instruments. In particular a spherical 5-design of sites requires at least 20 instruments. The previous unrestricted claim is withdrawn. We do not rely on any previous exclusions of 17 or 18.

## Reproduction

We used Python 3.12.3, NumPy 2.6.0 and python-flint 0.9.0. Run these commands from the directory containing the files.

~~~sh
python3 -B verify.py
python3 -B cross.py
python3 -B means.py
~~~

The first script forms the polynomial pair from [witness.json](witness.json) and verifies a strict margin of one millionth on the whole feasible cube by subdivision with upward rounding. The second script independently checks 686 polynomial values, reconstructs the coefficients and verifies the same margin using exact subdivision in another coordinate order. Eight controls check rejection of invalid or insufficient witnesses. The third script recomputes the moment inequalities for each instrument count, including the signed weights on equality constraints and the change in diagonal. Compare [expected output](check_output.txt).

The [research record](log.md) describes the revision. The [historical search excerpts](actions.jsonl) refer to the initial investigation and include superseded statements. The three verification scripts and the witness are sufficient to reproduce the calculations.
