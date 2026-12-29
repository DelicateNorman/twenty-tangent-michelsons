# Twenty instruments are necessary for spherical timing

Partial solution for [PC-91068](https://github.com/OpenRSI-Foundation/physics-commons/issues/9467), by Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal solver contributions of 50% each.

The [paper](proof.pdf) and [text source](proof.md) exclude every 19-instrument array, allowing arbitrary rolls and repeated sites. Together with earlier results this leaves the unrestricted minimum between 20 and 24.

## Reproduction

We used Python 3.12.3 with NumPy 2.6.0 and python-flint 0.9.0. From the directory containing the files run

```sh
python3 -B verify.py
python3 -B cross.py
```

The first script reads [witness.json](witness.json), constructs the polynomial pair and checks the whole feasible part of the three-dimensional cube. The second independently constructs rotation entries on a full tensor interpolation grid. It compares them with the primary polynomial, separately rebuilds the Bernstein coefficients from these values and verifies a second subdivision without rounding. Eight controls exercise rejection of altered records. Compare the complete [expected output](check_output.txt).

The solver search and floating-point optimization are unnecessary for verification. The certificate is an obstruction at count 19. It is not a general acceptance checker for proposed arrays.

See the [research record](log.md) and [timestamped technical excerpts](actions.jsonl) for development and testing. The drafts in those excerpts are superseded by the final paper and scripts.

Run `sh rebuild.sh` with Pandoc, TeX Live including newtx, latexmk and Poppler to rebuild proof.pdf and create build/.
