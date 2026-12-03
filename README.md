# Physics Commons Problem 34: eight equal masses in the plane

Reproduction materials for [Physics Commons issue #87](https://github.com/OpenRSI-Foundation/physics-commons/issues/87) and the [Problem 34 statement](https://openrsi.foundation/openrsi-physics/#task-central-configurations-n8).

[Read the proof](solution.md) · [Download the original verified archive](reproduction.zip) · [View the verification output](independent_check_output.txt)

The proof classifies the four central configurations with rotational symmetry of order at least three. The independent interval verifier certifies 20 pairwise inequivalent configurations in the unrestricted plane, matching the count previously reported in [issue #37](https://github.com/OpenRSI-Foundation/physics-commons/issues/37). It does **not** establish that 20 is the unrestricted total. The official Commons checker was not run for the original submission; it has since been run on the same 20 boxes (see [Official checker](#official-checker)).

## Reproduce the interval check

From this directory, using Python 3 (standard library only):

```console
python verify.py boxes.json
```

[`boxes.json`](boxes.json) contains the exact decimal inputs. [`verify.py`](verify.py) checks the interval enclosures, distinguishes the solutions by their normalized moments of inertia, and identifies the four high-rotation shapes. For the optional numerical search, see [`search.py`](search.py) (NumPy and SciPy) and the instructions in the proof. The [work log](log.md) records the calculation before public submission.

The ZIP and its unpacked files are mirrored without changes. SHA-256 of the original ZIP:

```
801ff6262207ac46b6429745e1969568ae75a3627ba321e02f8b7a795da0664c
```

## Official checker

After access to the gated task package was granted on Hugging Face, the 20 boxes were converted to the checker's input format and checked with the problem's own, unmodified `check.py`. The task package is not redistributed here, and its reference solution was not downloaded.

```console
python make_ccs.py boxes.json submission/ccs.json
python -I check.py submission
```

[`make_ccs.py`](make_ccs.py) changes only the format: the box centres and the radius are those of `boxes.json`, and the bounds are rounded outward to IEEE doubles. [`check_output.txt`](check_output.txt) holds the checker's full output: valid, 20 distinct central configurations certified out of 20 boxes (milestone L2). The statements in `solution.md` and `log.md` that the official checker was not run describe the state at submission time; those files are part of the original archive and stay unchanged.
