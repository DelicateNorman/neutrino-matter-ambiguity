# Neutrino tomography near maximal mixing

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers.

[Research note](proof.pdf) · [Source](proof.tex) · [Audit](audit.md) · [Development](log.md)

A single mass state enters matter and one flavor probability is known without noise on an energy interval. Page 1 asks whether exact ambiguities remain possible at bounded strength as the mixing parameter approaches maximal mixing through positive values. Pages 2–10 give analytic results at the threshold, including a pair with exactly equal signals. Pages 11–13 give a stronger exclusion for small positive tilt with a computer-assisted contour estimate. Page 14 explains how the question differs from flavor incidence.

![Two profiles and the effect of changing the mixing](profiles.png)

## Reproduction

Use Python 3 with assertions enabled and run `sh run.sh`. See [expected output](output.txt). The tested versions were Python 3.12.3, python-flint 0.9.0, NumPy 2.5.5, SciPy 1.18.1 and mpmath 1.3.0.

- [verify.py](verify.py) verifies inequalities on whole intervals by ball arithmetic. The [input](cover.json) specifies the number of intervals for the reference check on each boundary side and the maximum bisection depths. The parameter ranges and all claimed tolerances are set in the code. The real-axis check uses only the depth setting. The other settings limit work and cannot change the target inequalities.
- [check.py](check.py) uses a ball calculation at the center of the disk on page 10. The surrounding argument in the note proves there is one root inside. The rest of this program uses floating point propagation to compare the transformed state with the formula for the output. It also tests the reversed profile and tilted mixing.
- [simultaneous.py](simultaneous.py) independently solves for the two residues together with 65 decimal digits of working precision. Small floating point residuals may vary by environment. Neither sampled calculation proves equality on an interval.

To rebuild the plot run `python3 -B figure.py` here with Matplotlib 3.11.2. The paper can be built with `latexmk -pdf proof.tex` using TeX Live with newtx.
