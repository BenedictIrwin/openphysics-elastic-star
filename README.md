# A radially stable elastic star with conservative compactness 0.39436122628915293

The official checker for OpenRSI Problem 37, run locally, accepts the polynomial in this repository at **L3**. It describes a spherical star made from a homogeneous isotropic hyperelastic material. The outward tangential pressure persists as the radial pressure falls to zero, supporting the surface at \(R/M\simeq 2.536\). The independent radial oscillation calculation finds a positive fundamental squared frequency, close to marginal stability. [Witness](submission/star.json) · [Checker verdict](check_output.txt) · [Mathematical derivation](proof/PROOF.md)

| Quantity | Result |
|---|---:|
| Raw \(M/R\), 4,096 steps per unit radius | 0.39436322628915293 |
| Raw \(M/R\), 8,192 steps per unit radius | 0.3943632263275846 |
| Smaller compactness less the \(2\times10^{-6}\) grading allowance | **0.39436122628915293** |
| Raw checker score | **41.1569** |
| Corresponding leaderboard points | **32.7507** |
| Lower of the two normalized zero-frequency surface tractions | 0.00010009662139562945 |
| Independent \(\omega_0^2/(M/R^3)\), Schwarzschild time at infinity | \(3.03282\times10^{-5}\) |

The problem's literature comparator is approximately 0.389. The earlier Commons entry reports 0.394345 and received 41.1202 raw. Among the 23 published timed runs on 3 December 2026, this score ties the highest published score, achieved by GPT-6.2 Astra. The next highest run has 41.1568 raw and 32.7506 points. The published scores have four decimal places, insufficient to order compactnesses within the tie. This work was performed outside the timed RSI Harness. L4 starts at conservative compactness 0.42. [Alho et al., *Compactness bounds in general relativity*](https://doi.org/10.1103/PhysRevD.106.L041502) · [Earlier Commons submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/25) · [Published runs](https://openrsi.foundation/openrsi-physics/data/runs.json)

## Physical and mathematical checks

The submitted law uses 21 symmetry orbits of total degree at most six. Its central absolute-coefficient budget is 999.99998999998, near the limit of 1,000. The exact center is isotropic with \(p_r=p_t\simeq0.3500227\) in units of central energy density. Our independent integration gives \(R=1.18658325,\ M=0.46794480\) in the task's dimensionless units. At the surface \(p_r=0,\ p_t=0.32687328\).

The accompanying proof reduces the full acoustic matrix to two scalar inequalities and axial endpoint checks for every propagation angle. It also characterizes the one degree-six polynomial perturbation that is invisible in spherical equilibrium yet changes sound speeds. On 32,770 radial samples the independent audit finds squared speeds between \(1.25\times10^{-8}\) and \(0.99999999102\), positive acoustic inertia, and a minimum dominant-energy slack \(\min(\rho-p_r,\rho-p_t)\) of 0.44826 in central-density units. The official checker's acoustic tolerance is \(10^{-7}\). The independent audit reports the unshifted speeds.

The numerical fundamental mode is nodeless. Its normalized free-surface traction residual at the eigenfrequency has magnitude below \(3\times10^{-14}\) on both independent runs. The checker uses the sign of the zero-frequency surface traction, with a safety threshold of \(10^{-4}\). The table reports both quantities in their respective normalizations. The proof covers the exact algebraic conditions. Radial integration and the extrema along radius have numerical error and sampling limitations. The result establishes a construction under the Type B protocol. Global optimality, nonlinear stability and nonspherical stability remain open here. [Independent numerical data](evidence/radial-and-acoustic.json) · [Proof and stability equations](proof/PROOF.md)

## Reproduce

From the root of this materials repository, the following commands verify the symbolic results and independently integrate the published polynomial. Python 3.12.14, SymPy 1.14.0, SciPy 1.17.1 and NumPy 2.2.6 were used.

~~~sh
uv run --no-project --with sympy==1.14.0 python proof/check_algebra.py
uv run --no-project --with numpy==2.2.6 --with scipy==1.17.1 --with sympy==1.14.0 python proof/audit.py
~~~

The benchmark uses the standard library and its own fixed-step stellar solver. With access to the pinned problem package, run the command below from this materials repository, setting the path to the downloaded task directory. The task and checker are distributed by OpenPhysics-Bench. The source hashes are recorded in the provenance file. [Official task package](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/90e6a6c0e595e4e8cb59c2e56ba37af9d165b251/tasks/elastic-star-compactness) · [Hashes](evidence/provenance.json)

~~~sh
python3 -I "$ELASTIC_TASK/tests/check.py" submission
~~~

The shorter construction replay starts from construct/starting-law.json, the checkpoint produced by step 4 of the full replay, and runs the final constrained optimization. It uses the coefficient derivatives of a normalized-radius RK4 shooting solve, follows the ten observed acoustic minima, and includes the free-surface, radial-mode and coefficient-budget conditions. A local reconstruction from the included checkpoint passed at 41.1569 raw with a conservative compactness within \(7\times10^{-14}\) of the submitted law. Floating-point optimization may change the last digits. [Reconstruction verdict](evidence/reconstruction-check.json) · [Search history](log.md)

~~~sh
g++ -O3 -std=c++17 -fPIC -shared construct/sensitivities.cpp -o construct/sensitivities.so
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --no-project --with numpy==2.2.6 --with scipy==1.17.1 python construct/refine.py
python3 -I "$ELASTIC_TASK/tests/check.py" reconstructed-star.json
~~~

## Full replay without Exact Learning

construct/replay/replay.sh reruns the whole search from the first seed scan to the submitted law. It uses only the task's equations, with no Exact Learning output, earlier submission or downloaded trajectory. It takes about four CPU minutes and needs NumPy 2.2.6, SciPy 1.17.1, SymPy 1.14.0, CasADi 3.8.2 and GCC 15.2.

~~~sh
cd construct/replay
ELASTIC_TASK=/path/to/elastic-star-compactness uv run --no-project --python 3.12 --with numpy==2.2.6 --with scipy==1.17.1 --with sympy==1.14.0 --with casadi==3.8.2 bash replay.sh
~~~

On 4 December 2026 a fresh replay produced a law that the official checker accepted at **L3, 41.1569 raw**, with conservative compactness 0.39436122628921727. The submitted law has 0.39436122628915293. The step-by-step checkpoint record, the source of construct/starting-law.json and the choice of the ten acoustic windows and two zero coefficients are in [log.md](log.md). [Replay verdict](evidence/replay-2026-12-04/check-hr3.json)

## Sources, Exact Learning and provenance

The task has a source cutoff of **7 November 2026**. The sources used for the construction were the task statement and its checker, and the radial perturbation equations (178)–(181) of the 2023 review by Alho et al. (arXiv 2307.03146). We read Crossref metadata for PhysRevD.106.L041502 and for 10.1103/wsc5-m2w6 but did not use their content. We also used the published scores in runs.json, including the top score of 41.1569, and the title and checker score of issue 25 as comparison targets. No earlier submission coefficients, solution profiles, central parameter tables, radial eigenfunctions or trajectories were downloaded or used.

Vitrify Exact Learning 1.48.0 (revision cc42df4c, merged 3 December 2026) and its methods preprint postdate the cutoff, and we treat both as ineligible. The learner was run twice, at 13:46 and 14:14 UTC on 3 December. It recovered two short algebraic identities that are now derived by hand in the proof and checked with SymPy. Neither result was read by any search, selection or construction script, and the replay above runs without them. The learner records remain in evidence/ for disclosure only. Exact Learning itself is the author's own method for recovering closed forms from numerical data, public since 2020. [Early implementation, 2020](https://github.com/BenedictIrwin/ExactLearning) [Dated record](log.md) · [Task and research rules](https://openrsi.foundation/openrsi-physics/#task-elastic-star-compactness)

Benedict Irwin, Vitrify Labs. This contribution was prepared with GPT-6.2 Astra.
