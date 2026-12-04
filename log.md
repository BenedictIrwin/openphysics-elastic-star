# Calculation record

All times are UTC. They come from the agent session log and the modification times of the checkpoint files on the host where the work ran.

## Sources

The task statement and its official checker defined the problem. We read the radial perturbation equations (178)–(181) of Alho et al., arXiv 2307.03146 (2023), at 14:16 on 3 December. We read Crossref metadata only for PhysRevD.106.L041502 and for 10.1103/wsc5-m2w6. The published scores in runs.json were known from 13:46, including the top timed score of 41.1569 (as1-elastic-astra-1), and served as a target. At 14:12 we read the title and checker score of Physics Commons issue 25. We did not read its coefficients. No trajectories, earlier witnesses or solution profiles were downloaded for this problem.

## Dated record, 3 December 2026

| Time | Step | Checkpoint |
| --- | --- | --- |
| 13:41 | Session start; task, checker and runs.json scores read | |
| 13:43 | Seed scan over symmetric multi-affine energies (solver/search.py) | |
| 13:45 to 13:47 | solver/fast.cpp: RK4 shooting with the checker's quadratic-in-t acoustic minimum | |
| 13:46 | Degree extension and polishing (extend.py, polish.py) | candidates/p2.npy 13:46:24 |
| 13:46:43 | Exact Learning run 1 (restricted-family determinant), see below | |
| 13:50 | Chebyshev collocation in squared radius | candidates/coll2.npy 13:50:40 |
| 13:52 | Symbolic check of run 1 (check_identity.py) | |
| 13:54 | Contact tracking | candidates/rk2.npy 13:54:36 |
| 13:56 | Feasibility repair; first branch, conservative compactness 0.3943521 | candidates/fixed2.npy 13:56:31 |
| 14:04 to 14:28 | Two parallel subagents: refine-independent/ (direct-integration refinement) and alt/ (alternative parameterization, not used in the final law). Neither called Exact Learning. | |
| 14:09 | gentle.py refinement at 128 to 640 steps | refine-independent/ad-c512.npy 14:09:09 |
| 14:13 | reduced.py on nine tracked acoustic windows | refine-independent/face-ok.npy 14:13:27 |
| 14:14:07 | Exact Learning run 2 (angular threshold), see below | |
| 14:18 | finish_face.py at 320 and 960 steps | sweep/faceB-960.npy 14:18:47 |
| 14:30 to 14:35 | Geometry continuations from faceB-960 (inverse/geometry.py), varying surface radial sound speed, centre shear, mid-radius modulus and surface pressure. The surfacemod continuation reached the higher-pressure branch. | inverse/m2-3.npy 14:35:01, m1-3.npy 14:35:20 |
| 14:36 | gentle.py on the selected continuation at 128 to 640 steps | inverse/ref-m1640.json 14:36:12 = construct/starting-law.json |
| 14:37 to 14:38 | Acoustic constraint minima of ref-m1640 inspected with scipy.signal.find_peaks; ten windows chosen | |
| 14:39 | new_face.py with ten windows and two zero coefficients | inverse/nfA-2.npy 14:39:39 |
| 14:41 | fullres.py at 1,700, 3,500 and 5,500 steps | inverse/hr3-5500.json 14:41:44 = submission/star.json |
| 14:52 | Session end; official checker L3, 41.1569 | |

## How the ten windows and two zero coefficients were chosen

The final optimization tracks the minima of four acoustic constraint functions along the normalized radius. In ref-m1640, find_peaks on the negated constraint values found ten local minima close to the 10⁻⁷ tolerance. Each window is an interval of normalized radius that contains one such minimum, chosen wide enough to follow it as the coefficients move. The windows are, as (constraint, start, end): (0, .60, .75), (0, .82, .95), (0, 1, 1), (1, .14, .38), (1, .54, .73), (2, .48, .71), (2, .80, .92), (2, .94, .994), (3, .818, .856), (3, 1, 1). The two zero-coefficient constraints fix the orbits (0,0,2) and (1,1,2). Both were already below 10⁻¹³ in ref-m1640. Pinning them at zero keeps the absolute-coefficient budget differentiable where those coefficients would otherwise change sign.

## Exact Learning

Vitrify Exact Learning 1.48.0 (revision cc42df4c, merged 3 December 2026) was run twice. At 13:46:43 it recovered the restricted-family identity, normalized as (1−t+(u/v)t)², for the determinant of the acoustic complement. At 14:14:07 it recovered the threshold (AD+BC)² for the two-polarization block. Both are short algebraic identities that we now derive by hand in PROOF.md and check with SymPy in proof/check_algebra.py. No search, selection or construction script reads either result. The acoustic test used throughout the search is the same quadratic-in-t minimum the official checker uses. The independent audit (proof/audit.py) evaluates the all-angle criterion from the hand-derived proposition. The learner records stay in evidence/ for disclosure only.

## Branch selection

The geometry continuations are deterministic given their target, but they reach different local optima. In the original session the surfacemod continuation named m1 led to the high branch. In the fresh replay on 4 December the same m1 settings reached only 0.394357 raw. The continuation m2 (surfacemod target .085) reached 0.394369 and led to the high branch. replay.sh therefore runs all eight continuations and selects the one with the highest raw compactness. That is the rule we followed in the original session when choosing which continuation to refine.

## Replay, 4 December 2026

construct/replay/replay.sh reran the complete chain from a fresh copy in about three CPU minutes, with no Exact Learning code or output present. It selected the m2 continuation. The official checker accepted the result at L3, 41.1569 raw, with conservative compactness 0.39436122628921727; the submitted law has 0.39436122628915293. The largest coefficient difference from the submitted law is 6.2×10⁻⁹. The replayed starting law differs from construct/starting-law.json by at most 8.4×10⁻⁷ per coefficient. A shorter replay from the saved faceB-960 checkpoint also gave 41.1569, with the largest coefficient difference from the submitted law 9.5×10⁻⁹. [Replay timeline and verdict](evidence/replay-2026-12-04/)

## Search narrative

1. We started with a symmetric multi-affine energy and varied the constant, first and second elementary-symmetric terms at fixed cubic coefficient.
2. We expanded the energy in symmetric monomial orbits of the shifted principal variables \(x_i-1\). This fixes the center energy independently of the remaining coefficients. We continued through increasing polynomial degree, then optimized over all 23 available orbits including the three-variable tangential elastic response. A preliminary star passed the official checker at conservative compactness 0.3899697806951074. The best subsequent fixed-mesh candidate exceeded 0.39435.
3. We searched over central pressure, radius, surface radial strain, coefficient budget and selected wave moduli. We used direct shooting, collocation, constrained optimization, and feasibility restoration with more closely spaced radial checks. Some apparently better stars had an intermediate-angle acoustic violation between the search nodes. Only the official two-resolution verdict is used for the reported score.
4. An initial branch reached a conservative compactness of 0.3943521327636066. To search for a second branch we parameterized the geometry in squared radius, eliminated compatibility and mass conservation algebraically, and optimized the remaining equations by Chebyshev collocation. Varying the radial sound speed at the outer surface led to a branch at higher central pressure. We then returned to direct stellar integration and refined the new law with derivatives with respect to all 22 free normalized coefficients and the surface radius.
5. On the new branch we tracked ten minima of wave-speed constraints. The free-surface condition, the radial stability threshold, the coefficient budget and two vanishing coefficients also shaped the optimum.
6. We tested the frozen decimal polynomial with the pinned checker. A separate adaptive eighth-order integration in the squared principal densities agreed in raw compactness within \(6\times10^{-11}\) of both checker grids. We solved the free-surface traction equation directly at nonzero frequency as well.
