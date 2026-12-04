# Acoustic causality and radial stability of the submitted star

The proof below eliminates the propagation angle exactly for the submitted three-variable constitutive law. The stellar profile and the signs along it are evaluated numerically. The compactness is a constructive Type B benchmark result. A proof of the supremum over admissible materials remains open.

## All propagation directions

Let \(F\) denote the polynomial obtained by summing the distinct permutations of each exponent triple in the witness. Derivatives below are derivatives of the full three-variable polynomial, evaluated at \((u,v,v)=(n_r^2,n_t^2,n_t^2)\). Keeping the two tangential variables distinct while differentiating preserves the difference \(F_{22}-F_{23}\). Symmetry makes \(G=(F_1-F_2)/(u-v)\) a polynomial on this plane, including at the isotropic center.

With \(F_1,F_2>0\) and \(t=\cos^2\theta\), the two coupled polarizations have a symmetric acoustic matrix with diagonals \(a(1-t)+ct,\ b(1-t)+dt\) and squared off-diagonal \(k\,t(1-t)\). The third polarization has squared speed \(e(1-t)+dt\). In the local material rest frame,

\[
 a=1+vG/F_1,\quad b=1+2vF_{22}/F_2,\quad c=1+2uF_{11}/F_1,\quad
 d=1+uG/F_2,\quad e=1+v(F_{22}-F_{23})/F_2,\quad
 k=uv(2F_{12}+G)^2/(F_1F_2).
\]

**Proposition.** The coupled block is positive semidefinite at every angle if and only if all four diagonal endpoints are nonnegative and
\[
 \sqrt{k}\leq\sqrt{ad}+\sqrt{bc}.
\]

**Proof.** The two axial directions force the endpoint conditions. Write \(a=A^2,b=B^2,c=C^2,d=D^2\), taking the nonnegative roots. For \(0<t<1\), set \(y=t/(1-t)>0\). Multiplying the determinant by \((1+y)^2\) gives the exact identity
\[
 (A^2+C^2y)(B^2+D^2y)-ky
 =(AB-CDy)^2+y\big[(AD+BC)^2-k\big].
\]
The inequality therefore suffices. For necessity, divide the determinant by \(y\) and take the infimum over \(y>0\). The infimum of \(A^2B^2/y+C^2D^2y\) is \(2ABCD\), also when a factor vanishes, by a limit at zero or infinity. The resulting infimum is \((AD+BC)^2-k\). The affine scalar polarization is nonnegative exactly when both its endpoints are nonnegative. This proves the proposition and covers the degenerate axial cases.

Applying the same result to the identity matrix minus the block replaces each diagonal endpoint \(j\) with \(1-j\) and preserves \(k\). Together with \(0\le e,d\le1\), the two tests bound all three squared speeds between zero and one. The independent replay uses bisection on the spectral bound and evaluates this proposition at each radial sample, which also determines the extreme speeds without an angular grid.

## Two algebraic identities derived by hand

**Square decomposition.** The proposition needs only the identity above. To derive it, expand \((A^2+C^2y)(B^2+D^2y)=A^2B^2+(A^2D^2+B^2C^2)y+C^2D^2y^2\) and \((AB-CDy)^2=A^2B^2-2ABCDy+C^2D^2y^2\). The difference is \(y(A^2D^2+2ABCD+B^2C^2)=y(AD+BC)^2\), which gives the stated identity after subtracting \(ky\). The necessity step uses only the arithmetic–geometric mean inequality \(A^2B^2/y+C^2D^2y\ge2ABCD\), with equality at \(y=AB/(CD)\).

**Restricted-family identity.** The first search family was \(F=A+B e_1+C e_2+D e_3+H(e_1)\), with \(e_i\) the elementary symmetric polynomials. On \((u,v,v)\), let \(h=H''(u+2v)\) and \(g=-(C+Dv)\). Multiplying the determinant of the acoustic complement by \(F_1F_2\) gives
\[
 [-vg(1-t)-2uht] [-2vh(1-t)-ugt]-uv(2h-g)^2t(1-t).
\]
Expanding, the coefficients of \((1-t)^2\), \(t(1-t)\) and \(t^2\) are \(2hgv^2\), \(u v(g^2+4h^2)-uv(2h-g)^2=4hguv\) and \(2hgu^2\). The determinant therefore equals \(2hg\,(v(1-t)+ut)^2=2hgv^2\,(1-t+(u/v)t)^2\), a polynomial identity that holds also when \(hg=0\). This family served only as an initial search family and an algebra check. The proposition applies to the final law in full.

proof/check_algebra.py verifies both identities and the discriminant results below with SymPy. It does not read any learner output. The dated record in log.md states when Vitrify Exact Learning was run on these two identities and confirms that no search, selection or construction step used its output.

## Free surface and radial stability

The independent replay integrates \(u,v,m,\phi\) from the regular center. In the units \(G=c=4\pi\rho_c=1\) used to scale length and mass, let \(g_*=1-2m/r\), \(\rho=F,\ p=2uF_1-F,\ p_t=2vF_2-F\). Then
\[
 m'=r^2\rho,\qquad \phi'=(m/r^2+rp)/g_*,\qquad
 v'=(2v/r)\big[\sqrt{u/(vg_*)}-1\big],\qquad
 u'=\frac{2(p_t-p)/r-(\rho+p)\phi'-p_{,v}v'}{p_{,u}}.
\]
Here \(p_{,v}\) differentiates both tangential arguments together. The radius \(R\) is the first zero of \(p\). The compactness is \(m(R)/R\).

In the notation of Alho et al., let \(D=\delta\partial_\delta p,\ E=\eta\partial_\eta p\), and let \(\zeta,\chi\) be regular radial displacement and traction. Equations (178)–(181) give a system of the form
\[
 \zeta'=-A\zeta+B\chi,\qquad \chi'=A\chi-(Q+\omega^2 W)\zeta/D,
\]
where \(A=3E/(rD)\), \(B=\sqrt{g_*}e^{-3\phi}r^2/D>0\), and \(W/D=(\rho+p)e^\phi/(r^2g_*^{3/2})>0\). The free surface requires \(\chi(R)=0\). [Equations and boundary conditions in the review](https://arxiv.org/abs/2307.03146)

For clarity, on the open radial interval set \(I'=A,\ Y=e^I\zeta,\ H=e^{-I}\chi\). Then \(p_sY'=H\), \(p_s=e^{-2I}/B>0\), and \(H'=-(q_s+\omega^2w_s)Y\) with \(w_s=e^{-2I}W/D>0\). For a positive center-regular zero-frequency solution \(Y_0\), integration by parts on a regular trial displacement \(f\) gives
\[
 \int_0^R (p_s f'^2-q_s f^2)\,dr
 = \int_0^R p_sY_0^2[(f/Y_0)']^2\,dr+
 \left[\frac{p_sY_0'}{Y_0}f^2\right]_0^R .
\]
The center term vanishes by the regular \(\zeta=O(r^3)\), \(\chi=O(1)\) asymptotics. Positive surface traction for \(Y_0\) makes the right side strictly positive for every nonzero admissible eigenfunction. The Sturm–Liouville identity then gives \(\omega_0^2>0\). The benchmark audits the hypotheses numerically.

The replay integrates \(\log(\zeta/r^3)\) and \(S=\chi/(\zeta/r^3)\). It also solves the nonzero-frequency equations by varying \(\omega^2\) until \(S(R)=0\). A finite, positive regular displacement over the full trajectory identifies the fundamental radial mode by the oscillation theorem. The potential is initially set to \(\phi(0)=0\). Matching to a Schwarzschild exterior multiplies the computed squared frequency by \((1-2M/R)e^{-2\phi(R)}\) for time normalized at infinity. The resulting small positive frequency and the checker’s zero-frequency traction ratio are different quantities.

The two numerical integrations use different material variables, radial algorithms and representations of the radial mode. Their agreement and the positive margins reported with the witness provide numerical evidence. The radial profiles have no validated interval enclosure, and stability here concerns spherical perturbations.

## What the spherical profile determines about the material

There is an exact one-parameter ambiguity even with perfect knowledge of the energy on every spherical strain state. Let
\[
 \Delta=(x_1-x_2)^2(x_2-x_3)^2(x_3-x_1)^2 .
\]
If two symmetric degree-at-most-six energies have the same spherical restriction, their difference vanishes on each plane \(x_i=x_j\). For each pair it is even in the difference \(x_i-x_j\) when the sum is held fixed. Hence it is divisible by the square of each difference. These three linear factors are pairwise coprime, so their squared product divides the energy difference. Its total degree is six, proving that the difference is \(\lambda\Delta\) for a constant \(\lambda\).

On \((u,v,v)\) the first derivatives of \(\Delta\) vanish. Therefore adding \(\lambda\Delta\) leaves \(p_r,p_t,\rho\) and all their spherical derivatives unchanged, including those governing radial perturbations. Its second derivatives on that plane satisfy \(\Delta_{11}=\Delta_{12}=0\), \(\Delta_{22}=2(u-v)^4\), \(\Delta_{23}=-2(u-v)^4\). In the acoustic test, only \(b,e\) change, both by \(4\lambda v(u-v)^4/F_2\). This identifies exactly the one material degree of freedom invisible to spherical energy data that can still affect causality in the admitted polynomial space. Admissibility of a particular coefficient change requires checking the acoustic and coefficient bounds again.

## How the search reached the higher-compactness branch

A change of variables lets the search vary the stellar geometry directly. Put \(s=(r/R)^2\), \(\mu(s)=m/r^3\) and \(g=1-2R^2s\mu\). Mass conservation gives \(\rho=3\mu+2s\mu_s\). The material compatibility relation for \(v'\) gives
\[
             u=v\,g\left(1+s\frac{v_s}{v}\right)^2 .
\]
The unsquared factor \(1+s v_s/v\) is positive on the physical branch. With both relations imposed, the hydrostatic residual is
\[
 2s\,p_s-2(p_t-p)+R^2s(\rho+p)(\mu+p)/g .
\]
We varied \(\mu,v\), the radial traction ratio and the polynomial coefficients at Chebyshev nodes. Constraining the radial sound speed near the surface, then releasing that constraint, found a second equilibrium family. Its normalized central pressure is 0.3500 and its surface \(u\) is 0.4459, compared with 0.3166 and 0.5043 in the first family. The final shooting solve with a freely located surface reimposed the physical equations independently. The inverted geometry served as a search method. The submitted file specifies only the energy law.
