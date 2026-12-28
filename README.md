# Half and Prevalent Full Ruelle Entropy for Surviving Mass on Finite-Volume Cusped Negatively Curved Manifolds

Qian Peng and Peiwei Wu · December 28, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

## Theorem 1

Fix a smooth connected manifold without boundary of dimension $d\ge 2$ with the product ends of an admissible reference metric $g_*$. An admissible metric $g$ is complete, has finite volume and $-b^2\le\mathrm{sec}_g<0$ for some $b>0$, and has finitely many standard horoball cusps outside a compact core. The level-preserving stabilizers are virtually nilpotent and act freely, properly and cocompactly on each horosphere. For depth $u$ measured inward from the cusp boundaries and extended by zero on the core, require

$$
\log\left(2+\sup_{u\le R}|\nabla^s\mathrm{Rm}_g|\right)=o(R)
\qquad\text{for every integer }s\ge1.
$$

For any $h\downarrow0$, take normalized complex vectors in the Laplacian domain satisfying

$$
\|(-h^2\Delta_g-1)u_h\|_2=o(h/\log(1/h)).
$$

This includes square-integrable eigenfunctions at eigenvalue $h^{-2}$ for $-\Delta_g$. For every vague semiclassical limit $\mu$ against smooth compactly supported symbols with $m=\mu(S_g^*M)>0$, let $\nu=\mu/m$. This normalizes the entire surviving measure, including its visits to the cusps. Entropy uses natural logarithms and the time-one map of unit-speed geodesic flow. Write $D_\nu$ for the integral of the sum of positive Lyapunov exponents with multiplicity.

- For every admissible metric, $D_\nu/2\le h_\nu(G^1)\le D_\nu$.
- Outside a single Borel Haar-null set $\mathcal E$ in the space of smooth symmetric two-tensors with its compact-open smooth topology, every admissible metric satisfies $h_\nu(G^1)=D_\nu>0$ simultaneously for all such limits.
- Both statements hold for $h_{\mathrm{KS}}(\mu)=m h_\nu(G^1)$ and $D_\mu=mD_\nu$ with no penalty proportional to $1-m$.

One compactly supported probability law of smooth functions $f$ supported in the fixed reference region $K_3^*=\{u_*\le3\}$ witnesses both additive and conformal prevalence. For every fixed smooth symmetric tensor $v$, smooth positive metric $g_0$ and $c>0$,

$$
\Pr(v+c f g_*\in\mathcal E)=\Pr(e^{2cf}g_0\in\mathcal E)=0.
$$

The actual cusp neighborhoods may vary with the metric. The result neither rules out escape nor identifies a unique surviving probability. Section 9 gives a necessary condition for a deficit at a prescribed metric. Section 10 constructs escaping quasimodes and a zero-entropy probability limit at the wider $O(h/\log(1/h))$ scale.

## Reproduction

Check the six distributed files before rebuilding. A fresh PDF can have a different timestamp.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

The bibliography is embedded in the source. The verifier uses Python 3.8 or later and the standard library. It checks finite Jacobi and group models, visit decompositions, operator identities, weighted pairs, symbolic entropy costs, tube and cusp identities, exponent margins and the normalization in Section 9. The geometric estimates, propagation bounds, prevalence statement and limiting entropy argument require the analytic proofs in the manuscript.
