# IHD-SPR-003 — Local parent diagnostic and spectral normalization

**9 December 2026. Finite task: test a local two-field realization of the SPR-002 spatial scalar and derive its complete spectral response.**

The result is constructive but conditional. A stable local model produces a positive inverse-momentum correction in its upper dispersion branch, and its full response has finite propagation. It does not reproduce the complete SPR-002 operator: an additional mass term and a second branch remain, and its spatial curvature vertex differs at finite momentum transfer. An exact match is algebraically impossible within the specific two-field class tested here. This is not an exclusion of IHD or of all local parent theories.

The model fixes canonical spectral weights once its parameters are supplied. It does not fix the occupations, the renormalized Gamma Energy Floor, or the IHD NETP. No observational data or frozen cosmography constants were fitted or altered.

## 1. The test action and its assumptions

Work on a prescribed flat, frozen background with $c=\hbar=1$. Consider two real local fields:

$$\mathcal L=\tfrac12\dot Q^2+\tfrac12\dot X^2
-\tfrac12|\nabla Q|^2-\tfrac12v^2|\nabla X|^2
-\tfrac12m_Q^2Q^2-\tfrac12m_X^2X^2-gQX.$$

Both kinetic terms have positive sign; $0<v<1$. The interaction is local and $g$ has dimensions of squared frequency. The second propagation speed selects a preferred frame. This is a diagnostic matter model, not a derivation of the IHD clock or gravitational action.

For momentum magnitude $k$, the squared-frequency matrix is

$$K(k)=\begin{pmatrix}a&g\\g&b\end{pmatrix},\qquad
a=k^2+m_Q^2,\quad b=v^2k^2+m_X^2.$$

The Hamiltonian is positive for all real $k$ if

$$m_Q^2>0,\qquad m_X^2>0,\qquad m_Q^2m_X^2>g^2.$$

These conditions suffice because adding the positive spatial-gradient matrix preserves positivity. They imply real positive normal frequencies and a stable frozen-background initial-value problem.

The numerical example uses $m_Q^2=m_X^2=2$, $v=0.5$, and $W=0.7(0.7)^2+4(0.7)^4=1.3034$, inherited only as a scaled benchmark from SPR-002. Set $d=1-v^2=0.75$ and $g=\sqrt{dW}=0.9887112824$. The minimum squared frequency is $1.0112887176$. None of these values is a measured physical parameter.

## 2. Dispersion: the inverse term and the obstruction

Solving $\det(K-\lambda I)=0$ gives

$$\lambda_\pm=\omega_\pm^2=\frac{a+b\pm\sqrt{(a-b)^2+4g^2}}2.$$

Writing $\Delta=a-b=dk^2+m_Q^2-m_X^2$, the upper root for $\Delta\gg g$ is

$$\lambda_+=k^2+m_Q^2+\frac{g^2}{\Delta}-\frac{g^4}{\Delta^3}
+O(g^6/\Delta^5).$$

Consequently,

$$\boxed{\lambda_+=k^2+m_Q^2+\frac{W}{k^2}+O(k^{-4}),
\qquad W=\frac{g^2}{1-v^2}.}$$

For equal masses, the $k^{-4}$ term vanishes and the next correction is $-g^4/(d^3k^6)$. Thus positive level repulsion gives precisely the desired sign for the asymptotic inverse term. This differs from eliminating a healthy auxiliary field statically, which subtracts $g^2/b$ from the static stiffness.

The extra mass term cannot be silently subtracted from the physical dispersion. Setting $m_Q^2=0$ while keeping nonzero $g$ makes the mass determinant negative. In the example the lower squared frequency at $k=0$ becomes $-0.406253889$, an instability. In the controlled regime $dk^2\gg m_Q^2+m_X^2$, stability also gives

$$\frac{m_Q^2}{W/k^2}=\frac{m_Q^2dk^2}{g^2}
>\frac{dk^2}{m_X^2}\gg1.$$

In this regime the mass contribution exceeds the inverse correction. At $k=10$ the ratio is 153.445. Comparing only the small inverse piece after removing the mass term would overstate agreement with the original dispersion.

There is an exact obstruction in this class. Set $u=k^2$, $A=m_Q^2$, $B=m_X^2$ and substitute the desired root $\lambda=u+W/u$ into the characteristic polynomial. Multiplying by $u^2$ gives

$$-Ad\,u^3+(AB+dW-g^2)u^2-W(A+B)u+W^2.$$

For equality on any open momentum interval this polynomial must vanish identically. Its constant coefficient is $W^2$, so this is impossible for $W>0$. This proof assumes exactly the canonical two-field action above with constant masses, constant mixing and two gradient speeds. Derivative mixing, constraints, additional fields, nonlocal maps and other constructions are outside its scope.

More generally, a finite matrix eigenvalue problem with a nonsingular canonical kinetic matrix and spatial coefficients continuous at $k=0$ has bounded eigenvalues near zero. It cannot reproduce a branch diverging as $W/k^2$ all the way to the infrared. A singular constraint reduction or a restricted effective regime changes those assumptions and must be analyzed separately.

## 3. Exact elimination produces memory and initial-state dependence

The field equations are

$$\ddot Q+aQ+gX=J_Q,\qquad \ddot X+bX+gQ=0.$$

At fixed $k$, solve the second equation with its actual initial data:

$$X(t)=X_{\rm hom}(t)-g\int_0^t
\frac{\sin[\sqrt b(t-s)]}{\sqrt b}Q(s)\,ds.$$

Substitution yields

$$\ddot Q+aQ-g^2\int_0^t
\frac{\sin[\sqrt b(t-s)]}{\sqrt b}Q(s)\,ds
=J_Q-gX_{\rm hom}(t).$$

This is an exact retarded memory equation for this model. It contains both a kernel and an initial-data source. Dropping $X_{\rm hom}$ without a state prescription discards part of the initial-value problem. In position space the mediator Green function also has its finite spatial cone; the displayed integral is the Fourier-space form.

In frequency space, with the retarded prescription $z=(\omega+i0)^2$, the effective inverse response is

$$D_{\rm eff}=a-z-\frac{g^2}{b-z}.$$

Its static correction is negative. On the upper dynamical pole, $z>b$, the same frequency-dependent term raises the upper root. Static elimination and dynamical mode projection therefore answer different questions. The numerical reconstruction of $X$ from its homogeneous solution and memory integral agrees with independent coupled evolution to $6.20\times10^{-13}$ absolute error.

## 4. Finite propagation requires the complete response

For constant coefficients the local energy density and flux are

$$e=\tfrac12\left[\dot Q^2+\dot X^2+|\nabla Q|^2+v^2|\nabla X|^2
+m_Q^2Q^2+m_X^2X^2+2gQX\right],$$
$$\mathbf S=-\dot Q\nabla Q-v^2\dot X\nabla X.$$

Direct substitution of the equations gives $\partial_te+\nabla\cdot\mathbf S=0$. The positive mass matrix and $v\le1$ imply $e\ge0$ and $|\mathbf S|\le e$. Integrating this inequality outside a cone expanding at speed 1 proves finite domain of dependence for compact initial data. This is a continuum energy argument; it does not infer causality from group velocity alone.

We also evolve a smooth compact initial $Q$ bump of radius 1, with $X=\dot Q=\dot X=0$, on a periodic interval of length 32. At $t=0.8$ the continuum support lies within $|x|\le1.8$, well before any periodic wraparound. The upper and lower projected contributions each have tails outside that cone, but their sum cancels.

At 8192 grid points, the maximum tested exterior $Q$ amplitude is $4.18\times10^{-15}$, while each branch contribution reaches approximately $0.03977$. The exterior $X$ amplitude is $3.47\times10^{-17}$. A scalar evolved with the upper frequency alone and unit weight has an exterior amplitude of $0.01887$ in the same diagnostic.

The projected upper/lower pieces individually have nonlocal initial profiles; they must not be described as independently prepared compact local perturbations. Their sum has the stated compact initial data. Both positive and negative frequencies are included through cosines throughout this test.

The initial 2048-point grid left $3.21\times10^{-8}$ exterior leakage and failed the chosen tolerance. Refinement to 4096 reduced it to $6.68\times10^{-11}$, and 8192 reduced it to roundoff-scale. Energy drift at the final resolution is $2.22\times10^{-16}$. The convergence supports the analytic energy argument rather than replacing it.

This model supplies a concrete example of why full response structure matters. The broader literature likewise emphasizes branch cancellation and the inadequacy of individual dispersion relations as causality tests [1]. We have not established the covariant stability assumptions of that paper for a complete dynamical IHD clock theory; the result here follows from the explicit preferred-frame local energy estimate.

## 5. Spectral weights and normalization

The response of local $Q$ to a source coupled to $Q$ is

$$\chi_{QQ}(\omega,k)=\frac{b-z}{(a-z)(b-z)-g^2}
=\frac{Z_+}{\lambda_+-z}+\frac{Z_-}{\lambda_--z},$$
$$\boxed{Z_\pm=\frac12\left(1\pm\frac{a-b}{\sqrt{(a-b)^2+4g^2}}\right).}$$

The positive weights satisfy

$$Z_++Z_-=1,\qquad Z_+\lambda_++Z_-\lambda_-=a.$$

The first identity fixes the equal-time canonical response: $\partial_t\chi_{QQ}(0^+,k)=1$. A single retained pole with weight 1 generally has the wrong normalization. Near a pole its effective kinetic coefficient is $1/Z_\pm$, rather than automatically 1.

For a stationary Gaussian state diagonal in the normal modes, and Fourier convention $S(\omega)=\int dt\,e^{i\omega t}C(t)$, the symmetrized coordinate PSD is

$$S^{\rm sym}_{QQ}(\omega,k)=\pi\hbar\sum_{r=\pm}
\frac{Z_r(n_r+1/2)}{\omega_r}
[\delta(\omega-\omega_r)+\delta(\omega+\omega_r)].$$

Its integral divided by $2\pi$ gives $\langle Q^2\rangle$. At $k=1.3$, the weights are $Z_+=0.7698212$ and $Z_-=0.2301788$. The full ground-state covariance satisfies the quantum uncertainty bound to numerical roundoff. The reduced $Q$ covariance determinant is 0.2573677, above $\hbar^2/4=0.25$, reflecting that local $Q$ is mixed with $X$ even in the normal-mode vacuum.

The total canonical energy counts two normal oscillators per wavevector:

$$\epsilon_{\rm parent}=\int\frac{d^3k}{(2\pi)^3}\sum_{r=\pm}
\hbar\omega_r(k)(n_r(k)+1/2).$$

The weights $Z_r$ enter a $Q$ observable; they do not delete the second oscillator from total energy. For the explicitly chosen occupations $n_+=n_-=A\exp(-k^2)$, the finite vacuum-excess energy is $0.07468657A$ in scaled units. Both $A=1$ and $A=2$ are stationary states on this frozen background. Thus spectral sum rules and stationarity here do not determine the occupation amplitude.

This PSD is a coordinate PSD of the test fields. It has not been identified with the microscopic IHD accessibility PSD or NETP. The vacuum terms still require a physical renormalization prescription; a static stationary state is also not evidence for a constant density under cosmological expansion. Stress expectation values and fluctuation kernels must be distinguished in any eventual gravitational construction [2].

## 6. Spatial coupling: a further matching test

Matching a dispersion branch is insufficient to match response to inhomogeneous geometry. To demonstrate this, conditionally promote the local mixing according to $g(\Xi)^2=dW(\Xi)$, keep masses fixed, and use the same spatial operator $U$ in both diagonal gradient terms. This is another test assumption, not a derived IHD law.

Let $r_+(p)=(c_p,s_p)^T$ be the normalized upper eigenvector, with $c_p=\sqrt{Z_+(p)}$, $s_p=\sqrt{Z_-(p)}$ for positive mixing. The projected first variation is

$$\delta K^{++}_{pq}=(c_pc_q+v^2s_ps_q)\delta U_{pq}
+(c_ps_q+s_pc_q)\frac{dW_\Xi}{2g}\delta\Xi_{pq}.$$

This is the upper-to-upper matrix element in the unperturbed normal basis. A complete response also includes lower and interbranch transitions, source rotations, and metric contacts. No complete stress tensor is inferred from this matrix element alone.

For equal masses and large momenta $u_p=p^2,u_q=q^2$, the curvature coefficient becomes

$$C^{\Xi,++}_{pq}\simeq\frac{W_\Xi}{2}\left(\frac1{u_p}+\frac1{u_q}\right).$$

SPR-002 instead has $C^{\Xi}_{pq}=W_\Xi/\sqrt{u_pu_q}$. Their leading difference is

$$\boxed{C^{\Xi,++}_{pq}-C^{\Xi}_{pq}
\simeq\frac{W_\Xi}{2}\left(\frac1{\sqrt{u_p}}-\frac1{\sqrt{u_q}}\right)^2.}$$

The leading difference in the $\delta U$ coefficient is

$$-\frac{g^2}{2d^2}\left(\frac1{u_p}-\frac1{u_q}\right)^2.$$

Both differences vanish at equal mode magnitudes to this order. They are small for sufficiently soft momentum transfer. For fixed ratio $q/p=2$ in the large-momentum limit, however, the ratio of curvature vertices is $(q/p+p/q)/2=1.25$. Numerically, the relative difference is 24.9708% at $(p,q)=(10,20)$ and 24.999997% at $(100,200)$. These are relative differences of a small coupling coefficient, not measured lensing residuals.

The diagonal eigenvalue derivative agrees with a direct finite difference. The finite-transfer mismatch is therefore an additional structural result: even an asymptotically matching frequency does not uniquely specify the spatial source vertex.

## 7. What closes and what remains open

| Question | Outcome in this finite task |
|---|---|
| Can a healthy local model generate a positive inverse-momentum correction? | Yes, asymptotically in the upper branch. |
| Is the full frozen model stable and finite-propagating? | Yes, under the stated positive-mass conditions and with both fields retained. |
| Does it exactly recover the SPR-002 dispersion? | No; the polynomial obstruction applies to this action class. |
| Does its curvature vertex automatically match? | No; the explicit projected comparison differs at finite momentum transfer. |
| Are canonical response weights determined? | Yes, by the residues and their sum rules. |
| Is the physical Gamma Energy Floor normalized? | No; microscopic state/PSD, identification with NETP, and renormalization remain open. |
| Are the dynamical clock, metric constraints, slip and lensing prediction solved? | No. |

The appropriate next construction must specify whether the recorded spectral coordinate is a physical momentum or an internal variable. If physical, a viable parent must recover the relevant response—including its extra branches, initial-state terms and source vertices—in a stated regime. If internal, a spatial transfer map must be derived and tested instead of equating the two coordinates. The present calculation does not justify choosing that interpretation by convenience.

If $g$ or the masses depend on an evolving background, the matter energy equation acquires explicit exchange terms such as $\dot g\,QX$. A clock/geometry sector must account for that exchange before claiming a conserved gravitational source. Extending the constant-coefficient action by simply replacing $g$ with a function of expansion does not complete this step.

No lensing fit is performed here. Image-level constraints should follow a defined physical source, not select missing normalization parameters by matching the desired cosmology.

## 8. Reproducibility and references

The package contains Python source, an executed notebook, four standalone PNGs, numerical arrays and a source provenance manifest. All 29 named checks pass after the documented grid refinement. Passing checks validate the equations of this test model, including checks that confirm its failure to match the target; they are not 29 confirmations of IHD.

Run `OPENBLAS_NUM_THREADS=1 python3 run_analysis.py` from the extracted directory. `build_notebook.py` executes the notebook in-process and captures real outputs. No network is needed. Exact software versions are recorded with the notebook results.

The previous derivation and result snapshot are copied into `inputs` with SHA256 hashes. Source: [IHD-SPR-002_Derivation.md](https://chatgpt.com/library?file_id=libfile_6139292946c88191b5c053c98d42ae64&account_id=personal).

1. Gavassino, Disconzi and Noronha, *Dispersion relations alone cannot guarantee causality*, Physical Review Letters 132, 162301 (2024). [Full text](https://arxiv.org/html/2307.05987v2). Used as background for analyzing full propagation; the explicit model, energy estimate and matching calculations here are separate derivations.
2. Hu and Verdaguer, *Stochastic Gravity: Theory and Applications*, Living Reviews in Relativity 11, 3 (2008). [Paper](https://arxiv.org/abs/0802.0658). Background on stress and fluctuation quantities, not evidence that the test-field PSD is IHD's microscopic PSD.
