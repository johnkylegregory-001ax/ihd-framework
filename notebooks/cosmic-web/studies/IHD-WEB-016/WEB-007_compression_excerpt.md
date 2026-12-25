## 3. Test the native inverse spectrum under compression

Assume positive occupation weights, fixed fractions in comoving momentum cells, isotropic compression, and fixed M. Physical number density is n, and carrier momenta scale as p proportional to n^(1/3). The energy density is

$$\mathcal E(n)=n\langle\hbar\omega[p(n)]\rangle.$$

The brackets average over the fixed occupation fractions. The WEB-006 barotropic test then gives

$$P=n\mathcal E'-\mathcal E=\frac n3\langle\hbar p\omega'\rangle,$$
$$w=\frac{\langle p\omega'\rangle}{3\langle\omega\rangle},\qquad
q_{\rm comp}\equiv\frac{dP}{d\mathcal E}
=\frac{\langle p^2\omega''+4p\omega'\rangle}
{3\langle3\omega+p\omega'\rangle}.$$

q_comp equals c_s²/c² only if the assumed barotropic closure is valid. Otherwise it is a specified isotropic compression derivative, not a complete kinetic dispersion relation.

Let x=p/M and s=d ln omega/d ln p=(x^4−1)/(x^4+1). Define energy-weighted moments m1=<s>_E and m2=<s²>_E. Since ds/d ln p=2(1−s²),

$$\boxed{w=\frac{m_1}{3},\qquad
q_{\rm comp}=\frac{2-m_2+3m_1}{3(3+m_1)}.}$$

At zero mean pressure m1=0 and 0<=m2<=1, so

$$\boxed{\frac19\le q_{\rm comp}\le\frac29\quad(P=0).}$$

The lower bound is approached by energy-weighted mixtures near the extreme slopes. Finite carrier support generally makes it strict. At the spectral minimum x=1, the group velocity and pressure vanish, but m2=0 and q_comp=2/9. Compression moves the occupied modes away from the minimum; its curvature creates a restoring stress. Small group velocity is therefore insufficient for a cold compressible medium.

For a single isotropic shell,

$$q_{\rm comp}(x)=\frac{2x^8+3x^4-1}{3(x^4+1)(2x^4+1)}.$$

It tends to −1/3 in the infrared and +1/3 in the ultraviolet. The zero of this derivative occurs at x=[(sqrt(17)−3)/4]^(1/4), where w is approximately −0.187, not zero. The negative derivative signals instability of the assumed barotropic closure, not an instability proved for the original internal accessibility operator.

As a scale comparison only, WEB-005's conditional constant-sound-speed benchmark was q*=4.82865149e−7 at external k=0.1 Mpc−1. Even 1/9 is about 230,000 times that value. This is not a new observational bound or a new lensing integration: the present energy law also changes the background and generally the stress closure. It does show that the frozen conserved-gas interpretation cannot inherit the previous cold-fluid success.

Holding physical p fixed while increasing n would instead make this test energy linear in n. That requires a different transport/compression law; it cannot be assumed without identifying the momentum exchange and its stress.

