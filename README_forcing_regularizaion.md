### Forcing and regularization

Previously, the model also supported the forcing scheme of Guo et al. (2002) for representing turbine forces. However, combining the Guo scheme with regularization requires special care to ensure consistency between the forcing and collision operators.

Let $\mathbf{u}$ be the velocity obtained from the first moment of the distribution functions before the forcing correction, and let $\mathbf{u}^{\ast}=\mathbf{u}+\Delta\mathbf{u}$ denote the forcing-adjusted velocity. Computing the non-equilibrium distribution using the forcing-adjusted velocity introduces a nonzero first-order Hermite moment:

$$
\sum_i \mathbf{c}_i
\left[f_i-f_i^{\mathrm{eq}}(\mathbf{u}+\Delta\mathbf{u})\right]
=-\rho\Delta\mathbf{u}.
$$

Standard regularization, which in this implementation retains the second- and third-order non-equilibrium moments, removes this contribution and thereby alters the momentum transfer associated with the forcing.

To avoid this problem, regularization must be performed before introducing the forcing-adjusted velocity. The computational sequence is then:

**1.** Compute the equilibrium distribution $f^{\mathrm{eq}}(\mathbf{u})$.

**2.** Regularize the non-equilibrium distribution and reconstruct the distribution functions:

$$
f^{R}=f^{\mathrm{eq}}(\mathbf{u})
+R\left[f-f^{\mathrm{eq}}(\mathbf{u})\right].
$$

**3.** Compute the forcing-adjusted velocity $\mathbf{u}^{\ast}=\mathbf{u}+\Delta\mathbf{u}$ and the forcing distribution $df$.

**4.** Recompute the equilibrium $f^{\mathrm{eq}}(\mathbf{u}^{\ast})$ and the non-equilibrium distributions,

$$
f^{\mathrm{neq},\ast}
=f^{R}-f^{\mathrm{eq}}(\mathbf{u}^{\ast}),
$$

for use in the collision operator and Vreman turbulence closure.

This implementation requires two equilibrium evaluations and additional reconstruction of the distribution functions, making it computationally more expensive than the current forcing formulation. Although the additional computations could be restricted to cells affected by turbine forces, the Guo scheme is currently not used.
