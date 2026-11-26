# Mathematical conventions and corrections

This port follows Graner et al. (2008), Eq. B.13:
`(a ⊗ b)[i,j] = a[i]*b[j]`. For conserved links, Eq. C.7 therefore gives
`C[i,j] = <l[i]*dl[j]/dt>`. The component matrix printed in C.9 appears transposed.
C.7 and the affine derivation in Eqs. 28–30 agree: with conventional Jacobian
`L[i,j] = ∂v[i]/∂x[j]`, `dl/dt = L*l`, so `C = M*L'` and `M⁻¹*C = L'`.
Python computes `dl*l'`, failing this identity for anisotropic M. Julia uses
`l*dl'`. B is unchanged, but W, V, and Omega can change. Tests use anisotropic
M and nonsymmetric L to detect transposes that isotropic tests would miss.

Python's combined `statistical_relative_deformations` computes
`(-M⁻¹*T + (M⁻¹*T)')/4`, an antisymmetric matrix with zero diagonal. Eq. 20
requires the symmetric negative sum `-(M⁻¹*T + T*M⁻¹)/4`. Every Julia entry point
uses the same definition and shares one inverse when computing all rates.
The Python fallback also assumes a singular symmetric matrix must be zero;
a rank-one texture is a counterexample. Julia uses a spectral pseudoinverse
or raises, according to an explicit policy.

## Finite-time cell weights

For one sample fraction along a conserved link, w0 and w1 are the indicators
of a particular grid cell at the two times. Set

```
lmid = (l0 + l1)/2
dl = (l1 - l0)/dt
m0 = l0*l0'
m1 = l1*l1'
wmid = (w0 + w1)/2
mmid = (m0 + m1)/2
```

Two exact algebraic identities are

```
(m1 - m0)/dt = lmid*dl' + dl*lmid'
(w1*m1 - w0*m0)/dt = wmid*(m1-m0)/dt + (w1-w0)*mmid/dt
```

The first is C.2 at the recommended midpoint choice ξ=0. The second is the
finite-time product rule for C.1–C.4. Its first term supplies geometrical change:
a crossing sample contributes half to each cell. Its second term supplies
transport: subtract mmid/dt at the departing cell and add it at the arriving
cell. Transport uses the average of the two textures, rather than the texture
of the average link.

Add appearing textures at time 1 and disappearing textures at time 0 (C.11):

```
(S1-S0)/dt = B_extensive + T_extensive + transport_extensive
```

All quantities use the same sampling fractions. This balance holds when a
sample enters/exits the whole grid and with site births/deaths. A link entering
a cell is transport, rather than a topological event. The API returns incoming
transport (a rank-two rate), rather than the rank-three flux J.

Intensive rates divide by `(count0+count1)/2`. M is the pooled endpoint sum
divided by the pooled count. A finite difference of intensive M also contains
the change in its denominator. Tests assert the extensive identity per cell,
including empty cells, on regular, irregular, and polar grids.

## Strain and unresolved cells

Eq. 14 is the difference of two matrix logarithms. For noncommuting textures,
it is not the logarithm of `M/reference`. Julia diagonalizes each symmetric
positive definite texture separately. Averaging precedes this nonlinear step.

The paper assumes enough independent link directions that M is invertible.
Experimental bins can violate this. The default spectral pseudoinverse reports
only resolved directions and assigns zero to unresolved ones; it cannot recover
unmeasured strain. Use `singular=:error` when full resolution is required.
Logarithmic strain remains undefined for unresolved textures; high-level analysis
marks these cells NaN.

## Other Python corrections

- Link identity compares endpoint ID pairs, never flattened IDs.
- Conserved links have corresponding, consistently oriented indices in both frames.
- Birth/death links use original networks; retriangulating only shared sites
  could invent rearrangements or discard real ones.
- All rates require a positive finite dt, also forwarded by combined calculations.
- Endpoint texture sums and counts are pooled consistently instead of using
  only the first frame for rate normalization.
- Empty networks and zero fields have defined shapes and plot cleanly.
- The 3D reference fixture's SciPy Voronoi output omits four unbounded hull
  facets incident on single tetrahedra. Julia includes them. Independent
  linear-programming witnesses certify the missing adjacencies: each witness
  is equally close to both linked sites and strictly farther from every other
  site. The fixture also agrees with SciPy's Delaunay edge set.
