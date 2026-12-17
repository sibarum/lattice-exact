# lattice-exact

Lattice fermions in gauge fields, computed in exact arithmetic over ℤ[ζ₁₂], to see and test what
[cott-lean](https://github.com/sibarum/cott-lean)'s `AlgebraicPhysics` proves: the overlap index, level crossings,
conservation in time. It is the hands-on side of that experiment. The proofs stay in cott-lean, so reading them
never needs this repository or the GUI stack it will depend on.

## Status

Only the certificate generator is here so far. The toy itself (an exact core, scenarios run as tests, then a window)
is planned and not started.

## certgen

The programs that found the index certificates checked in cott-lean. Their output is untrusted data: only the
kernel check in cott-lean is trusted, so nothing here needs to be right for a proof to stand.

| File | What it does |
| --- | --- |
| `Cert.java` | 2D: builds `H = γ⁵D_W` at mass −1 on an `L1 × L2` torus over ℤ[ζ₁₂], finds a basis pairwise orthogonal for `H`, and prints the signature; with a name, writes it as a Lean certificate (`Index2DData.lean`) |
| `Tri4.java` | 4D: the same on `L0 × L1 × L2 × L3`, as a triangular certificate in the flat order of `Index4D.flatE`; with a name, writes `<name>_flat.lean` (the vectors as prefixes and `pos`), the form the `Index4D*.lean` certificates use |
| `Elim.java` | 4D: the same `<name>_flat.lean` as `Tri4`, byte for byte, and only that file, by fraction-free elimination on every core: 6 s where `Tri4` takes 214 for `3 4 2 3 1 2 1` (288 vectors) |
| `Index2D.java`, `Index4D.java` | floating-point scans over many lattices and fluxes, used to find which cases hold the index before certifying them; not exact |

The rows of `H` in the 4D certificates come from Lean itself, `tools/IndexRows.lean` in cott-lean.

```bash
cd certgen
javac -d out *.java
java -cp out Cert 3 4 1 1 print cert1        # 2D: L1 L2 k q [print] [name]
java -cp out Tri4 2 3 2 3 2 2 1 cA           # 4D: L0 L1 L2 L3 k kk q [name]
java -cp out Elim 2 3 2 3 2 2 1 cA           # 4D, faster: the same arguments
```

`k` and `kk` are the flux per square in the planes (1, 2) and (3, 4), in units of 30°; `q` is the charge, taken
mod 12 (11 is −1). The links are `links k kk q` of `Index4D.lean`. The 4D generators stop at a vector of norm zero
(`isotropic pivot at j`): `links 2 0 1` does, `links 0 2 1` does not.
