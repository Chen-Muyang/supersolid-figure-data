# HFB densities for Figures 2 and S4

The two compressed checkpoints contain the generalized density matrix `rho[k, i, j]`, fractional momenta `kfrac`, reciprocal indices `g`, and primitive and reciprocal lattice vectors `avec` and `bvec`. There are 324 momenta on an 18 × 18 mesh. Each 74 × 74 density matrix contains 37 conduction-electron and 37 valence-electron basis states. Its upper-right block is the interlayer pair amplitude. The accompanying JSON files give the parameters and convergence residuals.

| State | λ | ν | Pair momentum | Figures |
| --- | ---: | ---: | --- | --- |
| SS(K) | 1.5 | 0.79 | K | 2(c–h), S4(a–d) |
| EC(c) | 2.5 | 1.1 | Γ | S4(e–h) |

Both use the factorized double-gate interaction with D/a = 20, d/a = 0.365, rₛ = 20 and mₕ/mₑ = 0.5. The field is expressed in units of the carrier density in one layer.

From the repository root, reconstruct the complex bilocal pair fields and compare them with the Figure S4 arrays.

```sh
python raw/state/reconstruct_fields.py ss-k
python raw/state/reconstruct_fields.py ec-c
```

The computation uses the supplied plotting grid and crystal center. The SS(K) command also checks the electron density, hole density and both complex pair-field Fourier series displayed in Figure 2. Append `--write-bilocal path.npz` to save the computed map.
