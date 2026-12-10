# Numerical inputs for phase, response and convergence figures

The screened calculations use D/a = 20 and rₛᵉ = 20. Their momentum-dependent interaction is proportional to tanh(qD)/q within a layer and exp(−qd)tanh(qD)/q between layers. Energies in Ry are per electron–hole pair unless identified as an excitation or Hessian eigenvalue.

| File | Use |
|---|---|
| `static/candidates.csv` | 3,591 eligible screened HFB results for the 287 Fig. 1 coordinates. Each row contains a phase, filling, pair momentum components in 1/a, energy, and an archive record identifier. The minimum in each cell also supplies the independent grid brackets in Fig. S2. |
| `criterion/F3_HFB_primary.csv` | Matched normal-reference and paired energies for 14 layer separations. Fig. 3 and the mass-0.5 slice of Fig. S2 fit the secants (E_SS − E_dWC)/x as x approaches zero. The fit is quadratic for d/a < 0.5 and linear at the largest two separations. |
| `criterion/S2_K_poles.csv` | Chemical potential, removal energy, normal reference energy and numerical residual at all 36 Fig. S2 parameter points. The chemical potential uses the 0.0005 relative-density step. |
| `criterion/S2_dilute_HFB_states.csv` | Relaxed energies, coherence and SCF residuals at vacancy fractions 0.0025, 0.005 and 0.01 for the other 32 Fig. S2 parameter points. |
| `response/p035_twist_energies.csv` | Nine relaxed HFB energies used to reconstruct the screened stiffness in Fig. S1(c). Integer offsets are in units of 0.02/a. The tensor is the central finite-difference energy Hessian divided by π. |
| `response/p035_hessian_witness.json` | Signed Rayleigh quotient and convergence residual for the screened negative direction at mesh index (3,0) used in Fig. S1(a). |
| `convergence/S8d_native_energies.csv` | Five SS–dWC energy pairs for the mesh and basis convergence comparison in Fig. S8(d). |

`observables.py` evaluates the phase rankings, slope fits and zero crossings directly from these tables. The Fig. S1 directory contains the screened coherence, stiffness, Hessian classifications and branch energies at the manuscript's displayed fillings. The p035 files above provide the underlying twist energies and signed Hessian witness for that cell.
