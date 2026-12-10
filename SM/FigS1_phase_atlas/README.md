# Fig. S1. Phase atlas

All eight panels use measurements from the factorized double-gate interaction. The intralayer kernel is proportional to tanh(qD)/q and the interlayer attraction contains the additional factor exp(−qd), with D/a = 20. The maps use the same 287 coordinates, displayed phase labels and target fillings as the manuscript. The 60 displayed supersolid branches comprise 53 SS(K) and seven SS(Γ) states.

| Panels | Input in `data/` | Quantity |
| --- | --- | --- |
| (a,e) | `phase_diagram_points.csv`, `ss_tdhfb_stability.csv` | Displayed phase and energetic Hessian on Γ–M–K–Γ for the displayed SS branch. |
| (b,f) | `phase_diagram_points.csv` | Squared global coherence of the measured state at the indicated filling. |
| (c,g) | `ss_stiffness.csv` | Mean eigenvalue of the relaxed counterflow stiffness tensor, in mRy. As in the manuscript, fill shows the magnitude and diagonal hatching marks a negative mean. |
| (d,h) | `ss_branch_energies.csv` | Signed energy margin in mRy per pair, 1000 × [min(E_normal, E_EC) − E_SS], using the displayed SS branch and the lowest sampled normal and EC competitors. The record IDs refer to `raw/phase/static/candidates.csv`. |

In (a,e), diagonal hatching marks measured negative Hessian directions at ss_p029, ss_p034, ss_p035 and ss_p039. The stability table gives the momentum indices in units of 1/18 of the reciprocal basis and the signed physical Rayleigh quotient for each witness. For the remaining 56 displayed SS states, the projected Γ check and every sampled finite momentum gave positive curvature. The tensors in (c,g) use a twist step of 0.02/a and a half split of the pair momentum. Only ss_p035 has negative mean stiffness.

The phase maps follow the manuscript branch assignment even where another screened candidate has lower energy. At ss_p035 and ss_p039 the finite-momentum EC wins over the displayed SS(K) state, giving signed margins of −0.377167 and −0.131071 mRy per pair. The logarithmic energy scale groups all values at or below 0.001 mRy into its lightest color and saturates at 1 mRy.
