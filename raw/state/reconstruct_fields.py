"""Reconstruct Fig. S4 fields and check the displayed Fourier components in Fig. 2."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def relative_error(values, reference, align_phase=False):
    phase = 1
    if align_phase:
        phase = np.exp(1j * np.angle(np.vdot(values, reference)))
    delta = values * phase - reference
    return dict(relative_l2=float(np.linalg.norm(delta) / np.linalg.norm(reference)),
                max_absolute=float(np.max(abs(delta))), gauge_angle=float(np.angle(phase)))


def verify(state, record, public, uniform=False, write_bilocal=None):
    archive = json.loads(record.read_text())
    cfg = archive["parameters"]
    if (cfg["gate_geometry"], cfg["gate_a0"] / cfg["rs"], cfg["exchange_quadrature"]) != ("factorized", 20., "hex_cell"):
        raise ValueError("Checkpoint parameters differ from the requested model")
    bilocal_dir = public / "SM/FigS4_bilocal_pairing/data"
    target_file = bilocal_dir / ("pEC_bilocal.npz" if uniform else "KSS_bilocal.npz")
    with np.load(target_file) as bil:
        axis, ref_field, midpoint = bil["axis_over_a"], bil["F_over_n"], bil["center_over_a"]
        for key in ("nu", "lbd", "mass_h_over_e", "distance_a"):
            np.testing.assert_allclose(cfg[key], bil[key], atol=1e-13, rtol=0)
    with np.load(state) as arr:
        rho, g, b, kfrac = [arr[k] for k in ("rho", "g", "bvec", "kfrac")]
        if "k" in arr:
            np.testing.assert_allclose(arr["k"], kfrac @ b, atol=1e-12)
    nk, ng, mesh = len(kfrac), len(g), cfg["mesh"]
    q = np.array([cfg["pair_qx"], cfg["pair_qy"]])
    split = cfg["pair_split"]
    p = (kfrac[:, None, :] + g[None, :, :]) @ b + split * q
    z = cfg["lbd"] * (p[..., 0] + 1j*p[..., 1])
    spinor = np.stack([np.ones_like(z), z], axis=-1) / np.sqrt(1+abs(z)**2)[..., None]
    diff_g = g[:, None] - g[None, :]
    kappa = rho[:, :ng, ng:]
    denom = cfg["nu"] * nk
    # Eq. (sm_bilocal). Collect matrix elements with identical relative momentum,
    # then evaluate the finite series on the complete published Cartesian grid.
    mesh_ids = np.rint(mesh*kfrac).astype(int)
    np.testing.assert_allclose(mesh_ids, mesh*kfrac, atol=1e-12)
    sums = 2*mesh_ids[:, None, None, :] + mesh*(g[:, None] + g[None, :])
    freqs, idx = np.unique(sums.reshape(-1, 2), axis=0, return_inverse=True)
    p_rel = freqs @ b / (2*mesh) + (split-.5)*q
    phase = np.exp(1j*((q+diff_g@b) @ midpoint))
    ux, px, ix = np.unique(p_rel[:, 0].round(10), return_index=True, return_inverse=True)
    uy, py, iy = np.unique(p_rel[:, 1].round(10), return_index=True, return_inverse=True)
    ex = np.exp(1j*np.outer(axis, p_rel[px, 0]))
    ey = np.exp(1j*np.outer(axis, p_rel[py, 1]))
    field = []
    for a in range(2):
        weights = (kappa * phase[None] * spinor[:, :, a, None]).ravel()
        coeff = np.bincount(idx.ravel(), weights=weights.real) + 1j*np.bincount(idx.ravel(), weights=weights.imag)
        grid = np.zeros((len(uy),len(ux)), complex)
        np.add.at(grid, (iy,ix), coeff/denom)
        field.append(ey @ grid @ ex.T)
    field = np.asarray(field)
    mid = np.argmin(abs(axis))
    field *= np.exp(-1j*np.angle(field[1,mid,mid]))
    if write_bilocal:
        np.savez_compressed(write_bilocal, axis_over_a=axis, F_over_n=field, center_over_a=midpoint,
                            **{k:cfg[k] for k in ("lbd","mass_h_over_e","distance_a","nu")})
    report = dict(state_sha256=hashlib.sha256(state.read_bytes()).hexdigest(),
                  record=record.name,
                  bilocal_sha256=hashlib.sha256(target_file.read_bytes()).hexdigest(),
                  parameters=cfg, shape=list(ref_field.shape),
                  bilocal=relative_error(field, ref_field, align_phase=True),
                  max_component_amplitude_ratio=float(abs(field[0]).max()/abs(field[1]).max()),
                  reference_max_component_amplitude_ratio=float(abs(ref_field[0]).max()/abs(ref_field[1]).max()))
    if uniform:
        return report
    target_file = public / "main/Fig2_texture/data/realspace_fourier_coefficients_fk.npz"
    with np.load(target_file) as data:
        electron, hole, pair = [], [], []
        for r in data["reciprocal_indices"]:
            i, j = np.where((diff_g == r).all(axis=-1))
            overlap = (spinor[:,i,:]*spinor[:,j,:].conj()).sum(axis=-1)
            electron.append((overlap*rho[:,i,j]).sum()/denom)
            hole.append(((i==j)[None]-rho[:,ng+i,ng+j]).sum()/denom)
            pair.append(np.einsum("kia,ki->a",spinor[:,i,:],kappa[:,i,j])/denom)
        report["fig2_coefficient_sha256"] = hashlib.sha256(target_file.read_bytes()).hexdigest()
        raw = np.r_[np.asarray(electron)[None,:], np.asarray(hole)[None,:], np.asarray(pair).T]
        reference = np.r_[data["density_coefficients"], data["pair_coefficients"]]
        # Each saved coefficient is in the original coordinate system. Align each
        # crystal by its first two Bragg phases when the stored origins differ.
        ids = [np.nonzero((data["reciprocal_indices"] == r).all(axis=1))[0][0] for r in ((1,0),(0,1))]
        dfrac = np.angle(reference[0,ids] * raw[0,ids].conj()) / (2*np.pi)
        shift = np.exp(2j*np.pi*data["reciprocal_indices"]@dfrac)
        raw *= shift[None,:]
        report["fig2_alignment_fractional_translation"] = dfrac.tolist()
        report["fig2_coefficients"] = dict(electron=relative_error(raw[0],reference[0]),
                                         hole=relative_error(raw[1],reference[1]),
                                         pair=relative_error(raw[2:],reference[2:],align_phase=True))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("state", choices=["ss-k", "ec-c"])
    parser.add_argument("--write-bilocal", type=Path, help="Save the computed complex map at this path.")
    args = parser.parse_args()
    folder = Path(__file__).resolve().parent
    uniform = args.state == "ec-c"
    name = "ec_c_factorized_N18G37" if uniform else "ss_k_factorized_N18G37"
    result = verify(folder / (name + ".npz"), folder / (name + ".json"),
                    folder.parent.parent, uniform, args.write_bilocal)
    comparisons = [result["bilocal"], *result.get("fig2_coefficients", {}).values()]
    if any(value["relative_l2"] > 1.e-9 for value in comparisons):
        raise ValueError(f"Fourier reconstruction disagrees with the supplied data: {comparisons}")
    print(json.dumps(result, indent=2))
