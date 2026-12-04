#!/usr/bin/env python3
"""Export exact momentum-resolved exciton and interband maps from a saved SHG archive.

No BSE/Floquet calculation is run. The output is one compressed NPZ, a small
numerical-closure CSV and a provenance JSON. Replotting needs only that NPZ.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import io
import json
import re
from pathlib import Path
import zipfile
import numpy as np

def discover_calcs(archive):
    def labels(folder):
        return {m.group(1) for name in archive.namelist()
                if (m := re.search(rf"/{folder}/(FLQ_\d+)\.npz$", name))}
    native, extensions = labels("per_frequency"), labels("extensions")
    if not native or native != extensions:
        raise ValueError(f"Unmatched frequency archives: native only={sorted(native-extensions)}, extension only={sorted(extensions-native)}")
    return sorted(native, key=lambda s: int(s.split("_")[-1]))


def read_member(archive, suffix, *, json_file=False):
    members = [name for name in archive.namelist() if name.endswith(suffix)]
    if len(members) != 1:
        raise ValueError(f"Expected one archive member ending {suffix!r}; found {members}")
    raw = archive.read(members[0])
    if json_file:
        return json.loads(raw)
    with np.load(io.BytesIO(raw), allow_pickle=False) as loaded:
        return {key: loaded[key] for key in loaded.files}


def relative_error(value, reference):
    return float(np.linalg.norm(value - reference) / max(np.linalg.norm(reference), 1e-300))


def sum_by_k(values, k_index, nk):
    """Sum the last axis; never assume transition-table ordering."""
    result = np.zeros(values.shape[:-1] + (nk,), dtype=values.dtype)
    for k in range(nk):
        result[..., k] = values[..., k_index == k].sum(axis=-1)
    return result


def export(archive_path: Path, output: Path, calcs: list[str] | None):
    output.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(archive_path) as archive:
        available = discover_calcs(archive)
        calcs = calcs or available
        if len(set(calcs)) != len(calcs) or not set(calcs) <= set(available):
            raise ValueError(f"Invalid selection: {calcs}; available: {available}")
        basis = read_member(archive, "ExcFLQ/bse_complex.npz")
        dipoles = read_member(archive, "physical_position_dipoles.npz")
        group_list = read_member(archive, "ExcFLQ/groups.json", json_file=True)
        A = basis["A"]
        states = basis["states"]
        frame = str(basis["frame_id"])
        if str(dipoles["bse_frame_id"]) != frame:
            raise ValueError("Dipoles and BSE basis are in different phase frames.")
        if not np.array_equal(dipoles["states"], states):
            raise ValueError("Dipole and BSE state lists differ.")
        nk = len(basis["k_red_full"])
        ki = basis["table"][:, 0] - 1
        if ki.min() != 0 or ki.max() != nk - 1:
            raise ValueError("Invalid one-based transition-to-k mapping.")
        sw = np.sqrt(basis["k_weights"][ki])
        # transition_r_vc_xyz is the raw position matrix element. The saved
        # d0_emission_xyz already contains sqrt(w); its defining contraction
        # is the explicit certificate for this placement of the weights.
        r_weighted = dipoles["transition_r_vc_xyz"].T * sw[None, :]
        d_state_k = sum_by_k(r_weighted[:, None, :] * A[None, :, :], ki, nk)
        dipole_error = relative_error(d_state_k.sum(axis=-1), dipoles["d0_emission_xyz"])
        if dipole_error > 1e-10:
            raise ValueError(f"Weighted dipole identity failed: {dipole_error:g}")
        state_position = {int(s): i for i, s in enumerate(states)}
        groups = [g for g in group_list if all(s in state_position for s in g["states"])]
        group_ids = np.array([g["group_id"] for g in groups])
        group_mask = np.array([[int(s) in g["states"] for s in states] for g in groups])
        stored = {key: [] for key in ("X", "x_by_k", "local_group_norm", "signed_group_norm",
                  "signed_group_fraction", "group_norm_squared", "chi_inter_full_k_xyz",
                  "chi_inter_group_k_xyz", "chi_inter_selected_k_xyz", "chi_inter_full_xyz",
                  "chi_inter_group_xyz", "chi_inter_selected_xyz", "chi_native_xyz",
                  "photon_energy_eV", "source_generation", "optical_projector")}
        checks = []
        orders_reference = None
        for calc in calcs:
            native = read_member(archive, f"per_frequency/{calc}.npz")
            extension = read_member(archive, f"extensions/{calc}.npz")
            for obj in (native, extension):
                if str(obj["bse_frame_id"]) != frame or not np.array_equal(obj["states"], states):
                    raise ValueError(f"Basis mismatch for {calc}")
            if str(native["source_generation"]) != str(extension["source_generation"]):
                raise ValueError(f"Generation mismatch for {calc}")
            orders = native["canonical_orders"]
            if orders_reference is not None and not np.array_equal(orders, orders_reference):
                raise ValueError("The frequency points have different harmonic conventions.")
            orders_reference = orders
            v = native["transition_vectors"]  # sqrt(w_k) rho_cv^(n), in the BSE frame
            x = sum_by_k(v[:, None, :] * A.conj()[None, :, :], ki, nk)
            X = native["X"]
            projection_error = relative_error(x.sum(axis=-1), X)
            local = np.stack([np.sqrt(np.sum(abs(x[:, mask]) ** 2, axis=1)) for mask in group_mask], axis=1)
            signed = np.stack([np.real(np.sum(X[:, mask, None].conj() * x[:, mask], axis=1))
                               for mask in group_mask], axis=1)
            norm_squared = np.stack([np.sum(abs(X[:, mask]) ** 2, axis=1) for mask in group_mask], axis=1)
            fractions = np.divide(signed, norm_squared[..., None], out=np.full_like(signed, np.nan),
                                  where=norm_squared[..., None] > 0)
            plus2 = int(np.flatnonzero(orders == 2)[0])
            minus2 = int(np.flatnonzero(orders == -2)[0])
            scale = extension["chi_scale_local"] * native["optical_prefactor_au"]
            optical_projector = extension["optical_projector"]
            full_k = scale * sum_by_k(r_weighted * v[plus2] + r_weighted.conj() * v[minus2].conj(), ki, nk)
            full_k = optical_projector @ full_k
            state_k = scale * (d_state_k * X[plus2, :, None] + d_state_k.conj() * X[minus2, :, None].conj())
            state_k = np.einsum("ab,bsk->ask", optical_projector, state_k)
            group_k = np.stack([state_k[:, mask].sum(axis=1) for mask in group_mask], axis=1)
            selected_k = group_k.sum(axis=1)
            ref_group = native["chi_inter_group_xyz"]
            if not np.array_equal(group_ids, native["group_ids"]):
                raise ValueError(f"Group list mismatch for {calc}")
            full_error = relative_error(full_k.sum(axis=-1), extension["chi_inter_full_xyz"])
            group_error = relative_error(group_k.sum(axis=-1), ref_group)
            norm_error = relative_error(signed.sum(axis=-1), norm_squared)
            row = {"calc": calc, "photon_energy_eV": float(native["photon_energy_eV"]),
                   "k_points": nk, "transition_count": A.shape[1],
                   "X_sum_relative_error": projection_error,
                   "signed_norm_sum_relative_error": norm_error,
                   "full_interband_sum_relative_error": full_error,
                   "group_interband_sum_relative_error": group_error,
                   "dipole_identity_relative_error": dipole_error}
            checks.append(row)
            if max(projection_error, norm_error, full_error, group_error) > 1e-10:
                raise ValueError(f"Momentum integration failed: {row}")
            new = {"X": X, "x_by_k": x, "local_group_norm": local, "signed_group_norm": signed,
                   "signed_group_fraction": fractions, "group_norm_squared": norm_squared,
                   "chi_inter_full_k_xyz": full_k, "chi_inter_group_k_xyz": group_k,
                   "chi_inter_selected_k_xyz": selected_k,
                   "chi_inter_full_xyz": extension["chi_inter_full_xyz"], "chi_inter_group_xyz": ref_group,
                   "chi_inter_selected_xyz": ref_group.sum(axis=1), "chi_native_xyz": native["chi_native_xyz"],
                   "photon_energy_eV": native["photon_energy_eV"], "source_generation": native["source_generation"],
                   "optical_projector": optical_projector}
            for key, value in new.items():
                stored[key].append(value)
            print(f"{calc}: {float(native['photon_energy_eV']):.8f} eV; all sum errors < {max(projection_error,norm_error,full_error,group_error):.2e}")

    metadata = {
        "schema": "SHG-momentum-1", "source_archive": archive_path.name,
        "calcs": calcs,
        "source_sha256": hashlib.sha256(archive_path.read_bytes()).hexdigest(),
        "bse_frame_id": frame, "basis_gram_max_error": float(np.max(abs(A @ A.conj().T - np.eye(len(A))))),
        "k_domain": "324 already symmetry-expanded full-BZ points; no scalar point-group copying used",
        "harmonics": "rho(t0+tau)=sum_n rho[n] exp(-i n omega tau)",
        "x_by_k": "x[n,lambda,k]=sum_vc conj(A[lambda,vck]) sqrt(w[k]) rho_cv[n,k]; sum_k x=X",
        "local_group_norm": "sqrt(sum_lambda_in_G |x[n,lambda,k]|^2); not additive to sqrt(sum|X|^2)",
        "signed_group_norm": "Re sum_lambda_in_G conj(X[n,lambda]) x[n,lambda,k]; sum_k equals group_norm_squared",
        "signed_group_fraction": "signed_group_norm/group_norm_squared; sum_k=1; may be negative or >1; not probability",
        "optical": "chi_full(k)=chi_scale_local*optical_prefactor_au*sqrt(w_k)*sum_vc[r_vc*v(+2)+conj(r_vc)*conj(v(-2))], v=sqrt(w)rho; optical_projector applied",
        "optical_group": "replace v(n) with sum_lambda_in_G A_lambda X_lambda(n) in the same contraction",
        "optical_units": "cm/statV per mesh point; complex sum over k, no additional k weight",
        "channel_pair_availability": "No current-peak per-eta Floquet coefficients are included; eta-pair optical BZ maps cannot be inferred from integrated channel tables",
        "plot_geometry": "2D Wigner-Seitz cell of the supplied reciprocal lattice, periodic translations only; no point-group symmetry imposed",
        "mesh_resolution": [int(x) for x in basis["grid_shape"]],
        "normalization_warning": "sqrt(w) is already in transition_vectors. Only the raw transition dipole needs a further sqrt(w); the d0 dipoles already have it. Coherence maps receive no extra weight.",
        "groups": [{"group_id": g["group_id"], "states": g["states"], "energy_eV": g["energy_eV"]} for g in groups],
        "checks": checks,
    }
    np.savez_compressed(output / "bz_maps.npz", **{key: np.stack(val) for key, val in stored.items()},
                        schema=np.array("SHG-momentum-1"), calcs=np.array(calcs), states=states,
                        exciton_energies_eV=basis["energies_eV"], group_ids=group_ids, group_mask=group_mask,
                        group_energy_eV=np.array([g["energy_eV"] for g in groups]), harmonic_orders=orders_reference,
                        k_reduced=basis["k_red_full"], k_weights=basis["k_weights"],
                        reciprocal_Ainv=basis["reciprocal_Ainv"], bse_frame_id=np.array(frame),
                        metadata_json=np.array(json.dumps(metadata, ensure_ascii=True)))
    with (output / "integration_checks.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(checks[0]))
        writer.writeheader(); writer.writerows(checks)
    (output / "provenance.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(output / "bz_maps.npz")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True, help="Saved SHG_CSV_full.zip with primitive transition data")
    parser.add_argument("--calcs", nargs="+", default=None, help="Omit to export all matched saved calculations")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "Data")
    options = parser.parse_args()
    export(options.archive, options.output, options.calcs)
