#!/usr/bin/env python3
"""Independent verifier for PC-001895 (6-site periodic Hubbard ladder audit).

Checks:
  1. SHA-256 integrity of all 6 deterministically compressed artifacts in data/manifest.json.
  2. Exact hopping convention (t_x = 1, t_y = 2 * 0.5 = 1, t' in {0, -0.25}) and
     single-particle spectrum against the closed-form dispersion
       eps(k_x, k_y) = -2 cos(k_x) - cos(k_y) - 2 t' cos(k_x) cos(k_y).
  3. Exact SU(2) spin-singlet pair-density-matrix operator identity on the full
     balanced-filling Hilbert space (m = 2, dim = 225; m = 3, dim = 400):
       sum_{0 <= i <= k < 6} O_{ik}^dag O_{ik} = [m(m+1)/2] I - (1/2) S^2.
  4. Full independent exact diagonalization of all 128 distinct (m, t', U)
     Hamiltonians and verification of all 1,024 (task, j) thermal records
     (E_0, Tr(rho_pair), all 21 sorted eigenvalues, PSD, thermal trace bounds,
     exact spin-thermometer identity, unit-norm leading eigenvector, and
     short-cluster diagnostic summaries).
  5. 12/12 fail-closed tamper tests.
"""

import copy
import gzip
import hashlib
import itertools
import json
import math
import os
import sys
from typing import Dict, List, Tuple

import numpy as np
import numpy.linalg as la


HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
MANIFEST_PATH = os.path.join(DATA_DIR, "manifest.json")

PAIRS: List[Tuple[int, int]] = [(i, k) for i in range(6) for k in range(i, 6)]
EXPECTED_TASKS = [
    ("results_0.json.gz", 0, 2, 0.0),
    ("results_1.json.gz", 1, 2, -0.25),
    ("results_2.json.gz", 2, 3, 0.0),
    ("results_3.json.gz", 3, 3, -0.25),
]
TOL = 1e-10


def verify_manifest(manifest_obj: Dict) -> Dict[str, bytes]:
    if manifest_obj.get("problem_id") != "PC-001895":
        raise ValueError("manifest problem_id mismatch")
    artifacts = manifest_obj.get("artifacts", [])
    if len(artifacts) != 6:
        raise ValueError(f"expected 6 manifest artifacts, got {len(artifacts)}")
    loaded: Dict[str, bytes] = {}
    for entry in artifacts:
        fn = entry["file"]
        path = os.path.join(DATA_DIR, fn)
        raw_gz = open(path, "rb").read()
        sha_gz = hashlib.sha256(raw_gz).hexdigest()
        if sha_gz != entry["sha256"]:
            raise ValueError(f"manifest sha256 mismatch for {fn}")
        if len(raw_gz) != entry["bytes_gz"]:
            raise ValueError(f"manifest bytes_gz mismatch for {fn}")
        raw_plain = gzip.decompress(raw_gz)
        sha_plain = hashlib.sha256(raw_plain).hexdigest()
        if sha_plain != entry["raw_sha256"]:
            raise ValueError(f"manifest raw_sha256 mismatch for {fn}")
        loaded[fn] = raw_plain
    return loaded


def closed_form_sp_eigs(tp: float) -> np.ndarray:
    kxs = [0.0, 2.0 * math.pi / 3.0, -2.0 * math.pi / 3.0]
    kys = [0.0, math.pi]
    vals = [
        -2.0 * math.cos(kx) - math.cos(ky) - 2.0 * tp * math.cos(kx) * math.cos(ky)
        for kx in kxs
        for ky in kys
    ]
    return np.sort(np.array(vals, dtype=float))


def build_ladder_single_particle(tp: float) -> np.ndarray:
    h1 = np.zeros((6, 6), dtype=float)
    for i in range(6):
        r, c = divmod(i, 3)
        for k, t in [
            (3 * r + (c + 1) % 3, 1.0),
            (3 * (1 - r) + c, 0.5),
            (3 * (1 - r) + (c + 1) % 3, tp),
        ]:
            h1[i, k] -= t
    return h1 + h1.T


def build_model(m: int, tp: float):
    def states(n: int) -> List[int]:
        return [sum(1 << i for i in b) for b in itertools.combinations(range(6), n)]

    a = states(m)
    b = states(m - 1)
    dim_a = len(a)
    A = np.zeros((6, len(b), dim_a), dtype=float)
    b_idx = {x: idx for idx, x in enumerate(b)}
    for n, x in enumerate(a):
        for i in range(6):
            if (x >> i) & 1:
                sign = -1.0 if (bin(x & ((1 << i) - 1)).count("1") % 2) else 1.0
                A[i, b_idx[x ^ (1 << i)], n] = sign

    B = np.zeros((dim_a, dim_a), dtype=float)
    for i in range(6):
        r, c = divmod(i, 3)
        for k, t in [
            (3 * r + (c + 1) % 3, 1.0),
            (3 * (1 - r) + c, 0.5),
            (3 * (1 - r) + (c + 1) % 3, tp),
        ]:
            B -= t * (A[i].T @ A[k])
    B = B + B.T
    I_a = np.eye(dim_a, dtype=float)
    H0 = np.kron(B, I_a) + np.kron(I_a, B)
    D = np.array([bin(x & y).count("1") for x in a for y in a], dtype=float)

    O = []
    for i, k in PAIRS:
        norm = math.sqrt(2.0 + 2.0 * (i == k))
        O.append((np.kron(A[i], A[k]) + np.kron(A[k], A[i])) / norm)
    O_arr = np.array(O, dtype=float).reshape(21, -1, dim_a * dim_a)

    # S^2 = S^+ S^- in the S_z = 0 sector:
    # S^+ S^- = sum_{i,j} (c_{i,up}^dag c_{j,up}) (delta_{ij} I - c_{j,dn}^dag c_{i,dn})
    #         = m I - sum_{i,j} (A[i]^T A[j]) \otimes (A[j]^T A[i])
    S2 = m * np.eye(dim_a * dim_a, dtype=float)
    M = [[A[i].T @ A[j] for j in range(6)] for i in range(6)]
    for i in range(6):
        for j in range(6):
            S2 -= np.kron(M[i][j], M[j][i])

    return H0, D, O_arr, S2


def check_sample_record(
    rec: Dict,
    expected_m: int,
    expected_tp: float,
    expected_U: float,
    expected_T: float,
    e0_ref: float,
    w_ref: np.ndarray,
    tr_ref: float,
    s2_ref: float,
) -> None:
    if rec.get("N") != 2 * expected_m:
        raise ValueError(f"N mismatch: {rec.get('N')} != {2 * expected_m}")
    if abs(float(rec["tp"]) - expected_tp) > 1e-12:
        raise ValueError(f"tp mismatch: {rec['tp']} != {expected_tp}")
    if abs(float(rec["U"]) - expected_U) > 1e-12:
        raise ValueError(f"U mismatch: {rec['U']} != {expected_U}")
    if abs(float(rec["T"]) - expected_T) > 1e-12:
        raise ValueError(f"T mismatch: {rec['T']} != {expected_T}")

    w = np.asarray(rec["eigenvalues"], dtype=float)
    if w.shape != (21,):
        raise ValueError(f"eigenvalues shape mismatch: {w.shape}")
    if not np.all(np.isfinite(w)):
        raise ValueError("non-finite eigenvalue")
    if np.min(w) < -1e-12:
        raise ValueError(f"negative eigenvalue: {np.min(w)}")
    if np.any(np.diff(w) < -1e-12):
        raise ValueError("eigenvalues not sorted ascending")

    tr = float(rec["trace"])
    if abs(tr - float(np.sum(w))) > TOL:
        raise ValueError(f"trace != sum(eigenvalues): {tr} vs {np.sum(w)}")
    lo_tr = 0.5 * expected_m
    hi_tr = 0.5 * expected_m * (expected_m + 1)
    if tr < lo_tr - TOL or tr > hi_tr + TOL:
        raise ValueError(f"trace out of SU(2) bound [{lo_tr}, {hi_tr}]: {tr}")

    tr_s2 = hi_tr - 0.5 * s2_ref
    if abs(tr - tr_s2) > TOL:
        raise ValueError(f"spin-thermometer mismatch: {tr} vs {tr_s2}")

    if abs(float(rec["E"]) - e0_ref) > TOL:
        raise ValueError(f"ground-state energy mismatch: {rec['E']} vs {e0_ref}")
    if abs(tr - tr_ref) > TOL:
        raise ValueError(f"trace ED mismatch: {tr} vs {tr_ref}")
    if float(np.max(np.abs(w - w_ref))) > TOL:
        raise ValueError(f"eigenvalue ED mismatch: max diff {np.max(np.abs(w - w_ref))}")

    u = np.asarray(rec["leading"], dtype=float)
    if u.shape != (21,) or not np.all(np.isfinite(u)):
        raise ValueError("invalid leading eigenvector")
    if abs(float(la.norm(u)) - 1.0) > 1e-10:
        raise ValueError(f"leading eigenvector not unit norm: {la.norm(u)}")


def pair_weights(u: np.ndarray) -> Tuple[float, float, float, float]:
    ons = sum(float(u[p] ** 2) for p, (i, k) in enumerate(PAIRS) if i == k)
    leg = sum(float(u[p] ** 2) for p, (i, k) in enumerate(PAIRS) if i != k and i // 3 == k // 3)
    rng = sum(float(u[p] ** 2) for p, (i, k) in enumerate(PAIRS) if i // 3 != k // 3 and i % 3 == k % 3)
    dia = sum(float(u[p] ** 2) for p, (i, k) in enumerate(PAIRS) if i // 3 != k // 3 and i % 3 != k % 3)
    return ons, leg, rng, dia


def main() -> int:
    # 1. Manifest verification
    manifest = json.load(open(MANIFEST_PATH))
    loaded = verify_manifest(manifest)

    # 2. Hopping convention & closed-form single-particle dispersion
    sp_checks = {}
    for tp in (0.0, -0.25):
        h1 = build_ladder_single_particle(tp)
        e_num = la.eigvalsh(h1)
        e_ana = closed_form_sp_eigs(tp)
        err = float(np.max(np.abs(e_num - e_ana)))
        if err > 1e-13:
            raise ValueError(f"single-particle dispersion mismatch for tp={tp}: {err}")
        sp_checks[tp] = (np.round(e_num, 6).tolist(), err)
        # Confirm effective hopping amplitudes on legs (1.0), rungs (1.0 = 2*0.5), diagonals (tp)
        assert abs(h1[0, 1] + 1.0) < 1e-14
        assert abs(h1[0, 3] + 1.0) < 1e-14
        assert abs(h1[0, 4] + tp) < 1e-14

    # 3. Exact SU(2) operator identity on the full Hilbert space
    models = {}
    op_id_errs = {}
    for m in (2, 3):
        H0, D, O_arr, S2 = build_model(m, 0.0)
        dim = H0.shape[0]
        Tmat = np.einsum("pka,pkb->ab", O_arr, O_arr)
        expected = 0.5 * m * (m + 1) * np.eye(dim) - 0.5 * S2
        err = float(np.max(np.abs(Tmat - expected)))
        if err > 1e-12:
            raise ValueError(f"SU(2) trace identity failed for m={m}: {err}")
        op_id_errs[m] = (dim, err)
        models[(m, 0.0)] = (H0, D, O_arr, S2)
        models[(m, -0.25)] = build_model(m, -0.25)

    # 4. Full independent ED verification of all 1,024 records
    total_records = 0
    max_dE = 0.0
    max_dTr = 0.0
    max_dw = 0.0
    task_summaries = []
    tamper_fixture = None

    for fn, tid, m, tp in EXPECTED_TASKS:
        data = json.loads(loaded[fn].decode("utf-8"))
        if data.get("pc") != 1895 or data.get("task") != tid or data.get("target") != 256:
            raise ValueError(f"header mismatch in {fn}")
        samples = data["samples"]
        if len(samples) != 256 or set(samples.keys()) != {str(j) for j in range(256)}:
            raise ValueError(f"sample keys mismatch in {fn}")

        H0, D, O_arr, S2 = models[(m, tp)]
        gt1_count = 0
        max_lam_rec = None
        min_tr = float("inf")
        max_tr = float("-inf")
        rung_dom_U = []
        hi_s2_U = []
        max_s2_t0 = 0.0

        # Diagonalize each of the 32 U values once, check all 8 temperatures
        for iu in range(32):
            U = iu * 12.0 / 31.0
            H = H0 + np.diag(U * D)
            e, V = la.eigh(H)
            # Precompute <n|S^2|n> for all eigenstates
            s2_diag = np.sum(V * (S2 @ V), axis=0)
            for it in range(8):
                j = it * 32 + iu
                T = 0.03 + 0.97 * it / 7.0
                x = -(e - e[0]) / T
                P = np.exp(x)
                P /= np.sum(P)
                keep = P > 1e-13
                F = (O_arr @ (V[:, keep] * np.sqrt(P[keep]))).reshape(21, -1)
                w_ref, _ = la.eigh(F @ F.T)
                tr_ref = float(np.sum(w_ref))
                s2_ref = float(np.sum(P * s2_diag))

                rec = samples[str(j)]
                check_sample_record(rec, m, tp, U, T, float(e[0]), w_ref, tr_ref, s2_ref)
                total_records += 1

                max_dE = max(max_dE, abs(float(rec["E"]) - float(e[0])))
                max_dTr = max(max_dTr, abs(float(rec["trace"]) - tr_ref))
                max_dw = max(max_dw, float(np.max(np.abs(np.asarray(rec["eigenvalues"]) - w_ref))))

                lam1 = float(rec["eigenvalues"][-1])
                if lam1 > 1.0 + 1e-12:
                    gt1_count += 1
                if max_lam_rec is None or lam1 > max_lam_rec[0]:
                    max_lam_rec = (lam1, U, T, float(rec["eigenvalues"][-2]))
                tr_val = float(rec["trace"])
                min_tr = min(min_tr, tr_val)
                max_tr = max(max_tr, tr_val)

                if it == 0:
                    s2_val = m * (m + 1) - 2.0 * tr_val
                    max_s2_t0 = max(max_s2_t0, s2_val)
                    if s2_val > 0.2:
                        hi_s2_U.append(U)
                    _, _, rng, _ = pair_weights(np.asarray(rec["leading"], dtype=float))
                    if rng > 0.5:
                        rung_dom_U.append(U)

                if tid == 0 and j == 16 and tamper_fixture is None:
                    tamper_fixture = (copy.deepcopy(rec), m, tp, U, T, float(e[0]), w_ref.copy(), tr_ref, s2_ref)

        task_summaries.append({
            "file": fn,
            "task": tid,
            "N": 2 * m,
            "tp": tp,
            "max_lam1": max_lam_rec[0],
            "max_lam1_U": max_lam_rec[1],
            "max_lam1_T": max_lam_rec[2],
            "max_lam1_w2": max_lam_rec[3],
            "gt1_count": gt1_count,
            "min_tr": min_tr,
            "max_tr": max_tr,
            "max_s2_t0": max_s2_t0,
            "hi_s2_n": len(hi_s2_U),
            "hi_s2_range": (hi_s2_U[0], hi_s2_U[-1]) if hi_s2_U else None,
            "rung_dom_n": len(rung_dom_U),
            "rung_dom_range": (rung_dom_U[0], rung_dom_U[-1]) if rung_dom_U else None,
        })

    # 5. Fail-closed tamper tests (12/12)
    assert tamper_fixture is not None
    base_rec, bm, btp, bU, bT, be0, bw, btr, bs2 = tamper_fixture

    def must_reject(fn):
        try:
            fn()
        except Exception:
            return True
        return False

    def with_mut(mut):
        r = copy.deepcopy(base_rec)
        mut(r)
        check_sample_record(r, bm, btp, bU, bT, be0, bw, btr, bs2)

    bad_manifest = copy.deepcopy(manifest)
    bad_manifest["artifacts"][0]["sha256"] = "0" * 64

    tamper_tests = [
        ("manifest_sha256", lambda: verify_manifest(bad_manifest)),
        ("corrupted_eigenvalue", lambda: with_mut(lambda r: r["eigenvalues"].__setitem__(-1, r["eigenvalues"][-1] + 1e-4))),
        ("negative_eigenvalue", lambda: with_mut(lambda r: r["eigenvalues"].__setitem__(0, -0.05))),
        ("unsorted_eigenvalues", lambda: with_mut(lambda r: r["eigenvalues"].reverse())),
        ("trace_mismatch", lambda: with_mut(lambda r: r.__setitem__("trace", r["trace"] + 0.01))),
        ("trace_above_su2_bound", lambda: with_mut(lambda r: r.__setitem__("trace", 0.5 * bm * (bm + 1) + 0.5))),
        ("altered_U", lambda: with_mut(lambda r: r.__setitem__("U", r["U"] + 0.1))),
        ("altered_T", lambda: with_mut(lambda r: r.__setitem__("T", r["T"] + 0.01))),
        ("altered_N", lambda: with_mut(lambda r: r.__setitem__("N", 6))),
        ("altered_tp", lambda: with_mut(lambda r: r.__setitem__("tp", -0.25))),
        ("nonunit_leading", lambda: with_mut(lambda r: r.__setitem__("leading", [2.0 * x for x in r["leading"]]))),
        ("corrupted_E0", lambda: with_mut(lambda r: r.__setitem__("E", r["E"] + 1e-4))),
    ]
    rejected = sum(1 for _, test_fn in tamper_tests if must_reject(test_fn))
    if rejected != len(tamper_tests):
        raise RuntimeError(f"tamper tests failed: {rejected}/{len(tamper_tests)}")

    # Output deterministic report
    print("PC-001895 VERIFICATION PASS")
    print(f"manifest_artifacts_verified: {len(loaded)}/6")
    print(f"sp_dispersion_tp_0.00: {sp_checks[0.0][0]} (max_err={sp_checks[0.0][1]:.3e})")
    print(f"sp_dispersion_tp_-0.25: {sp_checks[-0.25][0]} (max_err={sp_checks[-0.25][1]:.3e})")
    print("effective_hopping: tx=1.0, ty=1.0 (2*0.5 after symmetrization), tp in {0.0, -0.25}")
    print(f"su2_trace_identity_m2: dim={op_id_errs[2][0]}, max_err={op_id_errs[2][1]:.3e}")
    print(f"su2_trace_identity_m3: dim={op_id_errs[3][0]}, max_err={op_id_errs[3][1]:.3e}")
    print(f"ed_records_verified: {total_records}/1024 (max_dE={max_dE:.3e}, max_dTr={max_dTr:.3e}, max_dw={max_dw:.3e})")
    for s in task_summaries:
        s2_str = (
            f"hi_S2(n={s['hi_s2_n']},U=[{s['hi_s2_range'][0]:.3f},{s['hi_s2_range'][1]:.3f}])"
            if s["hi_s2_range"]
            else f"max_S2={s['max_s2_t0']:.6f}"
        )
        rng_str = (
            f"rung>0.5(n={s['rung_dom_n']},U=[{s['rung_dom_range'][0]:.3f},{s['rung_dom_range'][1]:.3f}])"
            if s["rung_dom_range"]
            else "rung<=0.5"
        )
        print(
            f"  {s['file']}: N={s['N']} tp={s['tp']} max_w1={s['max_lam1']:.6f}"
            f"@(U={s['max_lam1_U']:.4f},T={s['max_lam1_T']:.2f},w2={s['max_lam1_w2']:.6f}) "
            f"gt1={s['gt1_count']}/256 Tr=[{s['min_tr']:.6f},{s['max_tr']:.6f}] {s2_str} {rng_str}"
        )
    print(f"tamper_tests_rejected: {rejected}/{len(tamper_tests)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
