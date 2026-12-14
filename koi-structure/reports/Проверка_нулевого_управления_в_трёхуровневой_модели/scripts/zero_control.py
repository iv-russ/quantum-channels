"""Reproduce the fixed nine-case zero-control protocol."""
import argparse
import csv
from datetime import datetime, timezone
from functools import lru_cache
import hashlib
from itertools import combinations
import json
from pathlib import Path
import platform
import sys

import mpmath as mp
import numpy as np
import scipy
from scipy.linalg import expm

H0 = np.diag([3., 0., 1.])
V = np.array([[0., 1., 1.], [1., 0., 0.], [1., 0., 0.]])
P = np.diag([1., 0., 0.])
I = np.eye(3)
RHO0 = np.diag([0., 1., 0.]).reshape(9, order="F")
OBS = np.diag([0., 1., 2.]).reshape(9, order="F")
L0 = -1j * (np.kron(I, H0) - np.kron(H0.T, I))
L1 = -1j * (np.kron(I, V) - np.kron(V.T, I))
D = np.kron(P.T, P) - (np.kron(I, P) + np.kron(P.T, I)) / 2
REAL_INITIAL = (0, 1, 0, 0, 0, 0, 0, 0, 0)


def write_json(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False)
                    + "\n", encoding="utf-8")


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        if fields:
            writer.writeheader()
            writer.writerows(rows)


def case(gamma, n):
    return f"{gamma}/{n}"


def states_batch(amplitudes, gamma):
    """Propagate a batch using a column-vectorized density operator."""
    n = amplitudes.shape[1]
    generators = ((L0 + float(gamma) * D)[None, None, :, :]
                  + amplitudes[:, :, None, None] * L1[None, None, :, :]) / n
    propagators = expm(generators.reshape(-1, 9, 9)).reshape(-1, n, 9, 9)
    state = np.broadcast_to(RHO0, (len(amplitudes), 9))
    states = []
    for j in range(n):
        state = (propagators[:, j] @ state[..., None])[..., 0]
        states.append(state)
    return np.stack(states, axis=1)


def increments(amplitudes, gamma):
    values = []
    for start in range(0, len(amplitudes), 256):
        state = states_batch(amplitudes[start:start + 256], gamma)[:, -1]
        # Trace conservation gives J-1 = rho_33-rho_11 without subtracting 1.
        values.extend((state[:, 8] - state[:, 0]).real)
    return np.asarray(values)


def physical_metrics(states):
    rho = states.reshape(-1, 3, 3).transpose(0, 2, 1)
    adjoint = rho.conj().transpose(0, 2, 1)
    return {
        "trace_error": float(np.max(np.abs(np.trace(rho, axis1=1, axis2=2) - 1))),
        "hermiticity_error": float(np.linalg.norm(rho - adjoint, axis=(1, 2)).max()),
        "min_state_eigenvalue": float(np.linalg.eigvalsh((rho + adjoint) / 2).min()),
    }


def real_coordinates(matrix):
    diagonal = [matrix[i, i].real for i in range(3)]
    off_diagonal = [value for i, j in combinations(range(3), 2)
                    for value in (matrix[i, j].real, matrix[i, j].imag)]
    return diagonal + off_diagonal


def real_basis():
    for index in range(3):
        matrix = np.zeros((3, 3), dtype=complex)
        matrix[index, index] = 1
        yield matrix
    for i, j in combinations(range(3), 2):
        for value in (1, 1j):
            matrix = np.zeros((3, 3), dtype=complex)
            matrix[i, j] = value
            matrix[j, i] = np.conj(value)
            yield matrix


def real_operator(operator):
    columns = [real_coordinates((operator @ state.reshape(9, order="F"))
                                .reshape((3, 3), order="F"))
               for state in real_basis()]
    return np.transpose(columns)


FREE, DRIVEN, DEPHASE = map(real_operator, (L0, L1, D))


def scaled_rows(amplitude, gamma, duration):
    rows = []
    for i in range(9):
        entries = []
        for j in range(9):
            drift, drive, decay = FREE[i, j], DRIVEN[i, j], DEPHASE[i, j]
            if drift or drive or decay:
                coefficient = (int(drift) + int(drive) * amplitude
                               + int(2 * decay) * gamma / 2) * duration
                entries.append((j, coefficient))
        rows.append(entries)
    return rows


def taylor_action(rows, state, terms):
    """Apply the truncated exponential to a real density vector."""
    total = state
    term = state
    for k in range(1, terms + 1):
        term = [sum(coefficient * term[j] for j, coefficient in row) / k
                for row in rows]
        total = [a + b for a, b in zip(total, term)]
    return total


@lru_cache(maxsize=2048)
def cached_mp_rows(amplitude, gamma, n, digits):
    return scaled_rows(amplitude, mp.mpf(gamma), 1 / mp.mpf(n))


def high_precision(amplitudes, gamma, n, digits, trajectory=False):
    """Evaluate the same exponential series in real Hermitian coordinates."""
    with mp.workdps(digits + 8):
        state = list(map(mp.mpf, REAL_INITIAL))
        states = []
        tail_target = mp.mpf(10) ** -(digits + 4)
        for amplitude in amplitudes:
            if amplitude != 0 or state != list(REAL_INITIAL):
                rows = cached_mp_rows(amplitude, gamma, n, digits)
                norm = max(sum(abs(value) for _, value in row) for row in rows)
                bound = mp.mpf(1)
                terms = 0
                while terms <= 2 * norm or bound > tail_target:
                    terms += 1
                    bound *= norm / terms
                state = taylor_action(rows, state, terms)
            if trajectory:
                states.append([mp.nstr(value, digits) for value in state])
        return mp.nstr(state[2] - state[0], digits), states


def interval_strings(interval):
    scale = 10 ** 45
    lower, upper = [mp.mpf(endpoint) for endpoint in interval._mpi_]
    bounds = [int(mp.floor(lower * scale)) - 1, int(mp.ceil(upper * scale)) + 1]
    result = []
    for value in bounds:
        whole, fraction = divmod(abs(value), scale)
        sign = "-" if value < 0 else ""
        result.append(f"{sign}{whole}.{fraction:045d}")
    return result


def control_certificate(gamma):
    """Enclose J(ref)-1 using directed rounding and an exponential tail bound."""
    amplitude = 2 * mp.iv.sqrt(2) * mp.iv.pi
    rows = scaled_rows(amplitude, mp.iv.mpf(gamma), mp.iv.mpf(1) / 4)
    q = 20
    assert all(sum(abs(coefficient) for _, coefficient in row) <= q for row in rows)
    terms = 120
    state = taylor_action(rows, list(map(mp.iv.mpf, REAL_INITIAL)), terms)
    # The initial maximum norm is 1. The tail for each component is <= tail.
    tail = (mp.iv.mpf(q) ** (terms + 1) / mp.iv.factorial(terms + 1)
            / (1 - mp.iv.mpf(q) / (terms + 2)))
    error = tail.b * mp.iv.mpf([-2, 2])
    return state[2] - state[0] + error


def witness_certificate(n):
    """Enclose the fourth-order coefficient for the exact three-bin witness."""
    ctx = mp.iv
    h = ctx.mpf(1) / n
    witness = [ctx.mpf(1), -2 * ctx.cos(3 * h), ctx.mpf(1)]

    def exponential(frequency, t):
        x = frequency * t
        return ctx.cos(x) + ctx.j * ctx.sin(x)

    def integral(frequency):
        return (exponential(frequency, h) - 1) / (ctx.j * frequency)

    i1, im2, i3 = map(integral, (1, -2, 3))
    total = ctx.mpc(0)
    for j, vj in enumerate(witness):
        tj = j * h
        total += vj ** 2 * exponential(1, tj) * (i1 - im2) / (3 * ctx.j)
        for k, vk in enumerate(witness[:j]):
            total += vj * vk * exponential(-2, tj) * exponential(3, k * h) * im2 * i3
    return total.real ** 2 + total.imag ** 2


def manifest(config, out, config_path):
    import matplotlib

    write_json(out / "run_manifest.json", {
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "command": ["python", "scripts/zero_control.py", "--config",
                    str(config_path), "--output", str(out)],
        "python_executable": sys.executable,
        "platform": platform.platform(),
        "versions": {"python": platform.python_version(), "numpy": np.__version__,
                     "scipy": scipy.__version__, "mpmath": mp.__version__,
                     "matplotlib": matplotlib.__version__},
        "sha256_model": hashlib.sha256(Path(config["model_path"]).read_bytes()).hexdigest(),
        "sha256_script": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "config": config,
    })


def controls(config, out):
    controls_rows, precision_rows = [], []
    trajectories, high_states, certificates = {}, {}, {}
    digits60, digits90 = config["precision_digits"]
    for gamma, ref in zip(config["gamma"], config["control_reference"]):
        cert = control_certificate(gamma)
        assert cert > 0
        certificates[gamma] = interval_strings(cert)
        for n in config["grids"]:
            amplitudes = np.zeros((2, n))
            amplitudes[1, 3*n//4:] = 2 * np.sqrt(2) * np.pi
            states = states_batch(amplitudes, gamma)
            for label, sequence, path in zip(("zero", "reference"), amplitudes, states):
                values = {}
                for digits in config["precision_digits"]:
                    with mp.workdps(digits + 8):
                        amp = 2 * mp.sqrt(2) * mp.pi
                        sequence_mp = [amp if a else mp.mpf(0) for a in sequence]
                        result, history = high_precision(sequence_mp, gamma, n, digits, True)
                    values[digits] = result
                    high_states[f"{case(gamma, n)}/{label}/{digits}"] = history
                precision_rows.append({
                    "kind": f"control_{label}", "gamma": gamma, "n": n,
                    "delta_60": values[digits60], "delta_90": values[digits90],
                    "difference": precision_difference(values[digits60], values[digits90]),
                    "certified_lower": 0 if label == "zero" else certificates[gamma][0],
                    "certified_upper": 0 if label == "zero" else certificates[gamma][1],
                })
                matrices = path.reshape(n, 3, 3).transpose(0, 2, 1)
                trajectories[f"{case(gamma, n)}/{label}"] = {
                    "amplitudes": sequence.tolist(),
                    "rho_real": matrices.real.tolist(), "rho_imag": matrices.imag.tolist(),
                }
                check = physical_metrics(path)
                objective = float((OBS @ path[-1]).real)
                expected = 1 if label == "zero" else ref
                error = abs(objective - expected)
                tol = config["physical_tolerance"]
                ref_tol = tol if label == "zero" else config["control_reference_tolerance"]
                passed = (error <= ref_tol and check["trace_error"] <= tol
                          and check["hermiticity_error"] <= tol
                          and check["min_state_eigenvalue"] >= -tol)
                controls_rows.append({
                    "gamma": gamma, "n": n, "control": label, "j": objective,
                    "reference_j": expected, "reference_error": error, **check, "passed": passed,
                })
    write_json(out / "control_trajectories.json", trajectories)
    write_json(out / "control_trajectories_high_precision.json", {
        "density_coordinates": ["rho11", "rho22", "rho33", "Re(rho12)", "Im(rho12)",
                                "Re(rho13)", "Im(rho13)", "Re(rho23)", "Im(rho23)"],
        "trajectories": high_states,
    })
    write_json(out / "control_certificate.json", certificates)
    write_csv(out / "controls.csv", controls_rows)
    write_csv(out / "precision_checks.csv", precision_rows)
    if not all(row["passed"] for row in controls_rows):
        raise RuntimeError("Physical or reference control check failed; see controls.csv")


def precision_difference(value60, value90):
    return mp.nstr(abs(mp.mpf(value90) - mp.mpf(value60)), 16)



def hessian(gamma, n, digits=None):
    """Integrate the exponential kernel over each pair of time bins."""
    if digits is None:
        rate = complex(-float(gamma) / 2, 3)
        width = 1 / n
        expm1, exponential = np.expm1, np.exp
    else:
        with mp.workdps(digits + 8):
            rate = mp.mpc(-mp.mpf(gamma) / 2, 3)
            width = 1 / mp.mpf(n)
            entries = hessian_by_distance(rate, width, n, mp.expm1, mp.exp)
            return [[mp.nstr(entries[abs(i - j)], digits) for j in range(n)]
                    for i in range(n)]
    entries = hessian_by_distance(rate, width, n, expm1, exponential)
    return np.asarray([[entries[abs(i - j)] for j in range(n)] for i in range(n)])


def hessian_by_distance(rate, width, n, expm1, exponential):
    step = rate * width
    change = expm1(step)
    diagonal = -4 * ((change - step) / rate**2).real
    factor = (change / rate)**2
    return [diagonal] + [-2 * (factor * exponential(step * (d - 1))).real
                         for d in range(1, n)]


def derivative_cases(config, out):
    cases = {}
    digits60, digits90 = config["precision_digits"]
    for gamma in config["gamma"]:
        for n in config["grids"]:
            matrix = hessian(gamma, n)
            spectrum, vectors = np.linalg.eigh(matrix)
            h60, h90 = (hessian(gamma, n, digits) for digits in config["precision_digits"])
            difference = np.linalg.norm(np.asarray([
                [float(mp.mpf(b) - mp.mpf(a)) for a, b in zip(row60, row90)]
                for row60, row90 in zip(h60, h90)
            ]), ord=2)
            norm = np.linalg.norm(matrix, ord=2)
            tau = max(config["hessian_floor"], config["hessian_relative"] * norm,
                      config["precision_multiplier"] * difference)
            mask = np.abs(spectrum) <= tau
            residuals = np.linalg.norm(matrix @ vectors - vectors * spectrum, axis=0)
            cases[case(gamma, n)] = {
                "gamma": gamma, "n": n, "gradient": [0.0] * n,
                "hessian": matrix.tolist(), f"hessian_{digits60}": h60, f"hessian_{digits90}": h90,
                "spectrum": spectrum.tolist(), "eigenvectors_columns": vectors.tolist(),
                "eigenpair_residuals": residuals.tolist(), "hessian_norm": norm,
                "hessian_difference_60_90": difference, "tau_h": tau,
                "selected_indices": np.flatnonzero(mask).tolist(),
                "exact_kernel_dimension": n - 2 if gamma == "0" else 0,
            }
    write_json(out / "derivatives.json", cases)
    return cases


def sample_directions(config, cases, out):
    all_directions = {}
    checks = []
    for case_id, record in cases.items():
        gamma, n = record["gamma"], record["n"]
        seed = config["seed_base"] + 100*n + config["gamma"].index(gamma)
        rng = np.random.Generator(np.random.PCG64(seed))
        eigenvectors = np.asarray(record["eigenvectors_columns"]).T
        directions = []
        skipped = 0

        def add(kind, vectors, in_subspace=False):
            nonlocal skipped
            for vector in vectors:
                norm = np.max(np.abs(vector))
                if not norm:
                    skipped += 1
                    continue
                directions.append({"id": len(directions), "kind": kind,
                                   "subspace": in_subspace, "v": (vector / norm).tolist()})

        add("coordinate", np.eye(n))
        add("eigenvector", eigenvectors)
        add("random_full", rng.standard_normal((config["random_directions"], n)))
        subspace = eigenvectors[record["selected_indices"]]
        seed_subspace = seed + config["subspace_seed_offset"]
        if len(subspace):
            rng = np.random.Generator(np.random.PCG64(seed_subspace))
            add("subspace_basis", subspace, True)
            add("subspace_sum", (a + b for a, b in combinations(subspace, 2)), True)
            add("subspace_difference", (a - b for a, b in combinations(subspace, 2)), True)
            add("random_subspace",
                rng.standard_normal((config["random_directions"], len(subspace))) @ subspace,
                True)
        all_directions[case_id] = {"seed_full": seed, "seed_subspace": seed_subspace,
                                   "skipped_zero": skipped, "vectors": directions}
        vectors = np.asarray([row["v"] for row in directions])
        hessian_matrix = np.asarray(record["hessian"])
        target = np.einsum("ni,ij,nj->n", vectors, hessian_matrix, vectors)
        for h in config["difference_steps"]:
            plus, minus = np.split(increments(h * np.concatenate((vectors, -vectors)), gamma), 2)
            numerical = (plus + minus) / h**2
            checks.extend({
                "gamma": gamma, "n": n, "direction": index, "step": h,
                "from_hessian": exact, "central_difference": actual,
                "absolute_error": abs(actual - exact),
            } for index, (exact, actual) in enumerate(zip(target, numerical)))
        print(f"Derivatives {case_id}: {len(vectors)} directions", flush=True)
    write_json(out / "directions.json", all_directions)
    write_csv(out / "derivative_checks.csv", checks)
    return all_directions


def sample_variations(config, cases, directions, out):
    rows = []
    for case_id, record in cases.items():
        gamma, n = record["gamma"], record["n"]
        vectors = np.asarray([row["v"] for row in directions[case_id]["vectors"]])
        signed = np.stack((vectors, -vectors), axis=1).reshape(-1, n)
        for radius in config["radii"]:
            amplitudes = float(radius) * signed
            assert np.max(np.abs(amplitudes)) <= config["amplitude_cap"]
            deltas = increments(amplitudes, gamma)
            rows.extend({
                "gamma": gamma, "n": n, "radius": radius, "direction": idx // 2,
                "sign": (1, -1)[idx % 2], "delta_double": delta,
                "amplitudes": json.dumps(amplitudes[idx].tolist()),
            } for idx, delta in enumerate(deltas))
        print(f"Variations {case_id}: {len(signed) * len(config['radii'])}", flush=True)
    write_csv(out / "variations.csv", rows)
    return rows


def expansion(config, cases, directions, out):
    rows = []
    order = config["expansion_order"]
    for case_id, record in cases.items():
        gamma, n = record["gamma"], record["n"]
        vectors = [row for row in directions[case_id]["vectors"] if row["subspace"]]
        if not vectors:
            continue
        block = (np.kron(np.eye(order + 1), L0 + float(gamma) * D)
                 + np.kron(np.eye(order + 1, k=-1), L1)) / n
        blocks = expm(block)[:, :9].reshape(order + 1, 9, 9)
        witness = [1., -2*np.cos(3/n), 1.] + [0.] * (n - 3)
        for row in vectors + [{"id": "exact_witness", "v": witness}]:
            state = np.zeros((order + 1, 9), dtype=complex)
            state[0] = RHO0
            for amplitude in row["v"]:
                state = np.asarray([
                    sum(amplitude**p * (blocks[p] @ state[k-p]) for p in range(k + 1))
                    for k in range(order + 1)
                ])
            coefficients = (state @ OBS).real
            rows.append({"gamma": gamma, "n": n, "direction": row["id"],
                         "path": "exact_unnormalized" if row["id"] == "exact_witness"
                         else "sampled_numerical_subspace",
                         "amplitudes": json.dumps(row["v"]),
                         **{f"c{k}": coefficients[k] for k in range(1, order + 1)}})
    write_csv(out / "expansion_coefficients.csv", rows)
    return rows


def precision_checks(config, cases, directions, variations, out):
    rows = [row for row in read_csv(out / "precision_checks.csv")
            if row["kind"].startswith("control_")]
    groups = {}
    for row in variations:
        groups.setdefault((row["gamma"], row["n"], row["radius"]), []).append(row)
        row["precision_status"] = "not_repeated"
    tops = {}
    digits60, digits90 = config["precision_digits"]
    for case_id, record in cases.items():
        gamma, n = record["gamma"], record["n"]
        rows.append({"kind": "hessian_spectral_error", "gamma": gamma, "n": n,
                     "difference": record["hessian_difference_60_90"]})
        for radius in config["radii"]:
            group = groups[(gamma, n, radius)]
            group.sort(key=lambda row: row["delta_double"], reverse=True)
            selected = set()
            tops[(gamma, n, radius)] = group[0]
            for row in group:
                idx = row["direction"]
                if idx in selected:
                    continue
                selected.add(idx)
                vector = directions[case_id]["vectors"][idx]["v"]
                with mp.workdps(115):
                    amp = [mp.mpf(radius) * row["sign"] * mp.mpf(value) for value in vector]
                value60, value90 = [high_precision(amp, gamma, n, d)[0]
                                    for d in config["precision_digits"]]
                difference = precision_difference(value60, value90)
                tau = max(config["increment_floor"],
                          config["precision_multiplier"] * float(difference))
                precise = float(value90)
                if precise > tau:
                    status = "improvement"
                elif precise < -tau:
                    status = "decrease"
                else:
                    status = "unresolved"
                diagnostic = {"delta_60": value60, "delta_90": value90,
                              "difference": difference, "tau_j": tau, "precision_status": status}
                row.update(diagnostic)
                rows.append({"kind": "variation", "gamma": gamma, "n": n, "radius": radius,
                             "direction": idx, "sign": row["sign"], **diagnostic})
                if len(selected) == config["precision_top"]:
                    break
        print(f"Precision {case_id}: all shells repeated", flush=True)
    write_csv(out / "precision_checks.csv", rows)
    write_csv(out / "variations.csv", variations)
    return tops



def classification(config, cases, tops, out):
    controls_rows = read_csv(out / "controls.csv")
    control_map = {(row["gamma"], int(row["n"])): float(row["j"]) for row in controls_rows
                   if row["control"] == "reference"}
    certificates = {}
    summary = []
    for record in cases.values():
        gamma, n = record["gamma"], record["n"]
        open_system = float(gamma) > 0
        if not open_system:
            certificate = witness_certificate(n)
            assert certificate > 0
            certificates[str(n)] = interval_strings(certificate)
        row = {
            "gamma": gamma, "n": n, "j_zero": 1.0,
            "delta_reference": control_map[(gamma, n)] - 1,
            "suboptimality": "certified", "local_maximum": "strict" if open_system else "refuted",
            "trap": "confirmed" if open_system else "refuted",
            "guarantee": "analytic_negative_definite" if open_system else "exact_kernel_interval_c4",
            "gradient_norm": 0.0, "lambda_min": min(record["spectrum"]),
            "lambda_max": max(record["spectrum"]), "tau_h": record["tau_h"],
            "selected_dimension": len(record["selected_indices"]),
            "exact_kernel_dimension": record["exact_kernel_dimension"],
            "witness_c4_lower": certificates[str(n)][0] if not open_system else "",
            "witness_c4_upper": certificates[str(n)][1] if not open_system else "",
        }
        for radius in config["radii"]:
            sample = tops[(gamma, n, radius)]
            row.update({f"max_delta_r{radius}": sample["delta_double"],
                        f"max_difference_r{radius}": sample["difference"],
                        f"tau_j_r{radius}": sample["tau_j"]})
        summary.append(row)
    write_json(out / "witness_certificate.json", certificates)
    write_csv(out / "summary.csv", summary)
    return summary


def plots(config, cases, summary, out):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = ("#4e547e", "#118378", "#b25128")
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.8), sharey=True, layout="constrained")
    scale_break = max(record["tau_h"] for record in cases.values())
    for ax, n in zip(axes, config["grids"]):
        max_tau = max(cases[case(g, n)]["tau_h"] for g in config["gamma"])
        ax.axhspan(-max_tau, max_tau, color="#e2e4e9", label="Зона численного порога")
        ax.axhline(0, color="#666666", lw=0.8)
        for gamma, color in zip(config["gamma"], colors):
            spectrum = cases[case(gamma, n)]["spectrum"]
            ax.plot(range(1, n + 1), spectrum, ".-", lw=0.9, color=color, label=f"γ = {gamma}")
        ax.set_title(f"N = {n}")
        ax.set_xlabel("Номер собственного значения")
        ax.set_xticks(np.arange(1, n + 1, max(1, n // 4)))
        ax.set_yscale("symlog", linthresh=scale_break)
        ax.set_yticks([-1e-1, -1e-3, -1e-5, -1e-7, 0])
    axes[0].set_ylabel("Собственное значение гессиана")
    handles, labels = axes[-1].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", ncols=4, fontsize=9, frameon=False)
    fig.savefig(out / "spectrum.png", dpi=180)
    plt.close(fig)

    radii = [float(radius) for radius in config["radii"]]
    floor = config["increment_floor"]
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.8), sharey=True, layout="constrained")
    for ax, n in zip(axes, config["grids"]):
        ax.axhline(0, color="#666666", lw=0.8)
        ax.axhspan(-floor, floor, color="#e2e4e9", label="Зона численного порога")
        for gamma, color in zip(config["gamma"], colors):
            row = next(row for row in summary if row["gamma"] == gamma and row["n"] == n)
            delta = [row[f"max_delta_r{radius}"] for radius in config["radii"]]
            ax.plot(radii, delta, ".-", color=color, lw=1.1, label=f"γ = {gamma}")
            threshold = [row[f"tau_j_r{radius}"] for radius in config["radii"]]
            if any(value > floor for value in threshold):
                ax.plot(radii, threshold, "--", color=color, lw=0.7)
                ax.plot(radii, -np.asarray(threshold), "--", color=color, lw=0.7)
        ax.set_title(f"N = {n}")
        ax.set_xlabel("Радиус вариации")
        ax.set_xscale("log")
        ax.set_yscale("symlog", linthresh=floor)
        ax.set_yticks([-1e-2, -1e-4, -1e-6, -1e-8, -1e-10, 0, 1e-10, 1e-8, 1e-6, 1e-4])
        ax.grid(axis="x", alpha=0.25)
    axes[0].set_ylabel("Наибольший прирост в выборке")
    handles, labels = axes[-1].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", ncols=4, fontsize=9, frameon=False)
    fig.savefig(out / "increments.png", dpi=180)
    plt.close(fig)


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8-sig"))
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    mp.mp.dps = 115
    mp.iv.dps = 85
    manifest(config, out, args.config)
    controls(config, out)
    print("STAGE controls", flush=True)
    cases = derivative_cases(config, out)
    directions = sample_directions(config, cases, out)
    print("STAGE derivatives", flush=True)
    variations = sample_variations(config, cases, directions, out)
    print("STAGE variations", flush=True)
    expansion(config, cases, directions, out)
    print("STAGE expansion", flush=True)
    tops = precision_checks(config, cases, directions, variations, out)
    print("STAGE precision", flush=True)
    summary = classification(config, cases, tops, out)
    plots(config, cases, summary, out)
    print("STAGE results", flush=True)


if __name__ == "__main__":
    run()

