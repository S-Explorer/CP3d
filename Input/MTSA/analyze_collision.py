#!/usr/bin/env python3
"""Measure the first PP/PW collision from the MTSA particle traces."""

import argparse
import json
from pathlib import Path

import numpy as np


def crossing(time, gap, i):
    fraction = -gap[i - 1] / (gap[i] - gap[i - 1])
    return time[i - 1] + fraction * (time[i] - time[i - 1])


def load_trace(case, particle):
    trace = np.loadtxt(case / "ACM" / "Results" / f"Collision_{particle:04}.dat", ndmin=2)
    if trace.shape[1] != 18 or not np.isfinite(trace).all() or len(trace) < 2:
        raise ValueError(f"Invalid or incomplete particle {particle} trace in {case}")
    if np.any(np.diff(trace[:, 0]) <= 0):
        raise ValueError(f"Particle {particle} trace times must be strictly increasing")
    return trace


def analyze(case):
    metadata = json.loads((case / "case.json").read_text())
    p1 = load_trace(case, 1)
    time = p1[:, 0]
    radius = p1[:, 4]
    if metadata["kind"] == "PP":
        p2 = load_trace(case, 2)
        if p2.shape != p1.shape or not np.allclose(p2[:, 0], time, rtol=0, atol=1e-13):
            raise ValueError("PP traces are not synchronized")
        separation = p2[:, 1:4] - p1[:, 1:4]
        domain = np.asarray(metadata["domain"])
        separation -= domain * np.rint(separation / domain)
        distance = np.linalg.norm(separation, axis=1)
        normal = separation / distance[:, None]
        gap = distance - radius - p2[:, 4]
        approach_velocity = np.sum((p1[:, 5:8] - p2[:, 5:8]) * normal, axis=1)
        mass = metadata["density"] * np.pi * metadata["diameter"] ** 3 / 6
        momentum = mass * (p1[:, 5:8] + p2[:, 5:8])
        momentum_error = np.max(np.linalg.norm(momentum - momentum[0], axis=1)) / (mass * metadata["velocity_in"])
    else:
        gap = p1[:, 2] - radius
        approach_velocity = -p1[:, 6]
        momentum_error = None

    result = {
        "case": str(case), "kind": metadata["kind"], "mode": metadata["mode"],
        "variant": metadata["variant"], "stokes_nominal": metadata["stokes"],
        "samples": len(time), "minimum_gap_over_D": float(gap.min() / metadata["diameter"]),
        "status": "no contact resolved",
    }
    if momentum_error is not None and metadata["mode"] == "dry":
        result["relative_momentum_error"] = float(momentum_error)
    contact_indices = np.flatnonzero((gap[:-1] > 0) & (gap[1:] <= 0)) + 1
    if len(contact_indices) == 0:
        return result, time, gap, approach_velocity, metadata
    i = contact_indices[0]
    tc_start = crossing(time, gap, i)
    result.update(status="contact ongoing", contact_start=float(tc_start))
    escape_indices = np.flatnonzero(gap[i + 1:] > 0)
    if len(escape_indices) == 0:
        return result, time, gap, approach_velocity, metadata
    j = i + 1 + escape_indices[0]
    tc_end = crossing(time, gap, j)
    incoming = np.interp(tc_start, time, approach_velocity)
    outgoing = -np.interp(tc_end, time, approach_velocity)
    duration = tc_end - tc_start
    result.update(
        status="first contact resolved", contact_end=float(tc_end),
        collision_duration=float(duration),
        duration_over_nominal_Tc=float(duration / metadata["collision_time"]),
        duration_over_impact_Tc=float(duration / metadata["collision_time"] *
                                      (incoming / metadata["velocity_in"]) ** 0.2) if incoming > 0 else None,
        max_overlap_over_D=float(-gap[i:j].min() / metadata["diameter"]),
        incoming_contact_speed=float(incoming), outgoing_contact_speed=float(outgoing),
        contact_restitution=float(outgoing / incoming) if incoming > 0 else None,
    )
    if metadata["mode"] == "dry":
        result["relative_restitution_error"] = abs(result["contact_restitution"] - metadata["dry_restitution"]) / metadata["dry_restitution"]
    else:
        sample_offset = 1 / metadata["sampling_frequency"]
        before, after = tc_start - sample_offset, tc_start + sample_offset
        if time[0] <= before < after <= time[-1]:
            wet_in = np.interp(before, time, approach_velocity)
            wet_out = -np.interp(after, time, approach_velocity)
            result["wet_restitution"] = float(wet_out / wet_in) if wet_in > 0 else None
        else:
            result["wet_restitution"] = None
    return result, time, gap, approach_velocity, metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=Path, nargs="+")
    parser.add_argument("--plot", type=Path, help="Save normalized collision trajectories")
    parser.add_argument("--check-dry", action="store_true", help="Exit with error if a dry collision fails verification")
    parser.add_argument("--tolerance", type=float, default=0.001, help="Relative dry restitution tolerance")
    args = parser.parse_args()
    failed = False
    if args.plot:
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(2, 1, sharex=True, figsize=(8, 6))
    for case in args.cases:
        result, time, gap, velocity, metadata = analyze(case)
        print(json.dumps(result, indent=2))
        if args.check_dry:
            failed |= (metadata["mode"] != "dry" or result["status"] != "first contact resolved"
                       or result.get("relative_restitution_error", np.inf) > args.tolerance
                       or abs(result.get("duration_over_nominal_Tc", 0) - 1) > 0.03
                       or result.get("relative_momentum_error", 0) > 1e-10)
        if args.plot:
            reference = result.get("contact_start", time[0])
            normalized_time = (time - reference) / metadata["collision_time"]
            axes[0].plot(normalized_time, gap / metadata["diameter"], label=case.name)
            axes[1].plot(normalized_time, velocity / metadata["velocity_in"], label=case.name)
    if args.plot:
        axes[0].set_ylabel("Gap / D")
        axes[1].set_ylabel("Approach velocity / impact velocity")
        axes[1].set_xlabel("(t - contact start) / Tc")
        axes[0].legend()
        fig.tight_layout()
        fig.savefig(args.plot, dpi=180)
    if failed:
        raise SystemExit("Dry collision verification failed")


if __name__ == "__main__":
    main()
