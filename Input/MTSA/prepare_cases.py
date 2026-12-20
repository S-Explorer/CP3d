#!/usr/bin/env python3
"""Generate Zhu & Hu (2023) PP/PW collision verification cases."""

import argparse
import json
import math
import re
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PRESETS = {
    "REF": (8, 8, 40),
    "S1": (16, 16, 80),
    "S2": (2, 2, 40),
    "MTSA": (1, 4, 40),
}
PHYSICS = {
    "PW": ("PWF4C40", "ParticleWallCollision", 0.003, 7800, 935, 0.01, 0.585, 500),
    "PP": ("TPC", "TwoParticleCollision", 0.0127, 7780, 1125, 0.045, 0.158, 100),
}
# Table 2: diameter (m), fluid density (kg/m^3), dynamic viscosity (Pa s), speed (m/s).
PW_TABLE = {
    6: (0.003, 965, 0.100, 0.231),
    15: (0.006, 965, 0.100, 0.288),
    27: (0.006, 965, 0.100, 0.519),
    60: (0.003, 953, 0.020, 0.462),
    100: (0.004, 953, 0.020, 0.577),
    152: (0.003, 935, 0.010, 0.585),
    193: (0.006, 953, 0.020, 0.742),
    742: (0.005, 920, 0.005, 0.856),
}
# Table 3 labels and speeds; the Stokes number is also independently computed.
PP_TABLE = {12.7: 0.059, 21.5: 0.099, 34.3: 0.158, 52.7: 0.243, 135.2: 0.623, 345: 1.591}


def set_parameter(text, key, value):
    pattern = rf"(?mi)^(\s*{key}\s*=\s*)[^!\r\n]+"
    text, count = re.subn(pattern, lambda match: match[1] + str(value) + (" " if match.string[match.end():match.end()+1] == "!" else ""), text)
    if count != 1:
        raise ValueError(f"Expected one {key} entry, found {count}")
    return text


def set_parameters(text, values):
    for key, value in values.items():
        text = set_parameter(text, key, value)
    return text


def contact_time(diameter, density, velocity):
    mass = math.pi * density * diameter**3 / 6
    # Steel/steel equivalent elasticity, Zhu & Hu Eq. (18).
    elasticity = math.pi * 200e9 / (2 * (1 + 0.3**2))
    return 7.894 * (mass**2 / (elasticity**2 * velocity * diameter)) ** 0.2


def generate(args):
    template, name, diameter, density, fluid_density, mu, velocity, fs = PHYSICS[args.kind]
    paper_st = args.paper_st if args.paper_st is not None else (152 if args.kind == "PW" else 34.3)
    if args.kind == "PW":
        if paper_st not in PW_TABLE:
            raise ValueError(f"PW Table 2 labels: {list(PW_TABLE)}")
        diameter, fluid_density, mu, velocity = PW_TABLE[paper_st]
    else:
        if paper_st not in PP_TABLE:
            raise ValueError(f"PP Table 3 labels: {list(PP_TABLE)}")
        velocity = PP_TABLE[paper_st]
    velocity = velocity if args.velocity is None else args.velocity
    if velocity <= 0:
        raise ValueError("Impact velocity must be positive")
    rf, ri, rm = PRESETS[args.variant]
    rf = rf if args.rf is None else args.rf
    ri = ri if args.ri is None else args.ri
    rm = rm if args.rm is None else args.rm
    if min(rf, ri, rm) <= 0 or not (ri / rf).is_integer() or not (rm / ri).is_integer():
        raise ValueError("Ri/Rf and Rm/Ri must be positive integers")
    nsubf, nsubc = int(ri / rf), int(rm / ri)
    if min(nsubf, nsubc) < 1:
        raise ValueError("Require Rm >= Ri >= Rf")

    tc = contact_time(diameter, density, velocity)
    dt = tc / rf
    resolution = args.resolution or (20 if args.mode == "paper" else 4)
    if resolution < 4:
        raise ValueError("Use at least four cells per diameter")
    stages = {"AB2": 1, "RK2": 2, "RK3": 3}[args.scheme]
    dem_steps = [nsubc] * stages
    if args.scheme == "RK3":
        dem_steps = [weight * math.ceil(nsubc / 5) for weight in (8, 2, 5)]
    rows = args.rows or (4 if args.mode == "paper" else 1)
    cols = args.cols or (4 if args.mode == "paper" else 1)
    if args.mode == "paper":
        lengths_dp = (12.8, 25.6, 12.8) if args.kind == "PW" else (6, 24, 6)
        if args.kind == "PW":
            duration = max(0.30, (lengths_dp[1] - 1.75) * diameter / velocity + 0.025 + 4 / fs + 0.10)
        else:
            duration = max(1.8, 15.5 * diameter / velocity + 0.025 + 4 / fs + 0.20)
    else:
        lengths_dp = (6, 8, 6)
        duration = (2.5 if args.mode == "dry" else 8.0) * tc
    if args.duration is not None:
        duration = args.duration
    if duration <= 0:
        raise ValueError("Duration must be positive")
    grid = tuple(round(length * resolution) for length in lengths_dp)
    if any(abs(n / resolution - length) > 1e-10 for n, length in zip(grid, lengths_dp)):
        raise ValueError("Resolution must give an integer uniform grid in the chosen domain")
    if min(rows, cols) < 1 or any(n % rows or n % cols for n in grid):
        raise ValueError("Grid dimensions must be divisible by MPI rows and columns")
    lx, ly, lz = (length * diameter for length in lengths_dp)
    nx, ny, nz = grid
    steps = math.ceil(duration / dt)
    visu = max(1, round(0.02 / dt)) if args.mode == "paper" else 1
    backup = max(1, round(0.1 / dt)) if args.mode == "paper" else steps
    trace_every = nsubc if args.mode == "paper" else 1
    if args.trace_every is not None:
        trace_every = args.trace_every
    if trace_every < 1:
        raise ValueError("Trace frequency must be positive")

    cfd = (ROOT / template / f"{name}.cfd").read_text()
    cfd = set_parameters(cfd, {
        "xlx": f"{lx:.15g}", "yly": f"{ly:.15g}", "zlz": f"{lz:.15g}",
        "nxc": nx, "nyc": ny, "nzc": nz, "nycSection": ny,
        "xnu": f"{mu / fluid_density:.16g}", "FluidDensity": fluid_density,
        "dtMax": f"{dt:.16g}", "ifirst": 1, "ilast": steps,
        "ischeme": stages, "IsImplicit": 0, "FFTW_plan_type": 2,
        "SaveVisu": visu, "BackupFreq": backup,
        "ivstats": max(1, round(0.002 / dt)) if args.mode == "paper" else steps,
        "saveStat": max(1, round(0.02 / dt)) if args.mode == "paper" else steps,
        "p_row": rows, "p_col": cols, "Cmd_LFile_Freq": max(1, steps // 20),
        "RestartFlag": "F",
    })

    acm = (ROOT / template / f"{name}.acm").read_text()
    # Replace the old MTSA and legacy TPC namelists with the runtime benchmark options.
    acm = re.split(r"(?mi)^&MTSAOptions\s*$", acm, maxsplit=1)[0]
    if "RestitutionCoe_t_PP" not in acm:
        acm = re.sub(r"(?mi)^(\s*RestitutionCoe_n_PP\s*=.*)$", r"\1\n  RestitutionCoe_t_PP = 0.34", acm)
    if "RestitutionCoe_t_PW" not in acm:
        acm = re.sub(r"(?mi)^(\s*RestitutionCoe_n_PW\s*=.*)$", r"\1\n  RestitutionCoe_t_PW = 0.34", acm)
    acm = set_parameters(acm, {
        "Density": density, "Diameter": diameter,
        "YoungsModulus_P": "200E9", "YoungsModulus_W": "200E9",
        "PoissonRatio_P": 0.3, "PoissonRatio_W": 0.3,
        "RestitutionCoe_t_PP": 0.34, "RestitutionCoe_t_PW": 0.34,
        "FrictionCoe_s_PP": 0.11, "FrictionCoe_k_PP": 0.11,
        "FrictionCoe_s_PW": 0.11, "FrictionCoe_k_PW": 0.11,
        "CF_Type": 3, "PI_Method": 1, "PRI_Method": 1,
        "nPartition": round(math.pi * resolution**2),
        "St_Crit": 5.0, "nplane": 1 if args.kind == "PW" else 0,
        "icouple": 1, "nForcingExtra": 2,
        "gravity": "0.0 -9.81 0.0" if args.kind == "PW" and args.mode == "paper" else "0.0 0.0 0.0",
        "nslab": ny // 4, "save_ID": "T", "save_LinVel": "T", "save_CntctForce": "T",
        "save_HighSt": "T", "DumpPrtclFlag": "F", "RestartFlag": "F",
        "Cmd_LFile_Freq": max(1, steps // 20) * nsubf * sum(dem_steps),
    })
    acm += f"""&MTSAOptions
    nSubF = {nsubf}
    nSubC = {nsubc}
    CollisionTest = {1 if args.kind == 'PP' else 2}
    velocity_in = {velocity:.16g}
    DryBenchmark = {'T' if args.mode == 'dry' else 'F'}
    StartWithImpactVelocity = {'T' if args.mode == 'quick' else 'F'}
    TraceEvery = {trace_every}
    LubCutoffPP = 0.025
    LubCutoffPW = {1.5 / resolution:.16g}
    LubRoughnessPP = 0.0001
    LubRoughnessPW = 0.0008
/
"""

    x, z = lx / 2, lz / 2
    if args.mode == "paper":
        ys = [ly - 0.75 * diameter] if args.kind == "PW" else [2 * diameter, 19 * diameter]
    else:
        gap = (0.25 if args.mode == "dry" else 0.5) * velocity * tc
        ys = [0.5 * diameter + gap] if args.kind == "PW" else [4 * diameter - diameter - gap, 4 * diameter]
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    (out / f"{name}.cfd").write_text(cfd)
    (out / f"{name}.acm").write_text(acm)
    coord_dir = out / "ACM" / "Restart"
    coord_dir.mkdir(parents=True)
    with (coord_dir / "SpheresCoord.dat").open("wb") as handle:
        for y in ys:
            handle.write(struct.pack("=5d", x, y, z, diameter, 1.0))
    metadata = {
        "kind": args.kind, "variant": args.variant, "mode": args.mode,
        "diameter": diameter, "density": density, "fluid_density": fluid_density,
        "dynamic_viscosity": mu, "velocity_in": velocity,
        "stokes": density * velocity * diameter / (9 * mu), "paper_stokes_label": paper_st,
        "dry_restitution": 0.97, "sampling_frequency": fs,
        "collision_time": tc, "Rf": rf, "Ri": ri, "Rm": rm,
        "dt": dt, "nSubF": nsubf, "nSubC": nsubc, "scheme": args.scheme,
        "grid": grid, "domain": [lx, ly, lz], "steps": steps,
        "dem_steps_per_stage_fpi": dem_steps,
        "rows": rows, "cols": cols, "trace_every": trace_every,
    }
    (out / "case.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(f"{out}: St={metadata['stokes']:.3f}, Tc={tc:.6g} s, dt={dt:.6g} s, "
          f"nSubF={nsubf}, nSubC={nsubc}, {steps} steps")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind", choices=PHYSICS)
    parser.add_argument("variant", choices=PRESETS)
    parser.add_argument("output", type=Path, help="New case directory")
    parser.add_argument("--mode", choices=("paper", "dry", "quick"), default="paper")
    parser.add_argument("--resolution", type=int, help="Cells per particle diameter")
    parser.add_argument("--paper-st", type=float, help="Stokes-number label from paper Table 2 or 3")
    parser.add_argument("--velocity", type=float, help="Prescribed/initial impact velocity in m/s")
    parser.add_argument("--rf", type=float)
    parser.add_argument("--ri", type=float)
    parser.add_argument("--rm", type=float)
    parser.add_argument("--scheme", choices=("AB2", "RK2", "RK3"), default="RK2")
    parser.add_argument("--rows", type=int)
    parser.add_argument("--cols", type=int)
    parser.add_argument("--duration", type=float)
    parser.add_argument("--trace-every", type=int)
    args = parser.parse_args()
    # The preset integers and optional overrides both participate in ratios.
    generate(args)


if __name__ == "__main__":
    main()
