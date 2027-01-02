"""Command-line adapter for the HD and HM acquisition and ReQon stage contracts."""
import argparse
from contextlib import ExitStack
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

from build import RUNTIME, verify, check_build, sha

sys.path.insert(0, str(RUNTIME))
from execution import load_plan
from site_math import subset_schedule


def read(path):
    return json.loads(path.read_bytes())


def plan(folders, scanning, input_path, runtime_sha):
    if len(set(folders)) != len(folders):
        raise ValueError("Repeated stage folder")
    stages = []
    initial = None
    for i, folder in enumerate(folders):
        files = {"request": folder / "request.json", "scanner": folder / "scanner-plan.json",
                 "execution": folder / "execution.json"}
        if any((folder / name).exists() for name in
               ("complete", "summary.json", "progress.json", "batch-status.json",
                "engine-run.json", "reconstruction.nii", "reqon-readout.json")):
            raise ValueError(f"Use a fresh stage directory. Output already exists in {folder}")
        spec, _ = load_plan(files["execution"])
        request = read(files["request"])
        subset_schedule(request['iterations'], request['subsets'])
        if spec["mode"] not in ("conventional", "ultrafast", "onfly"):
            raise ValueError("Use one explicit HD execution strategy")
        if spec["scannerRun"] != str(folder) or spec["scannerPlan"] != str(files["scanner"]):
            raise ValueError(f"Recreate this stage at its final absolute location: {folder}")
        parent = Path(request["acquisition"]).resolve(strict=True)
        y = Path(spec["matchedReadout"])
        if initial is None:
            initial, acq, measurement = spec, parent, y
        if parent != acq or y != measurement:
            raise ValueError("Each stage must reference the same acquisition and readout")
        stages.append(dict(folder=str(folder), **{k: sha(p) for k, p in files.items()}))
    q = read(acq / "request.json")
    if q.get("kind") != "acquisition" or q.get("mcAbsolute") or q.get("mcExperiment"):
        raise ValueError("Use a sealed Engine acquisition or import the original MIPHYS listmode ZIP")
    if q.get('mergedProjectorV286',{}).get('onFlyPairs') and initial['mode'] != 'onfly':
        raise ValueError("A pair-only acquisition requires On-the-fly")
    if scanning:
        if folders[0] != acq / "ab6" or measurement.parent.resolve() != acq:
            raise ValueError("Acquisition requires the native <acquisition>/ab6 stage and local readout")
        if measurement.exists() or (acq / "ab6-measurement.json").exists() or (acq / "complete").exists():
            raise ValueError("Acquisition already exists. Use reqon.py or a fresh acquisition directory.")
        if not q.get("ramPlan") and not q.get('nativeActivitySha256') and not (acq / "truth.npy").is_file():
            raise ValueError("Missing prepared native activity grid truth.npy")
    else:
        if input_path and input_path.resolve() != measurement.resolve():
            raise ValueError("Selected input differs from the execution plan")
        data = read(measurement / "blocks.json")
        if data.get("complete") is not True or not data.get("blocks"):
            raise ValueError("Incomplete measurement dataset")
        if data["identity"]["acquisitionRequestSha"] != sha(acq / "request.json"):
            raise ValueError("Readout metadata differs from the frozen acquisition")
    sealed = (acq / "ab6-measurement.json").is_file()
    if not scanning and q.get("inlineAb6Version") and not sealed:
        raise ValueError("Missing acquisition measurement seal")
    config = dict(stages=stages, acquire=scanning, generate=scanning, runtime=runtime_sha,
                  strategy=initial["mode"], background=bool(scanning and any(q.get("acquisitionPhysics", {}).get(k)
                      for k in ("scatter", "randoms", "rateEffects"))), inlineSource=scanning or sealed)
    config["batchId"] = hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest()
    return config, initial, measurement


def main(scanning):
    p = argparse.ArgumentParser(description="MIPHYS v0.12 HD and HM " +
                                ("acquisition, with optional inline OSEM" if scanning else "OSEM reconstruction"))
    p.allow_abbrev = False
    p.add_argument("stage", nargs="?", type=Path, help="Legacy prepared AB6 stage directory")
    p.add_argument("--then", action="append", type=Path, default=[], metavar="STAGE",
                   help="Prepared stages only. Append a reconstruction stage (repeatable)")
    p.add_argument("--scanner", type=Path, help="Scanner JSON for file-mode inputs. Omit for a sealed WEBWORLD acquisition.")
    p.add_argument("--prepared", type=Path, help="Existing matching sorted coincidence directory for a listmode ZIP")
    if scanning:
        p.add_argument("--method", choices=("discrete", "geant4"), help="Defaults to discrete unless Geant4 inputs are supplied")
        p.add_argument("--geant4-project", type=Path, help="MIPHYS Geant4 export directory")
        p.add_argument("--geant4-executable", type=Path, help="Trusted miphys_g4 executable built for this export")
        p.add_argument("--listmode", type=Path, help="Import MIPHYS listmode instead of launching Geant4")
    else:
        p.add_argument("--acquisition-settings", type=Path, help="Acquisition definition for direct listmode import")
    p.add_argument("--source", type=Path, help="Source JSON and activity grid")
    p.add_argument("--scene", type=Path, help="Physical grid, placement and optional attenuation map JSON")
    p.add_argument("--support-background-cm-inv", type=float, metavar="MU",
                       help="Allow surface contact with a support. Declare the exact exterior coefficient in cm^-1")
    if scanning:
        p.add_argument("--recon", action="append", type=Path, default=[], metavar="RECIPE",
                       help="Run this reconstruction in the acquisition allocation (repeatable, in order)")
    else:
        p.add_argument("--input", type=Path, help="Engine acquisition, sealed WEBWORLD readout or MIPHYS listmode ZIP")
    p.add_argument("--settings", type=Path, action="store" if scanning else "append",
                   help="Acquisition settings" if scanning else "OSEM recipe (repeat in execution order)")
    p.add_argument("--output", type=Path, help="New output directory")
    p.add_argument("--strategy", choices=("onfly", "ultrafast", "conventional", "streaming"),
                   help="Projection strategy (default onfly)")
    p.add_argument("--projector", type=Path, help="Existing V2 weights directory for stored projection")
    p.add_argument("--nodes", type=int, help="MPI node count (default 1)")
    p.add_argument("--ranks-per-node", type=int, help="MPI ranks per node (default 1)")
    p.add_argument("--memory-gib", type=int, help="Planning budget in GiB per node (default 8)")
    p.add_argument("--trace", action="store_true", help="Save sensitivities and every OSEM update (large)")
    p.add_argument("--check", action="store_true", help="Validate inputs and estimate the layout without executing")
    p.add_argument("--mpi", action="store_true", help="Already running under mpiexec or srun")
    args = p.parse_args()
    if args.stage is None:
        if not scanning:
            if args.input and args.input.is_file():
                if not args.settings or not args.acquisition_settings:
                    p.error("Listmode ReQon requires --acquisition-settings and at least one --settings recipe")
                # Reuse the ordinary ingestion and inline path. Never launch transport in ReQon.
                args.listmode, args.recon, args.settings = args.input, args.settings, args.acquisition_settings
                args.method, args.geant4_project, args.geant4_executable = "geant4", None, None
                scanning = True
            elif any(v is not None for v in (args.source, args.scene, args.acquisition_settings,
                                              args.support_background_cm_inv, args.prepared)):
                p.error("Sealed measurements already contain the acquisition definition")
        if scanning:
            launch_g4 = args.geant4_project is not None or args.geant4_executable is not None
            transport = args.listmode is not None or launch_g4
            if args.method is None:
                args.method = "geant4" if transport else "discrete"
            if (args.method == "geant4") != transport or (launch_g4 and
                    (args.listmode or not args.geant4_project or (not args.geant4_executable and not args.check))):
                p.error("Use --listmode or --geant4-project. Launching transport requires --geant4-executable.")
            if args.prepared and not args.listmode:
                p.error("--prepared requires a listmode ZIP")
        if args.then:
            p.error("--then is only for prepared stages. Use --recon with acquisition files.")
        for name in ("settings", "output", *(("scanner", "source") if scanning else ("input",))):
            if getattr(args, name) is None:
                p.error("File mode requires --" + name)
        for name, default in (("nodes", 1), ("ranks_per_node", 1), ("memory_gib", 8)):
            if getattr(args, name) is None:
                setattr(args, name, default)
            if getattr(args, name) < 1:
                p.error("Resource values must be positive integers")
        args.strategy = "conventional" if args.strategy == "streaming" else args.strategy or "onfly"
        for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
            os.environ[key] = "1"
        os.environ.update(OMP_DYNAMIC="FALSE", OMP_WAIT_POLICY="PASSIVE")
        from miphys.runner import launch
        try:
            return launch(args, scanning, plan)
        except (OSError, ValueError, KeyError, TypeError, RuntimeError, MemoryError) as exc:
            p.error(str(exc))
    if any(getattr(args, field, None) is not None for field in
           ("method", "listmode", "geant4_project", "geant4_executable", "prepared", "acquisition_settings",
            "scanner", "source", "scene", "support_background_cm_inv", "settings", "output", "strategy", "projector",
            "nodes", "ranks_per_node", "memory_gib")) or getattr(args, "recon", None):
        p.error("Use file arguments or an existing stage, separately")
    folders = [x.resolve() for x in [args.stage] + args.then]
    rank = next((os.environ[k] for k in ("OMPI_COMM_WORLD_RANK", "PMI_RANK", "SLURM_PROCID")
                 if k in os.environ), None)
    worker = args.mpi or any(k in os.environ for k in ("OMPI_COMM_WORLD_RANK", "PMI_RANK"))
    try:
        release = verify() if rank in (None, "0") else sha(RUNTIME / "SHA256SUMS")
        config, spec, readout = plan(folders, scanning, getattr(args, "input", None), release)
        if scanning and read(Path(read(folders[0] / "request.json")["acquisition"]) / "request.json").get("monteCarlo"):
            raise ValueError("Use file mode to create an HM measurement")
        n = spec["nodes"] * spec["ranksPerNode"]
        if args.check:
            print(f"Plan OK | {n} ranks | {config['strategy']} | readout {readout}")
            return
        if rank in (None, "0"):
            check_build()
        for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
            os.environ[key] = "1"
        os.environ.update(OMP_DYNAMIC="FALSE", OMP_WAIT_POLICY="PASSIVE")
        if not worker:
            if spec["nodes"] != 1:
                p.error("Use your site's MPI launcher and pass --mpi for a multi-node plan")
            command = ["mpiexec", "-n", str(n), sys.executable, "-u",
                       str(Path(sys.argv[0]).resolve()), "--mpi", *sys.argv[1:]]
            sys.exit(subprocess.call(command))
        from engine_v02 import execute
        with ExitStack() as stack:
            if rank == "0":
                for folder in sorted(folders):
                    handle = stack.enter_context((folder / "execution.json").open("rb"))
                    fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    if (folder / "engine-run.json").exists():
                        raise ValueError(f"Stage already started: {folder}")
            execute(config, folders[0], trace=args.trace)
    except (OSError, KeyError, TypeError, ValueError) as exc:
        p.error(str(exc))
