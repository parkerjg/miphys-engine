"""Preflight or submit one BR200 run, then check it by local name or Slurm ID."""
import argparse
import json
import os
from pathlib import Path
import pwd
import re
import secrets
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
RECEIPTS = ROOT / "runs" / "submissions"


def save(path, record, *, new=False):
    # Link a complete record exclusively. An interruption around sbatch must
    # leave either an unused name or enough information to find the job.
    fd, filename = tempfile.mkstemp(dir=path.parent)
    tmp = Path(filename)
    try:
        with os.fdopen(fd, "w") as f:
            json.dump(record, f, indent=2)
            f.write("\n")
            f.flush()
            os.fsync(f.fileno())
        if new:
            os.link(tmp, path)
        else:
            os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def run(args, inputs, path):
    if args.submit and path.exists():
        raise SystemExit(f"Name already reserved. Run python3 examples/br200.py status {args.name}")
    acquire = args.action == "acquire"
    script = "examples/br200-hd.sbatch" if acquire else "examples/br200-reqon.sbatch"
    layout = [str(args.nodes), str(args.ranks_per_node), str(args.memory_gib)]
    commit = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    subprocess.run(["bash", script, "--check", "--layout", *layout, *inputs], check=True)
    if not args.submit:
        print("Preflight passed. No job submitted. Add --submit before -- to submit.")
        return

    hm = (any(x in inputs for x in ("--listmode", "--geant4-project")) if acquire
          else inputs[0].lower().endswith(".zip"))
    prefix = ("hm_inline" if hm else "hd_inline") if acquire else ("hm_reqon" if hm else "reqon")
    job = prefix + "_" + secrets.token_hex(5)
    command = ["sbatch", "--parsable", "--account", args.account, "--job-name", job,
               "--nodes", layout[0], "--ntasks-per-node", layout[1], "--mem", layout[2] + "G",
               "--time", f"{args.hours:02}:00:00", "--output=%x-%j.log", script, *inputs]
    record = dict(job=job, start=time.time(), command=command, commit=commit, id=None)
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        save(path, record, new=True)
    except FileExistsError:
        raise SystemExit(f"Name already reserved. Run python3 examples/br200.py status {args.name}")
    print(f"Reserved {path}. Check with python3 examples/br200.py status {args.name}", flush=True)
    result = subprocess.run(command, stdout=subprocess.PIPE, text=True,
                            env=dict(os.environ, MIPHYS_SUBMITTED_COMMIT=commit))
    match = re.fullmatch(r"([0-9]+)(?:;[^\s;]+)?", result.stdout.strip())
    if result.returncode or not match:
        raise SystemExit(f"Submission unconfirmed ({result.stdout.strip()!r}). Check status before any new submission.")
    record["id"] = match[1]
    print("SUBMITTED", job, record["id"], flush=True)
    save(path, record)


def show_files(work, name, job_id):
    managed = re.fullmatch(r"(?:h[dm]_inline|(?:h[dm]_)?reqon)_[0-9a-f]{10}", name)
    log = work / f"{name}-{job_id}.log"
    logs = [log] if managed else sorted(work.glob(f"*-{job_id}.log"))
    for filename in logs:
        if not filename.is_file():
            continue
        print(filename)
        with filename.open("rb") as f:
            f.seek(max(0, f.seek(0, os.SEEK_END) - 32768))
            print("\n".join(f.read().decode(errors="replace").splitlines()[-20:]))
    runs = work / "runs"
    folders = [runs / job_id / "acq", runs / f"reqon-{job_id}"]
    if not managed and not any(p.is_dir() for p in folders):
        folders = sorted(runs.glob(f"*-{job_id}"))
    for folder in folders:
        for batch in (folder / "ab6" / "batch-status.json", folder / "batch-status.json"):
            if batch.is_file():
                print(batch)
                data = json.loads(batch.read_bytes())
                print(json.dumps(data, indent=2))
                if data.get("stage") == "complete":
                    count = data.get("count", 0) - int(batch.parent != folder)
                    for i in range(1, min(count, 16)+1):
                        directory = folder if count == 1 and batch.parent == folder else folder/f"recon-{i:02}"
                        report_recon(directory, data)
                break


def report_recon(folder, batch):
    # Metadata only. Do not reread a listmode archive or scientific volume.
    try:
        s = json.loads((folder/"summary.json").read_bytes())
        r = json.loads((folder/"reqon-readout.json").read_bytes())
        corrections = json.loads((folder/"request.json").read_bytes())["corrections"]
        same = (s["complete"] and s["measuredSha"] and s["measuredSha"] == batch["measuredSha"]
                and r["readoutSha256"] == s["readoutSha"] == batch["readoutSha256"]
                and r["action"] == "reused" and r["acquisitionSeconds"] == 0)
        print(f"{folder.name} | {s['completedUpdates']} updates | #12 {s['empiricalDetectorCorrection']} "
              f"| AC {s['attenuationCorrection']} | randoms {corrections.get('randoms', False)} "
              f"| {s.get('measurementAccess', 'legacy')} | same measurement {bool(same)}")
        if not same:
            print("WARNING. Check the measurement receipts before comparing these images.")
    except (OSError, ValueError, KeyError, TypeError) as error:
        print(f"Could not confirm reuse in {folder}. {error}")


def status(name, path):
    record = None
    job_id = name
    if not name.isdigit():
        if not path.is_file():
            raise SystemExit(f"No receipt at {path}. Preflight alone submits nothing.")
        record = json.loads(path.read_text())
        job_id = record["id"]
    user = pwd.getpwuid(os.getuid()).pw_name
    if job_id:
        query = ["-j", job_id]
    else:
        start = time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(record["start"] - 300))
        query = ["-S", start, "--name", record["job"]]
    rows = subprocess.check_output(
        ["sacct", "-nPX", "-u", user, *query,
         "--format=JobIDRaw,User,JobName,State,Elapsed,AllocCPUS,ExitCode,WorkDir"], text=True)
    matches = []
    for line in rows.splitlines():
        fields = line.split("|", 7)
        if len(fields) != 8:
            continue
        jid, owner, job, state, elapsed, cpus, exit_code, directory = fields
        if not jid.isdigit() or owner != user or (job_id and job_id != jid):
            continue
        if record and (job != record["job"] or Path(directory).resolve() != ROOT):
            continue
        matches.append(fields)
    if len(matches) != 1:
        key = job_id or record["job"]
        raise SystemExit(f"{key} has {len(matches)} matching records. Check squeue and sacct. No resubmission.")
    jid, _, job, state, elapsed, cpus, exit_code, directory = matches[0]
    print(f"Slurm {jid} {job} {state} | {elapsed} | CPUs {cpus} | ExitCode {exit_code}", flush=True)
    if not job_id:
        record["id"] = jid
        save(path, record)
    if Path(directory).is_absolute():
        show_files(Path(directory), Path(job).name, jid)


def main(argv):
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False,
                                     epilog="Put the script inputs after --. Names are unique within this checkout.")
    parser.add_argument("action", choices=["acquire", "reqon", "status"])
    parser.add_argument("name", help="run name, or Slurm job ID for status")
    parser.add_argument("--account")
    parser.add_argument("--nodes", type=int, default=16)
    parser.add_argument("--ranks-per-node", type=int, default=48)
    parser.add_argument("--memory-gib", type=int, default=240)
    parser.add_argument("--hours", type=int, default=8)
    parser.add_argument("--submit", action="store_true", help="submit only after successful preflight")
    boundary = argv.index("--") if "--" in argv else len(argv)
    args = parser.parse_args(argv[:boundary])
    inputs = argv[boundary + 1:]
    if Path.cwd() != ROOT:
        parser.error(f"Run from {ROOT}")
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,79}", args.name) or (
            args.name.isdigit() and args.action != "status"):
        parser.error("Use a short alphanumeric name with optional dots, underscores or hyphens. IDs are for status.")
    path = RECEIPTS / (args.name + ".json")
    if args.action == "status":
        if len(argv) != 2:
            parser.error("Use status NAME or status JOBID")
        status(args.name, path)
    else:
        if not inputs or inputs[0].startswith("-") or not args.account:
            parser.error("Supply --account ACCOUNT [--submit] -- INPUT [more inputs]")
        if min(args.nodes, args.ranks_per_node, args.memory_gib, args.hours) < 1:
            parser.error("Resources must be positive integers.")
        run(args, inputs, path)


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        raise SystemExit(str(exc))
