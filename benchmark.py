"""Reproduce the Light vs fingerprint MITM benchmarks on one host."""
from array import array
from collections import defaultdict
from pathlib import Path
from random import Random
from statistics import median
import argparse
import hashlib
import json
import os
import platform
import subprocess


SOURCE = Path(__file__).resolve().parent
FLAGS = ["-O2", "-march=native", "-fopenmp", "-Wall", "-Wextra"]
MiB = 1 << 20


def words_for(digits):
    bits = int(digits * 3.33) + 8
    return next(words for words in (1, 2, 4, 8, 16, 32) if bits <= 64 * words)


def compile_bench(run_dir, words):
    binary = run_dir / f"bench_w{words}"
    command = ["gcc", *FLAGS, f"-DWORDS={words}", "-o", str(binary),
               str(SOURCE / "ssbench.c"), "-lm"]
    subprocess.run(command, check=True)
    return binary


def get_machine(cores):
    cpu = Path("/proc/cpuinfo").read_text()
    model = next(line.split(":", 1)[1].strip() for line in cpu.splitlines() if line.startswith("model name"))
    ram = next(line.split(":", 1)[1].strip() for line in Path("/proc/meminfo").read_text().splitlines()
               if line.startswith("MemTotal"))
    caches = subprocess.run(["getconf", "-a"], text=True, capture_output=True, check=True).stdout
    return {
        "cpu": model,
        "affinity": cores,
        "memory": ram,
        "cache_getconf": {line.split()[0]: int(line.split()[1]) for line in caches.splitlines()
                          if "CACHE_SIZE" in line and len(line.split()) == 2 and line.split()[1].isdigit()},
        "platform": platform.platform(),
        "gcc": subprocess.check_output(["gcc", "--version"], text=True).splitlines()[0],
        "compile_flags": FLAGS + ["-DWORDS=<width>", "-lm"],
    }


def make_case(run_dir, n, digits, seed, delta):
    rng = Random(seed)
    values = [rng.randint(10 ** (digits - 1), 10 ** digits - 1) for _ in range(n)]
    positions = rng.sample(range(n), n // 2)
    witness = sum(1 << position for position in positions)
    target = sum(values[i] for i in positions) + delta
    path = run_dir / f"n{n}_d{digits}_s{seed}_{'plus1' if delta else 'planted'}.txt"
    path.write_text(f"{n} {target}\n" + " ".join(map(str, values)) + "\n")
    return path, witness if delta == 0 else None


def read_masks(path):
    masks = array("Q")
    masks.frombytes(path.read_bytes())
    masks = sorted(masks)
    digest = hashlib.sha256()
    for mask in masks:
        digest.update(mask.to_bytes(8, "little"))
    return masks, digest.hexdigest()


def run_solver(binary, algorithm, path, parameter, cpus, mask_path=None):
    cmd = ["taskset", "-c", ",".join(map(str, cpus)), str(binary), algorithm, str(path), str(parameter)]
    if mask_path:
        cmd.append(str(mask_path))
    env = dict(os.environ, OMP_NUM_THREADS=str(len(cpus)), OMP_DYNAMIC="FALSE",
               OMP_PROC_BIND="close", OMP_PLACES="cores")
    result = subprocess.run(cmd, env=env, text=True, capture_output=True, timeout=600)
    if result.returncode:
        raise RuntimeError(f"{cmd!r} exited {result.returncode}: {result.stderr}")
    data = json.loads(result.stdout)
    assert data["threads"] == len(cpus), data
    data["parameter"] = parameter
    data["case"] = path.stem
    if mask_path:
        masks, data["masks_sha256"] = read_masks(mask_path)
        assert len(masks) == data["solutions"] and len(masks) == len(set(masks)), data
    else:
        masks = None
    return data, masks


def summarize(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[(row["case"], row["algo"], row["threads"], row["parameter"])].append(row)
    summary = []
    for (case, algo, threads, parameter), group in groups.items():
        seconds = [x["seconds"] for x in group]
        summary.append({
            "case": case, "algo": algo, "threads": threads, "parameter": parameter,
            "repetitions": len(seconds), "median_s": median(seconds),
            "min_s": min(seconds), "max_s": max(seconds),
            "peak_rss_mib": max(x["maxrss_mb"] for x in group),
            "table_bytes": max(x["table_bytes"] for x in group),
            "nodes": group[0]["nodes"], "lookups": group[0]["lookups"],
            "hits": group[0]["hits"], "candidates": group[0]["candidates"],
            "median_build_s": median(x.get("build_seconds", 0) for x in group),
            "solutions": group[0]["solutions"], "masks_sha256": group[0].get("masks_sha256"),
        })
    return summary


def primary_case(binary, path, witness, n, light_bits, cpus, repetitions, log):
    rows = []
    mask_path = path.with_suffix(".masks")
    expected = None

    def timed(algorithm, parameter):
        nonlocal expected
        row, masks = run_solver(binary, algorithm, path, parameter, cpus, mask_path)
        if expected is None:
            expected = masks
            if witness is not None:
                assert witness in masks, (path, witness)
        else:
            assert masks == expected, (path, algorithm, masks[:20], expected[:20])
        log.write(json.dumps(row) + "\n")
        rows.append(row)
        return row

    calibration = timed("light_t", light_bits)
    right = min(n // 2, 30)
    while right > 1 and (14 << right) > calibration["table_bytes"]:
        right -= 1
    for repeat in range(repetitions):
        if repeat == 0:
            timed("mitm_asym", right)
        elif repeat % 2:
            timed("mitm_asym", right)
            timed("light_t", light_bits)
        else:
            timed("light_t", light_bits)
            timed("mitm_asym", right)
    mask_path.unlink()
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--repetitions", type=int, default=3)
    parser.add_argument("--seeds", type=int, default=1)
    parser.add_argument("--digits", type=int, default=120)
    parser.add_argument("--sizes", type=int, nargs="+", default=[40, 44, 48, 52])
    parser.add_argument("--unsat", action="store_true", help="use target +1")
    args = parser.parse_args()
    run_dir = args.run_directory.resolve()
    run_dir.mkdir(parents=True, exist_ok=True)
    cores = sorted(os.sched_getaffinity(0))
    machine = get_machine(cores)
    (run_dir / "machine.json").write_text(json.dumps(machine, indent=2) + "\n")
    binary = compile_bench(run_dir, words_for(args.digits))
    raw = run_dir / "primary.jsonl"
    all_rows = []
    with raw.open("w", buffering=1) as log:
        for index in range(args.seeds):
            for n in args.sizes:
                seed = 1000 * n + args.digits + index
                path, witness = make_case(run_dir, n, args.digits, seed, args.unsat)
                rows = primary_case(binary, path, witness, n, 23 if n <= 44 else 26,
                                    cores[:1], args.repetitions, log)
                all_rows.extend(rows)
                for summary in summarize(rows):
                    print(json.dumps(summary), flush=True)
                (run_dir / "summary.json").write_text(json.dumps(summarize(all_rows), indent=2) + "\n")


if __name__ == "__main__":
    main()
