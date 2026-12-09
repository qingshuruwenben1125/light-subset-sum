"""Measure exact flat and tree residue tables on the original inputs."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

from benchmark import compile_bench, get_machine, run_solver, summarize


def run_cases(output, inputs, references):
    flat_files = sorted(inputs.glob("n52_d120_*planted.txt"))
    assert len(flat_files) == 6, "expected the six original n=52 inputs"
    paths = [(p, 26) for p in flat_files] + [
        (inputs / "n48_d120_s48120_plus1.txt", 26), (inputs / "n44_gcd240.txt", 23),
    ]
    cpus = sorted(os.sched_getaffinity(0))[:8]
    if len(cpus) != 8:
        raise RuntimeError("these comparisons expect eight available cores")
    (output / "machine.json").write_text(json.dumps(get_machine(cpus), indent=2) + "\n")

    binary = compile_bench(output, 8)
    source = Path(__file__).resolve().parent
    checker = output / "check_residue_tree"
    subprocess.run(["gcc", "-O2", "-march=native", "-fopenmp", "-DWORDS=8", "-Wall", "-Wextra",
                    "-o", str(checker), str(source / "check_residue_tree.c"), "-lm"], check=True)
    stats = subprocess.check_output([checker], text=True)
    (output / "validation.json").write_text(stats)
    print(stats.strip(), flush=True)

    def verify_pair(a, b):
        for key in ("solutions", "masks_sha256", "nodes", "lookups", "hits", "candidates"):
            assert a[key] == b[key], (key, a, b)

    collected = []
    with TemporaryDirectory() as temp, (output / "tree.jsonl").open("w", buffering=1) as log:
        mask_path = Path(temp) / "masks"
        for original, B in paths:
            start = len(collected)
            path = output / original.name
            if original != path:
                shutil.copyfile(original, path)
            previous = references.get(path.stem)
            for repeat in range(3):
                order = ("light_t", "light_tree") if repeat % 2 == 0 else ("light_tree", "light_t")
                pair = []
                for algo in order:
                    row, masks = run_solver(binary, algo, path, B, cpus, mask_path)
                    if previous is not None:
                        assert row["masks_sha256"] == previous, row
                    pair.append((row, masks))
                    collected.append(row)
                    log.write(json.dumps(row) + "\n")
                assert pair[0][1] == pair[1][1]
                verify_pair(pair[0][0], pair[1][0])
            for row in summarize(collected[start:]):
                print(json.dumps(row), flush=True)
            result = summarize(collected)
            (output / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    assert len(collected) == 48


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--references", type=Path, help="previous per-run JSONL log")
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    references = {}
    if args.references:
        for line in args.references.read_text().splitlines():
            row = json.loads(line)
            if row["algo"] == "light_t":
                references[row["case"]] = row["masks_sha256"]
    run_cases(output, args.inputs.resolve(), references)


if __name__ == "__main__":
    main()
