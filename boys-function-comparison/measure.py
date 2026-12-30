#!/usr/bin/env python3
"""Makes all measurements of boys-function-timings/laptop and packs the results into one zip file.

    python3 measure.py ~/boys                       everything, about 45 minutes
    python3 measure.py ~/boys --only cpu            without the GPU
    python3 measure.py ~/boys --quick               a trial with short times, to see that everything works

It needs Linux on x86-64, or WSL. ~/boys is a checkout of boys, version 6.0.1 or newer. Nothing is written into it: builds and results go
into a folder beside it that is named after the version, such as boys-measurements-6.1.0. Steps that are finished are skipped if the script is started again.
README.md explains the steps.
"""

import argparse
import os
import pathlib
import platform
import re
import shutil
import subprocess
import sys
import time
import zipfile

HERE = pathlib.Path(__file__).resolve().parent
BENZENE = ["--molecule", "tools/molecules/benzene.xyz", "--basis", "tools/molecules/cc-pvdz.gbs"]
CALLS = {"dimer-quartets": [], "dimer-collected": ["--together", "64"],
         "benzene-quartets": BENZENE, "benzene-collected": [*BENZENE, "--together", "64"]}


def first_line(*command):
    try:
        return subprocess.run(command, capture_output=True, text=True).stdout.strip()
    except FileNotFoundError:
        return "not found"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("repo", type=pathlib.Path, help="the checkout of boys")
    parser.add_argument("--only", choices=["cpu", "gpu"], help="only this part")
    parser.add_argument("--quick", action="store_true", help="short times, into a folder of its own")
    parser.add_argument("--cpu", type=int, default=2, help="the processor core for the measurements (default 2)")
    parser.add_argument("--nvcc", help="the nvcc compiler (default: the one in PATH or in /usr/local/cuda/bin)")
    arguments = parser.parse_args()
    repo = arguments.repo.resolve()

    if platform.system() != "Linux" or platform.machine() != "x86_64":
        parser.error("this needs Linux on x86-64; on Windows use WSL")
    version = repo / "include" / "boys" / "version.hpp"
    found = re.search(r'kVersion = "(\d+)\.(\d+)\.(\d+)"', version.read_text(encoding="utf-8")) if version.is_file() else None
    if not found or tuple(map(int, found.groups())) < (6, 0, 1):
        parser.error(f"{repo} is not a checkout of boys 6.0.1 or newer")
    if arguments.cpu not in os.sched_getaffinity(0):
        parser.error(f"there is no processor core {arguments.cpu}; choose another one with --cpu")
    gpu = arguments.only != "cpu"
    cpu = arguments.only != "gpu"
    nvcc = arguments.nvcc or shutil.which("nvcc") or "/usr/local/cuda/bin/nvcc"
    if gpu and not shutil.which(nvcc):
        parser.error(f"there is no {nvcc}. Give its path with --nvcc, or leave the GPU out with --only cpu")
    for tool in ("cmake", "g++", "git"):
        if not shutil.which(tool):
            parser.error(f"there is no {tool}")

    name = "boys-measurements-" + ".".join(found.groups())
    work = repo.parent / (name + "-quick" if arguments.quick else name)
    results = work / "results"
    finished = work / "finished"
    results.mkdir(parents=True, exist_ok=True)
    finished.mkdir(exist_ok=True)
    failed = []

    def step(name, *commands, output=None):
        """Runs the commands of a step once. The last one writes to output."""
        mark = finished / name
        if mark.exists():
            print(f"{name}: finished before")
            return
        print(f"{name}: running since {time.strftime('%H:%M')}", flush=True)
        with open(work / f"log-{name}.txt", "w", encoding="utf-8") as log:
            for i, command in enumerate(commands):
                last = i == len(commands) - 1 and output
                target = open(results / output, "w", encoding="utf-8") if last else log
                done = subprocess.run([str(part) for part in command], cwd=repo, stdout=target,
                                      stderr=log if last else subprocess.STDOUT)
                if last:
                    target.close()
                if done.returncode != 0:
                    print(f"{name}: FAILED, see {log.name}")
                    failed.append(name)
                    return
        mark.touch()

    def seconds(usual):
        return "5" if arguments.quick else str(usual)

    python = sys.executable
    pinned = ["taskset", "-c", str(arguments.cpu)]

    # What was measured, and on what.
    about = [f"boys: {first_line('git', '-C', str(repo), 'log', '-1', '--format=%H %s')}",
             first_line("git", "-C", str(repo), "status", "--short"), first_line("uname", "-srm"), first_line("lscpu"),
             first_line("g++", "--version")]
    if gpu:
        about += [first_line("nvidia-smi"), first_line(nvcc, "--version")]
    (results / "machine.txt").write_text("\n\n".join(about) + "\n", encoding="utf-8")

    # 1. The calls of the two molecules.
    step("1-calls", *([python, "tools/molecule_calls.py", "--write", results / f"{name}.txt", *options]
                      for name, options in CALLS.items()))
    calls = {name: results / f"{name}.txt" for name in CALLS}

    # 2. This library and the others.
    compare = work / "compare"
    if cpu:
        files = [each for path in calls.values() for each in ("--calls-file", path)]
        step("2-compare-cpu", [python, HERE / "compare_libraries.py", "--boys", repo, "--into", compare, "--seconds", seconds(600), "--cpu",
                               arguments.cpu, *files])
    if gpu:
        step("2-compare-gpu", [python, HERE / "compare_libraries.py", "--boys", repo, "--into", compare, "--cuda", "--nvcc", nvcc,
                               *(["--seconds", "0.1"] if arguments.quick else [])])
    for name in ("report.md", "times.csv", "errors.csv", "integrals.csv", "report-cuda.md", "times-cuda.csv", "errors-cuda.csv"):
        if (compare / name).is_file():
            shutil.copy(compare / name, results / name)

    # 3. All options of this library: evenly spread arguments, and the calls of the molecules.
    build = work / "build"
    options = ["-DCMAKE_BUILD_TYPE=Release", "-DBOYS_BUILD_TESTS=OFF", "-DBOYS_BUILD_EXAMPLES=OFF"]
    if gpu:
        options += ["-DBOYS_BUILD_CUDA=ON", "-DCMAKE_CUDA_ARCHITECTURES=native", f"-DCMAKE_CUDA_COMPILER={shutil.which(nvcc)}"]
    targets = ["boys_probe"] * cpu + ["boys_probe_cuda"] * gpu
    step(f"3-build-probe-{arguments.only or 'both'}", ["cmake", "-S", repo, "-B", build, *options],
         ["cmake", "--build", build, "--parallel", "3", "--target", *targets])
    even = ["--orders", "0-8", "--x", "0-40"]
    runs = {"even": even, "even-busy": [*even, "--other-data", "2048"],
            **{name: ["--calls-file", path] for name, path in calls.items()}}
    if cpu:
        for name, options in runs.items():
            step(f"3-probe-cpu-{name}", [*pinned, build / "probe" / "boys_probe", *options, "--all", "--seconds", seconds(90),
                                         "--csv", results / f"probe-cpu-{name}.csv"], output=f"probe-cpu-{name}.txt")
    if gpu:
        for name in ("even", "dimer-collected", "benzene-collected"):
            step(f"3-probe-gpu-{name}", [build / "probe" / "boys_probe_cuda", *runs[name], "--all", "--seconds", seconds(90),
                                         "--csv", results / f"probe-gpu-{name}.csv"], output=f"probe-gpu-{name}.txt")

    # 4. The default and shorter sums.
    if cpu:
        program = work / "price_of_accuracy"
        step("4-price", ["g++", "-std=c++20", "-O3", "-DNDEBUG", "-march=native", "-I", repo / "include",
                         HERE / "price_of_accuracy.cpp", "-o", program],
             [*pinned, program, calls["dimer-quartets"], calls["dimer-collected"], seconds(60)], output="price.txt")

    # 5. The options in a kernel whose highest order is known to the compiler, with the test programs of boys.
    if gpu:
        tests = work / "build-tests"
        programs = [f"cuda_{family}" for family in range(3)]
        step("5-build-gpu-order-known",
             ["cmake", "-S", repo, "-B", tests, "-DCMAKE_BUILD_TYPE=Release", "-DBOYS_BUILD_TESTS=ON", "-DBOYS_BUILD_EXAMPLES=OFF",
              "-DBOYS_BUILD_CUDA=ON", "-DCMAKE_CUDA_ARCHITECTURES=native", f"-DCMAKE_CUDA_COMPILER={shutil.which(nvcc)}"],
             ["cmake", "--build", tests, "--parallel", "3", "--target", *programs])
        step("5-gpu-order-known", ["bash", "-c", 'set -e; for program in "$@"; do "$program"; done', "bash",
                                   *(tests / "tests" / program for program in programs)], output="gpu-order-known.txt")

    logs = sorted(work.glob("log-*.txt"))
    packed = work / f"{work.name}.zip"
    with zipfile.ZipFile(packed, "w", zipfile.ZIP_DEFLATED) as archive:
        for path in [*sorted(results.iterdir()), *logs]:
            archive.write(path, f"{work.name}/{path.name}")
    print(f"\nThe results: {packed}")
    if failed:
        print("These steps failed: " + ", ".join(failed) + ". Their logs are in the zip file. Start the "
              "script again after a repair. It repeats only these steps.")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
