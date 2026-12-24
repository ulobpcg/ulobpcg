"""Peak memory of lobpcg.m in MATLAB and GNU Octave, and optionally of SciPy's
lobpcg, on the scenarios of benchmark_lobpcg_memory.m.

For each program and scenario, a fresh process builds the problem, prints a
line MARK1, runs lobpcg and prints a line MARK2. This driver reads, from
outside, the committed memory of the process at MARK1 and its peak at MARK2,
and reports their difference in blocks of n * blockSize doubles: the arrays
that lobpcg holds at its peak, temporaries included, beyond the problem and
the initial vectors. A process records its peak over everything it ran, so
each run needs its own. On Windows the committed memory is the private bytes
and its peak the peak pagefile usage that Windows keeps for each process; on
Linux it is the resident set size and its peak (VmHWM), which count only
memory written to; other systems are not supported. The setup of a run,
before MARK1, has its own transient
peak, reported as "setup"; the peak of a run is valid only if higher.

Why MATLAB and GNU Octave peak differently is explained in the help text of
benchmark_lobpcg_memory.m and in README.md.

Usage, from this folder:
    python benchmark_lobpcg_memory.py [--programs matlab,octave,scipy]
        [--scenarios normalB,normal,reductionB,reductionYB,reduction,largeB]
        [--n 2000000] [--block-size 8] [--max-iterations 4]
        [--large-n 6000] [--large-block-size 1000] [--large-max-iterations 3]
        [--scipy-lobpcg PATH/TO/lobpcg.py]

The executables are BLOPEX_MATLAB, BLOPEX_OCTAVE and BLOPEX_PYTHON if set,
otherwise matlab, octave-cli and the Python running this script. The SciPy
runs use the installed SciPy, or the lobpcg.py given by --scipy-lobpcg, e.g.
that of a pull request. Each program gets the JSON baseline
benchmark_lobpcg_memory_reference_<program>.json beside this file, written
if absent and never overwritten, and benchmark_lobpcg_memory_reference_
<program>_diff.json, overwritten with the current results and their
differences from the baseline. A SciPy run with --scipy-lobpcg writes
neither: its results are compared with the baseline of the installed SciPy,
if there is one, and only printed. Needs psutil.
"""
import argparse
import datetime
import importlib.util
import json
import os
import platform
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SCENARIOS = ["normalB", "normal", "reductionB", "reductionYB", "reduction", "largeB"]


def make_initial_vectors(row_count, column_count, seed):
    """The vectors of make_initial_vectors in the .m benchmarks, bitwise."""
    import numpy as np
    modulus = 67108859.0
    vectors = np.zeros((row_count, column_count))
    for column in range(column_count):
        indices = column * row_count + np.arange(1, row_count + 1, dtype=float)
        state1 = np.mod(indices * 48271 + float(seed) * 69621, modulus)
        state1 = np.mod(state1 * state1 + indices + 12345, modulus)
        state2 = np.mod(state1 * state1 + state1 + 67890, modulus)
        state3 = np.mod(state2 * state2 + state1 + 54321, modulus)
        vectors[:, column] = 2 * ((state1 / modulus - 0.5)
                                  + (state2 / modulus - 0.5)
                                  + (state3 / modulus - 0.5))
    return vectors


def run_scipy(scenario, n, block_size, max_iterations, lobpcg_path):
    """One SciPy run, the scenario of benchmark_lobpcg_memory.m."""
    import warnings

    import numpy as np
    import scipy
    import scipy.sparse as sp
    if lobpcg_path:
        spec = importlib.util.spec_from_file_location("lobpcg_variant", lobpcg_path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        lobpcg = module.lobpcg
    else:
        from scipy.sparse.linalg import lobpcg

    def lap(m):
        return sp.diags([-1.0, 2.0, -1.0], [-1, 0, 1], (m, m), format="csr")

    def mass(m):
        return sp.diags([1 / 6, 2 / 3, 1 / 6], [-1, 0, 1], (m, m), format="csr")

    B = Y = None
    if scenario in ("normalB", "normal", "largeB"):
        A = lap(n)
        if scenario.endswith("B"):
            B = mass(n)
        X = make_initial_vectors(n, block_size, 1)
    else:
        d = 2 * block_size - 1
        A = sp.block_diag((lap(d), lap(n - d)), format="csr")
        if scenario.endswith("B"):
            B = sp.block_diag((mass(d), mass(n - d)), format="csr")
        X = np.zeros((n, block_size))
        X[:d] = make_initial_vectors(d, block_size, 1)
        if "Y" in scenario:
            Y = np.zeros((n, 2))
            Y[n - 2, 0] = Y[n - 1, 1] = 1.0
    print("MARK1", flush=True)
    time.sleep(2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        eigenvalues, _ = lobpcg(A, X, B=B, Y=Y, tol=1e-300,
                                maxiter=max_iterations - 1, largest=False)
    version = f"SciPy_{scipy.__version__}" + ("_" + os.path.basename(lobpcg_path)
                                             if lobpcg_path else "")
    threads = os.environ.get("OPENBLAS_NUM_THREADS", "default")
    print(f"MARK2 {version} threads={threads} lambda1={eigenvalues[0]:.6g}",
          flush=True)
    time.sleep(2)


def command(program, scenario, n, block_size, max_iterations, lobpcg_path):
    call = f"benchmark_lobpcg_memory('{scenario}', {n}, {block_size}, {max_iterations})"
    if program == "matlab":
        return [os.environ.get("BLOPEX_MATLAB", "matlab"), "-sd", HERE, "-batch", call]
    if program == "octave":
        folder = HERE.replace("\\", "/")
        return [os.environ.get("BLOPEX_OCTAVE", "octave-cli"), "--quiet", "--eval",
                f"cd('{folder}'); {call}"]
    args = [os.environ.get("BLOPEX_PYTHON", sys.executable), os.path.abspath(__file__),
            "--run", scenario, str(n), str(block_size), str(max_iterations)]
    return args + (["--scipy-lobpcg", lobpcg_path] if lobpcg_path else [])


def memory_of(process_tree):
    """(committed, peak) bytes of the largest process of the tree."""
    import psutil
    best = None
    for proc in process_tree:
        try:
            if platform.system() == "Windows":
                info = proc.memory_info()
                current, peak = info.private, info.peak_pagefile
            else:
                with open(f"/proc/{proc.pid}/status") as f:
                    status = f.read().split("\n")
                fields = {s.split(":")[0]: s.split(":")[1] for s in status if ":" in s}
                current = int(fields["VmRSS"].split()[0]) * 1024
                peak = int(fields["VmHWM"].split()[0]) * 1024
        except (psutil.Error, OSError, KeyError):
            continue
        if best is None or current > best[0]:
            best = (current, peak)
    return best


def measure(program, scenario, n, block_size, max_iterations, lobpcg_path):
    import psutil
    proc = subprocess.Popen(command(program, scenario, n, block_size, max_iterations,
                                    lobpcg_path),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    root = psutil.Process(proc.pid)
    marks, output = {}, []
    for line in proc.stdout:
        line = line.rstrip()
        if line.startswith(("MARK1", "MARK2")):
            tree = [root] + root.children(recursive=True)
            current, peak = memory_of(tree)
            if line.startswith("MARK1"):
                marks["live"], marks["setup_peak"] = current, peak
            else:
                marks["peak"], marks["info"] = peak, line.split()[1:]
        elif line.strip():
            output.append(line)
    proc.wait()
    if "peak" not in marks:
        raise RuntimeError(f"{program} {scenario} failed: " + " | ".join(output[-5:]))
    unit = n * block_size * 8
    return {
        "program": program,
        "scenario": scenario,
        "n": n,
        "blockSize": block_size,
        "maxIterations": max_iterations,
        "peakBlocks": round((marks["peak"] - marks["live"]) / unit, 2),
        "setupAboveLiveBlocks": round((marks["setup_peak"] - marks["live"]) / unit, 2),
        "runtime": marks["info"][0],
        "threads": marks["info"][1].split("=")[1],
        "measurement": ("Windows private bytes and peak pagefile usage"
                        if platform.system() == "Windows" else "VmRSS and VmHWM"),
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
    }


def update_reference_and_diff(program, results, write=True):
    """Compare results with the baseline of program, written first if absent,
    and write them with their differences to the _diff.json file. With write
    False, e.g., for a lobpcg.py given by --scipy-lobpcg, nothing is written,
    and results without a baseline are returned as they are."""
    reference_path = os.path.join(HERE, f"benchmark_lobpcg_memory_reference_{program}.json")
    diff_path = reference_path[:-5] + "_diff.json"
    if not os.path.exists(reference_path):
        if not write:
            return [dict(current) for current in results]
        with open(reference_path, "w", encoding="utf-8", newline="\n") as f:
            json.dump(results, f, indent=2)
            f.write("\n")
    with open(reference_path, encoding="utf-8") as f:
        reference = json.load(f)
    rows = []
    for current in results:
        match = [r for r in reference
                 if all(r.get(key) == current[key]
                        for key in ("scenario", "n", "blockSize", "maxIterations"))]
        row = dict(current)
        if match:
            row["referencePeakBlocks"] = match[0]["peakBlocks"]
            row["deltaPeakBlocks"] = round(current["peakBlocks"] - match[0]["peakBlocks"], 2)
        rows.append(row)
    if write:
        with open(diff_path, "w", encoding="utf-8", newline="\n") as f:
            json.dump(rows, f, indent=2)
            f.write("\n")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--programs", default="matlab,octave")
    parser.add_argument("--scenarios", default=",".join(SCENARIOS))
    parser.add_argument("--n", type=int, default=2000000)
    parser.add_argument("--block-size", type=int, default=8)
    parser.add_argument("--max-iterations", type=int, default=4)
    parser.add_argument("--large-n", type=int, default=6000)
    parser.add_argument("--large-block-size", type=int, default=1000)
    parser.add_argument("--large-max-iterations", type=int, default=3)
    parser.add_argument("--scipy-lobpcg", default=None,
                        help="a lobpcg.py to run instead of the installed SciPy's; "
                             "its results are only printed, with no JSON file written")
    parser.add_argument("--run", nargs=4, metavar=("SCENARIO", "N", "BLOCKSIZE", "MAXITER"))
    args = parser.parse_args()
    if args.run:
        scenario, n, block_size, max_iterations = args.run
        run_scipy(scenario, int(n), int(block_size), int(max_iterations), args.scipy_lobpcg)
        return
    if platform.system() not in ("Windows", "Linux"):
        parser.error(f"memory is measured on Windows and Linux only, not on "
                     f"{platform.system()}")
    programs = args.programs.split(",")
    scenarios = args.scenarios.split(",")
    table = {}
    for program in programs:
        results = []
        for scenario in scenarios:
            if scenario == "largeB":
                sizes = (args.large_n, args.large_block_size, args.large_max_iterations)
            else:
                sizes = (args.n, args.block_size, args.max_iterations)
            result = measure(program, scenario, *sizes, args.scipy_lobpcg)
            results.append(result)
            flag = "" if result["peakBlocks"] > result["setupAboveLiveBlocks"] else "  INVALID"
            print(f"{program:7s} {scenario:12s} n={sizes[0]:<8d} k={sizes[1]:<5d} "
                  f"peak {result['peakBlocks']:6.2f} blocks (setup "
                  f"{result['setupAboveLiveBlocks']:5.2f}) {result['runtime']}{flag}",
                  flush=True)
            table[(scenario, program)] = result["peakBlocks"]
        # A lobpcg.py given by --scipy-lobpcg is compared with the installed
        # SciPy's baseline, but must not become it, nor overwrite its diff.
        write = not (program == "scipy" and args.scipy_lobpcg)
        for row in update_reference_and_diff(program, results, write):
            if "deltaPeakBlocks" in row and abs(row["deltaPeakBlocks"]) > 0.25:
                print(f"{program} {row['scenario']}: {row['peakBlocks']} blocks, "
                      f"reference {row['referencePeakBlocks']}", flush=True)
    print("\nPeak memory above the problem and the initial vectors, in blocks of "
          "n * blockSize doubles:")
    print(f"{'scenario':12s}" + "".join(f"{p:>10s}" for p in programs))
    for scenario in scenarios:
        print(f"{scenario:12s}" + "".join(f"{table[(scenario, p)]:10.2f}" for p in programs))


if __name__ == "__main__":
    main()
