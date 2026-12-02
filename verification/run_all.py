"""Run all certificates in this working paper. Requires NumPy, C++17, MPFR and GMP."""

import os
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PYTHON_CHECKS = (
    "trine_certificate.py",
    "wedge_constants.py",
    "intermediate_wedge_constants.py",
    "projective_gaps.py",
    "verify_ranges.py",
)
CPP_CHECKS = (
    "equicorrelation",
    "upper_band",
    "low_band",
    "cube-lower",
    "middle_extended",
    "upper_end",
)


def check(label, command):
    print(f"\n{label}", flush=True)
    subprocess.run(command, check=True)


def main():
    for source in PYTHON_CHECKS:
        check(source, [sys.executable, str(HERE / source)])

    pkg_flags = subprocess.check_output(
        ["pkg-config", "--cflags", "--libs", "mpfr", "gmp"], text=True
    )
    compiler = shlex.split(os.environ.get("CXX", "c++"))
    with TemporaryDirectory(prefix="simes-checks-") as directory:
        for name in CPP_CHECKS:
            executable = Path(directory) / name
            subprocess.run(
                [
                    *compiler,
                    "-std=c++17",
                    "-O2",
                    "-fno-fast-math",
                    "-ffp-contract=off",
                    str(HERE / f"{name}.cpp"),
                    "-o",
                    str(executable),
                    *shlex.split(pkg_flags),
                ],
                check=True,
            )
            check(name, [str(executable)])


if __name__ == "__main__":
    main()
