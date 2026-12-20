"""Compile the public C API with each correct and incorrect context type."""
import argparse
import subprocess
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("compiler", help="GCC or Clang executable")
    cc = parser.parse_args().compiler
    include = Path(__file__).resolve().parents[2] / "include"
    calls = {
        "1": "lmmp_is_prime_ulong_ctx_(97, ctx)",
        "2": "lmmp_is_prime_2_(13, 1, ctx)",
        "n": "lmmp_prob_prime_n_(np, 3, ctx)",
    }
    for expected, call in calls.items():
        for actual in calls:
            source = f"""#include <lmmp/prime.h>
void probe(mp_srcptr np, lmmp_prime_{actual}_ctx_t *ctx) {{ (void){call}; }}
"""
            result = subprocess.run(
                [cc, "-I", str(include), "-std=c11", "-Werror=incompatible-pointer-types",
                 "-fsyntax-only", "-x", "c", "-"],
                input=source.encode(), capture_output=True,
            )
            if expected == actual:
                ok = result.returncode == 0
            else:
                ok = result.returncode != 0 and b"incompatible-pointer-types" in result.stderr
            if not ok:
                raise SystemExit(f"{actual} -> {expected}: {result.stderr!r}")
    print("3 valid calls accepted, 6 incompatible calls rejected")


if __name__ == "__main__":
    main()
