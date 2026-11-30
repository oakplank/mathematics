"""Run from the pinned mathlib project with 'lake env python <this file>'."""

import os
from pathlib import Path
import subprocess
import tempfile


def main():
    source = Path(__file__).resolve().parent
    modules = ["BinaryBound", "UniformConstant", "UniformTail", "SharpUniform"]
    with tempfile.TemporaryDirectory(prefix="erdos400-lean-") as build_dir:
        env = os.environ.copy()
        env["LEAN_PATH"] = os.pathsep.join([build_dir, env.get("LEAN_PATH", "")])
        for module in modules:
            print(f"Checking {module}.lean", flush=True)
            subprocess.run(
                ["lean", f"--root={source}", "-DwarningAsError=true",
                 "-o", str(Path(build_dir) / f"{module}.olean"),
                 str(source / f"{module}.lean")],
                env=env,
                check=True,
            )


if __name__ == "__main__":
    main()
