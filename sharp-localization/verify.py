"""Run each proof or regression test in a fresh isolated interpreter."""

from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent
    lines = []
    for name in ("finite", "coefficients", "tail", "locator", "checks", "large"):
        path = root / (name + ".py")
        print("Verifying", path.name, "...", flush=True)
        result = subprocess.run(
            [sys.executable, "-I", "-B", "-X", "utf8", str(path)],
            capture_output=True,
            text=True,
            encoding="utf8",
            cwd=root,
        )
        if result.returncode or result.stderr:
            raise SystemExit(result.stdout + result.stderr + "\nFailed in " + path.name)
        lines.extend(["=== " + path.name + " ===", *result.stdout.splitlines()])
    reference = (root / "expected.txt").read_text("utf8").splitlines()
    if lines != reference:
        from difflib import unified_diff

        print(
            *unified_diff(reference, lines, "expected", "actual", lineterm=""), sep="\n"
        )
        raise SystemExit("Transcript mismatch")
    print("PASS: all assertions and all", len(lines), "transcript lines agree.")


if __name__ == "__main__":
    main()
