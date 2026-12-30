import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def run_case(level):
    with TemporaryDirectory() as source, TemporaryDirectory() as target:
        (Path(source) / "case.in").write_text(level, encoding="ascii")
        result = subprocess.run(
            [sys.executable, Path(__file__).with_name("main.py")],
            env=dict(os.environ, MAKEFUN_INPUT_DIR=source, MAKEFUN_OUTPUT_DIR=target),
            stdin=subprocess.DEVNULL,
            capture_output=True,
            text=True,
        )
        assert result.returncode == 0, (result.returncode, result.stderr)
        return (Path(target) / "case.out").read_text(encoding="ascii")


def test_one_push():
    assert run_case("1\n3 5\n#####\n#PBG#\n#####\n") == "1\n"


def test_unsolvable():
    assert run_case("1\n4 5\n#####\n#BP.#\n#..G#\n#####\n") == "-1\n"


def test_already_solved():
    assert run_case("1\n3 5\n#####\n#P*##\n#####\n") == "0\n"


def test_two_pushes():
    assert run_case("1\n3 7\n#######\n#P.B.G#\n#######\n") == "2\n"


if __name__ == "__main__":
    test_one_push()
    test_unsolvable()
    test_already_solved()
    test_two_pushes()
    print("OK")
