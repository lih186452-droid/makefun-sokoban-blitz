import subprocess
import sys
from pathlib import Path


def run_solver(data):
    main_py = Path(__file__).with_name("main.py")
    result = subprocess.run(
        [sys.executable, str(main_py)],
        input=data,
        text=True,
        capture_output=True,
        check=True,
    )
    return result.stdout


def test_one_push():
    data = "1\n3 5\n#####\n#PBG#\n#####\n"
    assert run_solver(data) == "1\n"


def test_unsolvable():
    data = "1\n4 5\n#####\n#BP.#\n#..G#\n#####\n"
    assert run_solver(data) == "-1\n"


def test_already_solved():
    data = "1\n3 5\n#####\n#P*##\n#####\n"
    assert run_solver(data) == "0\n"


def test_two_boxes():
    data = "1\n4 7\n#######\n#PBBGG#\n#.....#\n#######\n"
    assert run_solver(data) == "-1\n"


if __name__ == "__main__":
    test_one_push()
    test_unsolvable()
    test_already_solved()
    test_two_boxes()
    print("OK")
