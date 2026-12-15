from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import aim
import demo


def solve(D, V, U, ed, beta, W, m):
    axis = demo.real_axis(D, V, beta, W, m)
    return aim.born(axis, ed, U)


if __name__ == "__main__":
    demo.write(__file__, solve)
