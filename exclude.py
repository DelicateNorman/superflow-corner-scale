"""Exact conditional exclusions for the continuum stability and winding tests."""

from fractions import Fraction as F
import argparse


def winding(error):
    if not isinstance(error, F) or error < 0:
        raise ValueError
    # On |x+iy|=1/2, the linear term has modulus 1/2.
    # exp(1/2) <= 1+1/2+1/8+(1/48)/(1-1/8)
    return error < 2 - (1 + F(1, 2) + F(1, 8) + F(1, 42))


def square(side, density):
    if (
        not isinstance(side, F)
        or not isinstance(density, F)
        or side <= 0
        or density < 0
    ):
        raise ValueError
    return 2 * F(22, 7) ** 2 / side**2 + 4 * density < 2


def controls():
    assert winding(F(".35")) and not winding(F(".36"))
    assert square(F(4), F(".19")) and not square(F(4), F(".2"))
    assert not square(F(3), F(0)) and not square(F(1024), F(".5"))
    for f, args in [
        (square, (F(-1), F(0))),
        (square, (F(1), F(-1))),
        (winding, (F(-1),)),
    ]:
        try:
            f(*args)
        except ValueError:
            continue
        raise AssertionError("invalid input not rejected")
    print("2 strict exclusions; 4 inconclusive controls; 3 malformed bounds rejected")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    p = argparse.ArgumentParser()
    group = p.add_mutually_exclusive_group()
    group.add_argument("--square", type=F, nargs=2, metavar=("SIDE", "DENSITY"))
    group.add_argument("--winding", type=F)
    args = p.parse_args()
    controls()
    if args.square:
        print("conditional instability" if square(*args.square) else "inconclusive")
    if args.winding is not None:
        print("conditional zero" if winding(args.winding) else "inconclusive")
