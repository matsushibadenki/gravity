"""Exact compatibility jets for a flat quadrupole across a transparent seam."""

import sympy as sp


def check():
    r = sp.symbols("r", positive=True)

    def wave(field):
        return sp.expand(field.diff(r, 2) - 6 * field / r**2)

    for power in (3, 4, 8):
        profile = r**3 * (1 - r**2)**power
        # Test the metric datum and an independent master velocity separately.
        for data in ("metric", "velocity"):
            field = profile
            time_order = 0 if data == "metric" else 1
            while True:
                seam_value = field.subs(r, 1)
                seam_gradient = field.diff(r).subs(r, 1)
                if seam_value or seam_gradient:
                    break
                field = wave(field)
                time_order += 2
            assert time_order == power - power % 2 + (data == "velocity")
            print(power, data, time_order, seam_value, seam_gradient)

        k = profile.diff(r) + 3 * profile / r
        h = 6 * profile / r - 2 * k + r * k.diff(r)
        assert all(jet.subs(r, 1) == 0 for jet in (h, k, k.diff(r)))


if __name__ == "__main__":
    check()
