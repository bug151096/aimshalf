"""Shell DFT-1/2 (0.4.0): trimming, coordinate ascent, SEP file names, progress labels."""
import numpy as np
import pytest

from aimshalf.atom_runner import DEFAULT_EXE
from aimshalf.sep import trimming_theta
from aimshalf.workflow import Progress, maximize_shell, write_species_sep

R = np.linspace(1e-4, 6.0, 4001)
CH = {"species": "As", "l": 1, "dq": 0.5, "conduction": False}


def quiet(*a, **k):
    pass


class Fake:
    """One-variable objective with the interface maximize_gap needs."""
    def __init__(self, f):
        self.f, self.history = f, []

    def __call__(self, x):
        x = round(x, 2)
        g = self.f(x)
        self.history.append((x, g))
        return g


def maker(G):
    def make(vary, ch):
        if vary == "rin":
            return Fake(lambda x: G(x, ch["cut"]))
        return Fake(lambda x: G(ch["rin"], x))
    return make


# ------------------------------------------------------------------ trimming

def test_rin_zero_is_standard_bitwise():
    old = np.power(1.0 - np.power(R / 3.8, 8), 3)
    old[R >= 3.8] = 0.0
    assert np.array_equal(trimming_theta(R, 3.8), old)
    assert np.array_equal(trimming_theta(R, 3.8, r_in=0.0), old)


def test_shell_support_and_peak():
    t = trimming_theta(R, 3.2, amplitude=0.7, r_in=1.4)
    assert np.all(t[(R < 1.4) | (R > 3.2)] == 0.0)
    assert np.all(t >= 0.0)
    assert t.max() == pytest.approx(0.7, abs=1e-12)
    mid = trimming_theta(np.array([2.3]), 3.2, amplitude=0.7, r_in=1.4)[0]
    assert mid == pytest.approx(0.7, abs=1e-12)


def test_shell_bad_input():
    with pytest.raises(ValueError):
        trimming_theta(R, 3.0, r_in=3.0)
    with pytest.raises(ValueError):
        trimming_theta(R, 3.0, power=7, r_in=1.0)


# ------------------------------------------------------------- maximize_shell

def test_maximize_shell_finds_shell_optimum():
    G = lambda rin, rout: 1.5 - (rout - 3.2 - 0.3 * (1.4 - rin))**2 - 0.2 * (rin - 1.4)**2
    rin, rout, gap, steps = maximize_shell(maker(G), CH, 1.5, 5.0, rounds=6,
                                           coarse_points=5, tol=0.02, gap_tol=1e-4,
                                           log=quiet)
    assert steps[0][1] == 0.0 and steps[0][2] == pytest.approx(3.62, abs=0.06)
    assert rin == pytest.approx(1.4, abs=0.06)
    assert rout == pytest.approx(3.2, abs=0.06)
    assert gap == pytest.approx(1.5, abs=1e-3)


def test_maximize_shell_keeps_standard_when_shell_does_not_help():
    G = lambda rin, rout: 1.0 - (rout - 3.0)**2 - 0.5 * rin**2      # best at r_in = 0
    rin, rout, gap, _ = maximize_shell(maker(G), CH, 1.5, 5.0, rounds=3,
                                       coarse_points=5, tol=0.02, gap_tol=1e-4,
                                       log=quiet)
    assert rin == 0.0
    assert rout == pytest.approx(3.0, abs=0.06)


# ------------------------------------------------------------- progress files

def test_progress_labels(tmp_path):
    p = Progress(tmp_path, quiet=True)
    p.record(3.81, 1.59, 60, "ok", "r_cut", "cut_3.810")
    p.step = "r_in @ r_out=3.370"
    p.record(1.49, 2.09, 60, "ok", "r_in", "rin1.490_rout3.370")
    p.status("DONE")
    st = (tmp_path / "aimshalf_status.txt").read_text()
    assert "r_in = 1.490 bohr" in st and "rin1.490_rout3.370/" in st
    rows = [l.split() for l in (tmp_path / "aimshalf_results.dat").read_text().splitlines()
            if l.strip() and not l.startswith("#")]
    assert [float(r[0]) for r in rows] == [3.81, 1.49]     # columns 1-2 unchanged
    assert float(rows[1][1]) == 2.09


# ------------------------------------------------------------- SEP files (ATOM)

@pytest.mark.skipif(not DEFAULT_EXE.exists(), reason="atmhalf not built (run: make atom)")
def test_shell_sep_file(tmp_path):
    f0 = write_species_sep(tmp_path, "As", [dict(CH, cut=3.8)])
    f1 = write_species_sep(tmp_path, "As", [dict(CH, cut=3.2, rin=1.4)])
    assert f0.endswith("sep_As_cut3.800.dat")              # r_in = 0: old name
    assert f1.endswith("sep_As_cut1.400-3.200.dat")
    assert "r_in=1.400 r_out=3.200" in open(f1).readlines()[2]
    r, v = np.loadtxt(f1, skiprows=5).T
    assert np.all(v[r < 1.4] == 0.0) and v.min() < 0.0
