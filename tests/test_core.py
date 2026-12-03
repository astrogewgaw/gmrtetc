import math

import numpy as np
import pytest

from gmrtetc import (
    ContinuumObservation,
    ETCError,
    FoldedProfileObservation,
    LineObservation,
    Observation,
    SinglePulseObservation,
    TimeBudget,
)

# Regression values, computed with this package at commit af472d5.
REFERENCE = [
    dict(
        band=5, nant=17, npol=2, rastr="16h44m49.273s", decstr="-45d59m09.71s",
        nf=4096, dm=478.66, wint=8.0e-3, beammode="IA", cdmode=False, wscat=-1.0,
        l=339.1931425226325, b=-0.19495553417432443, uptime=4.868644212838083,
        tsky=23.532325967269582, wscatauto=0.017808096843353473,
        weff=0.019523471270555523, rms=0.03181700207081019,
        folded=1.4935816006057138e-5,
    ),
    dict(
        band=2, nant=26, npol=2, rastr="05h34m31.94s", decstr="+22d00m52.2s",
        nf=2048, dm=56.77, wint=3.0e-3, beammode="PA", cdmode=False, wscat=-1.0,
        l=184.55745787865862, b=-5.7843567031667975, uptime=10.510599224298447,
        tsky=2040.8786845164607, wscatauto=0.0006316506366119622,
        weff=0.0065178741499135814, rms=0.32735642232616874,
        folded=5.062206678592721e-5,
    ),
    dict(
        band=3, nant=20, npol=1, rastr="00h00m00s", decstr="+00d00m00s",
        nf=1024, dm=10.0, wint=1.0e-2, beammode="PC", cdmode=True, wscat=-1.0,
        l=96.33728336969006, b=-60.188551946914465, uptime=9.596884921831638,
        tsky=18.48642921413984, wscatauto=1.995484843410813e-7,
        weff=0.01000000000199098, rms=0.012154657170878557,
        folded=2.8939659936483854e-6,
    ),
    dict(
        band=4, nant=22, npol=2, rastr="12h30m00s", decstr="+60d00m00s",
        nf=8192, dm=1.0, wint=5.0e-3, beammode="IA", cdmode=False, wscat=1.0e-4,
        l=127.84088587954878, b=56.92345558900944, uptime=11.85458843065736,
        tsky=5.294058398872139, wscatauto=1.0e-4,
        weff=0.005001000117755518, rms=0.0436994979467844,
        folded=5.177020695992462e-6,
    ),
]

INPUTS = (
    "band nant npol rastr decstr nf dm wint beammode cdmode wscat".split()
)

SRC = dict(band=4, nant=26, npol=2, rastr="12h30m00s", decstr="+12d00m00s")


def pulsarargs(ref):
    return {k: ref[k] for k in INPUTS}


@pytest.mark.parametrize("ref", REFERENCE)
def test_pulsar_regression(ref):
    sp = SinglePulseObservation(**pulsarargs(ref))
    assert sp.gl.deg == pytest.approx(ref["l"], rel=1e-9)
    assert sp.gb.deg == pytest.approx(ref["b"], rel=1e-9)
    assert sp.uptime == pytest.approx(ref["uptime"], rel=1e-9)
    assert sp.tsky(sp.fc) == pytest.approx(ref["tsky"], rel=1e-9)
    assert sp.wscat == pytest.approx(ref["wscatauto"], rel=1e-9)
    assert sp.weff == pytest.approx(ref["weff"], rel=1e-9)
    assert sp.rms() == pytest.approx(ref["rms"], rel=1e-9)
    with pytest.raises(ETCError):
        sp.ontime(1e-3)

    fp = FoldedProfileObservation(**pulsarargs(ref), tobs=3600.0, period=0.5)
    assert fp.rms() == pytest.approx(ref["folded"], rel=1e-9)
    assert fp.ontime(ref["folded"]) == pytest.approx(3600.0, rel=1e-9)


def test_registry():
    assert Observation["singlepulse"] is SinglePulseObservation
    assert Observation["continuum"] is ContinuumObservation


def test_invalid_inputs():
    with pytest.raises(ETCError):
        ContinuumObservation(**{**SRC, "band": 1})
    with pytest.raises(ETCError):
        ContinuumObservation(**{**SRC, "npol": 3})
    with pytest.raises(ETCError):
        ContinuumObservation(**{**SRC, "nant": 1})
    with pytest.raises(ETCError):
        ContinuumObservation(**SRC, fc=1000.0)
    with pytest.raises(ETCError):
        ContinuumObservation(**SRC).rms()


def test_wscat_zero_dm():
    sp = SinglePulseObservation(**SRC, nf=1024, dm=0.0, wint=1e-3)
    assert sp.wscat == 0.0
    assert sp.weff == pytest.approx(1e-3)


def test_folded_period_checks():
    args = dict(**SRC, nf=1024, dm=10.0, wint=5e-3, tobs=3600.0)
    with pytest.raises(ETCError):
        FoldedProfileObservation(**args).rms()
    with pytest.raises(ETCError):
        FoldedProfileObservation(**args, period=4e-3).rms()


def test_uptime_edge_cases():
    circumpolar = ContinuumObservation(**{**SRC, "decstr": "+89d00m00s"})
    never = ContinuumObservation(**{**SRC, "decstr": "-60d00m00s"})
    assert circumpolar.uptime == 24.0
    assert never.uptime == 0.0
    with pytest.raises(ETCError):
        never.totaltime(3600.0)


def test_continuum():
    obs = ContinuumObservation(**SRC, tobs=7200.0)
    assert obs.fc == 650.0 and obs.bwuse == 200.0
    assert len(obs.usefreqs) == 200
    assert obs.usefreqs[0] == 550.5 and obs.usefreqs[-1] == 749.5

    # Equation 5 of the ETC help document, with the mean SEFD over 1 MHz chunks.
    sefd2 = np.mean([obs.sefd(f) ** 2 for f in obs.usefreqs])
    expected = math.sqrt(sefd2 / (26 * 25 * 2 * 200e6 * 7200.0))
    assert obs.rms() == pytest.approx(expected, rel=1e-12)

    # rms ∝ 1 / sqrt(N (N - 1) npol tobs).
    half = ContinuumObservation(**{**SRC, "npol": 1}, tobs=7200.0)
    assert half.rms() == pytest.approx(obs.rms() * math.sqrt(2), rel=1e-12)
    assert obs.ontime(obs.rms()) == pytest.approx(7200.0, rel=1e-12)

    with pytest.raises(ETCError):
        obs.ontime(0.0)


def test_confusion_and_resolution():
    obs = ContinuumObservation(**{**SRC, "band": 5}, fc=1400.0)
    assert obs.resolution == pytest.approx(2.473 / 1.4)
    expected = 1.2e-6 * (1400 / 3020) ** -0.7 * ((2.473 / 1.4) / 8) ** (10 / 3)
    assert obs.confusion == pytest.approx(expected, rel=1e-12)
    low = ContinuumObservation(**SRC)
    assert low.confusion > obs.confusion
    assert low.confusionwarning(0.5 * low.confusion) == "below"
    assert low.confusionwarning(1.2 * low.confusion) == "comparable"
    assert low.confusionwarning(2.0 * low.confusion) is None


def test_galactic_plane_warning():
    plane = ContinuumObservation(**{**SRC, "rastr": "16h44m49.273s", "decstr": "-45d59m09.71s"})
    assert plane.galwarning
    assert not ContinuumObservation(**SRC).galwarning


def test_line():
    args = dict(**{**SRC, "band": 5}, fline=1420.405751)
    byv = LineObservation(**args, dv=2.0, tobs=3600.0)
    assert byv.fref == 1420.405751
    assert byv.dnu == pytest.approx(2.0 / 299792.458 * 1420.405751)
    byf = LineObservation(**args, dnu=byv.dnu, tobs=3600.0)
    assert byf.rms() == pytest.approx(byv.rms(), rel=1e-12)

    expected = byv.sefd(1420.405751) / math.sqrt(26 * 25 * 2 * byv.dnu * 1e6 * 3600.0)
    assert byv.rms() == pytest.approx(expected, rel=1e-12)
    assert byv.ontime(byv.rms()) == pytest.approx(3600.0, rel=1e-12)

    with pytest.raises(ETCError):
        LineObservation(**args)
    with pytest.raises(ETCError):
        LineObservation(**args, dnu=0.01, dv=2.0)
    with pytest.raises(ETCError):
        LineObservation(**{**SRC, "band": 5}, fline=900.0, dnu=0.01)


@pytest.mark.parametrize(
    "band, minutes, expected",
    [
        # N = 2 for ratio 2.1, N = 3 for ratio 2.7 (Section 22.1).
        (2, 2.1 * 30, 20 + 10 + 3 * 8),
        (2, 2.7 * 30, 20 + 10 + 4 * 8),
        (5, 2.0 * 45, 20 + 10 + 3 * 8),
        # Flux calibration takes 20m beyond 4 hours.
        (4, 240.0, 20 + 10 + 7 * 8),
        (4, 241.0, 20 + 20 + 7 * 8),
        (4, 245.0, 20 + 20 + 8 * 8),
    ],
)
def test_interferometric_overheads(band, minutes, expected):
    obs = ContinuumObservation(**{**SRC, "band": band})
    assert obs.overheads(minutes * 60.0) == pytest.approx(expected * 60.0)
    assert obs.overheads(minutes * 30.0, ff=2.0) == pytest.approx(expected * 60.0)


@pytest.mark.parametrize(
    "hours, expected",
    [(0.0, 30), (0.5, 40), (1.0, 40), (1.05, 40), (1.5, 50), (3.0, 60)],
)
def test_pulsar_overheads(hours, expected):
    obs = SinglePulseObservation(**SRC, nf=1024, dm=10.0, wint=5e-3)
    assert obs.overheads(hours * 3600.0) == pytest.approx(expected * 60.0)


def test_totaltime_single_run():
    obs = ContinuumObservation(**SRC)
    budget = obs.totaltime(3600.0, ff=2.0, extra=600.0)
    assert isinstance(budget, TimeBudget)
    assert budget.nruns == 1
    assert budget.overheads == obs.overheads(3600.0, ff=2.0)
    assert budget.total == pytest.approx(7200.0 + budget.overheads + 600.0)
    assert "Total time" in str(budget)


def test_totaltime_multiple_runs():
    obs = ContinuumObservation(**{**SRC, "decstr": "-40d00m00s"})
    up = obs.uptime
    assert 0.0 < up < 11.0
    budget = obs.totaltime(3 * up * 3600.0)
    assert budget.nruns > 1
    assert budget.overheads == pytest.approx(
        obs.overheads(3 * up * 3600.0) + (budget.nruns - 1) * 40 * 60
    )
    assert budget.total / (up * 3600.0) <= budget.nruns

    # Runs are capped at 11 hours, even for circumpolar sources.
    polar = ContinuumObservation(**{**SRC, "decstr": "+89d00m00s"})
    assert polar.totaltime(20 * 3600.0).nruns == 3

    # User-supplied overheads are used as is.
    fixed = obs.totaltime(3 * up * 3600.0, overheads=1800.0)
    assert fixed.overheads == 1800.0


def test_totaltime_pulsar():
    sp = SinglePulseObservation(**SRC, nf=1024, dm=10.0, wint=5e-3)
    budget = sp.totaltime(2 * 3600.0)
    assert budget.overheads == pytest.approx(50 * 60.0)
    with pytest.raises(ETCError):
        sp.totaltime(3600.0, ff=1.5)
