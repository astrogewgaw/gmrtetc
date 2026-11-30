import math
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path
from typing import TYPE_CHECKING, Literal, cast

import healpy as hp
import numpy as np
from astropy.coordinates import Latitude, Longitude, SkyCoord
from autoregistry import Registry
from beartype import beartype
from numpy.polynomial import Polynomial

# Latitude of the GMRT, in degrees.
GMRT_LATITUDE = 19.1

# Elevation limit of the GMRT antennas, in degrees.
GMRT_ELEVATION_LIMIT = 17.0

# Maximum duration of a single observing run, in hours.
MAX_RUN_LENGTH = 11.0

# Speed of light, in km/s.
SPEED_OF_LIGHT = 299792.458


class ETCError(Exception):
    pass


def _roundup(x: float) -> int:
    """
    Round up to the nearest integer, unless the fractional part is <= 0.1, in which
    case round down (so that 2.1 -> 2, and 2.7 -> 3). This is the rounding convention used by the uGMRT ETC for the
    overheads (see Section 22 of the ETC help document).
    """
    n = math.floor(x)
    return n if (x - n) < 0.1001 else n + 1


def _hms(seconds: float) -> str:
    s = int(round(seconds))
    return f"{s // 3600:02d}h {(s % 3600) // 60:02d}m {s % 60:02d}s"


@dataclass(frozen=True)
class TimeBudget:
    """
    Breakdown of the total time required for an observation. All times are in
    seconds, except for the uptime, which is in hours.
    """

    tobs: float
    ff: float
    overheads: float
    extra: float
    total: float
    nruns: int
    uptime: float

    def __str__(self) -> str:
        lines = [
            "TimeBudget:",
            f"  On-source time:           {_hms(self.tobs)}",
            f"  Fudge factor:             {self.ff}",
            f"  On-source time x fudge:   {_hms(self.ff * self.tobs)}",
            f"  Overheads:                {_hms(self.overheads)}",
        ]
        if self.extra > 0.0:
            lines.append(f"  Extra calibration time:   {_hms(self.extra)}")
        lines += [
            f"  Total time:               {_hms(self.total)}",
            f"  Observing runs:           {self.nruns}",
            f"  Source uptime:            {self.uptime:.1f} hours",
        ]
        return "\n".join(lines)


@beartype
@dataclass
class Observation(Registry, suffix="Observation"):
    band: int
    nant: int
    npol: int
    rastr: str
    decstr: str

    def __post_init__(self):
        _ = self.info
        if self.nant < 1:
            raise ETCError("NUMBER OF ANTENNAS SHOULD BE > 0. ABORT.")
        if self.npol not in (1, 2):
            raise ETCError("NUMBER OF POLARIZATIONS SHOULD BE 1 OR 2. ABORT.")

    @cached_property
    def info(self):
        try:
            return {
                2: {
                    "bw": 200.0,
                    "fc": 200.0,
                    "fl": 125.0,
                    "fh": 250.0,
                    "bwuse": 50.0,
                    "refgain": 0.33,
                    "calcycle": 30.0,
                    "refgbytsys": 0.0013,
                    "sensitivity": Polynomial(
                        [
                            -0.0274432341259116,
                            0.000653316475755705,
                            -5.75221466249264e-06,
                            2.26066919981535e-08,
                            -3.30079139610497e-11,
                        ]
                    ),
                },
                3: {
                    "bw": 200.0,
                    "fc": 400.0,
                    "fl": 260.0,
                    "fh": 500.0,
                    "bwuse": 120.0,
                    "refgain": 0.33,
                    "calcycle": 35.0,
                    "refgbytsys": 0.0039,
                    "sensitivity": Polynomial(
                        [
                            -3.94269512191062,
                            0.0609220731323399,
                            -0.000388278427948319,
                            1.30788311514484e-06,
                            -2.45688427095004e-09,
                            2.44226778956594e-12,
                            -1.00460621956708e-15,
                        ]
                    ),
                },
                4: {
                    "bw": 400.0,
                    "fc": 650.0,
                    "fl": 550.0,
                    "fh": 850.0,
                    "bwuse": 200.0,
                    "refgain": 0.33,
                    "calcycle": 40.0,
                    "refgbytsys": 0.00379,
                    "sensitivity": Polynomial(
                        [
                            -60.9659547181797,
                            0.52981146165773,
                            -0.00191199335049503,
                            3.66739380599885e-06,
                            -3.94286904604421e-09,
                            2.25267804015136e-12,
                            -5.34321835013018e-16,
                        ]
                    ),
                },
                5: {
                    "bw": 400.0,
                    "fl": 980.0,
                    "fc": 1260.0,
                    "fh": 1500.0,
                    "bwuse": 280.0,
                    "refgain": 0.22,
                    "calcycle": 45.0,
                    "refgbytsys": 0.0036,
                    "sensitivity": Polynomial(
                        [
                            -57.79067497317600000,
                            0.283183485351112000,
                            -0.000576846763506177,
                            6.25315209850824e-07,
                            -3.8047941517696e-10,
                            1.23211866985187e-13,
                            -1.65909077237512e-17,
                        ]
                    ),
                },
            }[self.band]
        except KeyError:
            raise ETCError("INVALID BAND. ABORT.")

    @cached_property
    def fl(self) -> float:
        return self.info["fl"]

    @cached_property
    def fh(self) -> float:
        return self.info["fh"]

    @cached_property
    def fc(self) -> float:
        return self.info["fc"]

    @cached_property
    def bw(self) -> float:
        return self.info["bw"]

    @cached_property
    def bwuse(self) -> float:
        return self.info["bwuse"]

    @cached_property
    def refgain(self) -> float:
        return self.info["refgain"]

    @cached_property
    def refgbytsys(self) -> float:
        return self.info["refgbytsys"]

    @cached_property
    def calcycle(self) -> float:
        return self.info["calcycle"]

    @cached_property
    def sensitivity(self) -> Polynomial:
        return self.info["sensitivity"]

    @property
    def fref(self) -> float:
        """
        Representative frequency of the observation, in MHz.
        """
        return self.fc

    @cached_property
    def coords(self) -> SkyCoord:
        return SkyCoord(f"{self.rastr} {self.decstr}")

    @cached_property
    def ra(self) -> Longitude:
        return cast(Longitude, self.coords.ra)

    @cached_property
    def dec(self) -> Latitude:
        return cast(Latitude, self.coords.dec)

    @cached_property
    def galactic(self) -> SkyCoord:
        return cast(SkyCoord, self.coords.galactic)

    @cached_property
    def gl(self) -> Longitude:
        return cast(Longitude, self.galactic.l)

    @cached_property
    def gb(self) -> Latitude:
        return cast(Latitude, self.galactic.b)

    @cached_property
    def galwarning(self) -> bool:
        """
        Whether the source lies within 10 degrees of the Galactic plane, in which
        case the image may be limited by U-V coverage and dynamic range issues.
        """
        return abs(cast(float, self.gb.deg)) < 10.0

    @cached_property
    def skymap(self) -> np.ndarray:
        return hp.read_map(Path(__file__).parent / "data" / "haslam.fits", dtype=float)

    @cached_property
    def tsky408(self) -> float:
        """
        Sky temperature towards the source at 408 MHz, in K.
        """
        return float(
            self.skymap[
                hp.ang2pix(
                    hp.get_nside(self.skymap),
                    self.gl.deg,
                    self.gb.deg,
                    lonlat=True,
                )
            ]
        )

    def tsky(self, f: float) -> float:
        return (408.0 / f) ** 2.55 * self.tsky408

    def sefd(self, f: float) -> float:
        """
        SEFD (in Jy) of a single antenna at frequency `f` (in MHz), corrected for the
        sky temperature towards the source. Frequencies where the corrected sensitivity
        drops below half of the reference sensitivity are treated as unusable, and
        their SEFD is set to 0.
        """
        tdef = int(22 * (408 / f) ** 2.55)
        tsky = self.tsky(f)
        refgbytsys = self.refgain / (self.refgain / self.refgbytsys - tdef + tsky)
        gbytsys = self.refgain / (self.refgain / self.sensitivity(f) - tdef + tsky)
        return 1.0 / gbytsys if gbytsys > refgbytsys * 0.5 else 0.0

    @cached_property
    def resolution(self) -> float:
        """
        Best angular resolution (in arcseconds) of the full array at the
        representative frequency, assuming uniform weighting.
        """
        return 2.473 / (self.fref / 1000.0)

    @cached_property
    def uptime(self) -> float:
        dec = self.dec.rad
        lat = np.deg2rad(GMRT_LATITUDE)
        elv = np.deg2rad(GMRT_ELEVATION_LIMIT)
        x = (np.sin(elv) - (np.sin(lat) * np.sin(dec))) / (np.cos(lat) * np.cos(dec))
        if x <= -1.0:
            return 24.0
        if x >= 1.0:
            return 0.0
        return float(np.acos(x) / (2 * np.pi) * 24.0 * 2.0)

    @property
    def runoverheads(self) -> float:
        """
        Additional overheads (in s) for every extra observing run.
        """
        raise NotImplementedError

    def overheads(self, tobs: float, ff: float = 1.0) -> float:
        """
        Overheads (in s) for a single observing run, for an on-source time `tobs`
        (in s) and a fudge factor `ff`.
        """
        raise NotImplementedError

    def totaltime(
        self,
        tobs: float,
        ff: float = 1.0,
        overheads: float | None = None,
        extra: float = 0.0,
    ) -> TimeBudget:
        """
        Total time budget for an on-source time `tobs` (in s), a fudge factor `ff`,
        and `extra` time (in s) for bandpass or polarization calibration. If the
        `overheads` (in s) are not provided, they are estimated, including those
        due to multiple observing runs.
        """
        if tobs < 0.0:
            raise ETCError("ON-SOURCE TIME SHOULD BE >= 0. ABORT.")
        if ff <= 0.0:
            raise ETCError("FUDGE FACTOR SHOULD BE > 0. ABORT.")
        if extra < 0.0:
            raise ETCError("EXTRA TIME SHOULD BE >= 0. ABORT.")
        if self.uptime <= 0.0:
            raise ETCError("SOURCE NEVER RISES ABOVE THE ELEVATION LIMIT. ABORT.")

        runlength = min(self.uptime, MAX_RUN_LENGTH) * 3600.0

        def nextra(total: float) -> int:
            return max(int(total / runlength - 1e-4), 0)

        if overheads is None:
            if self.runoverheads >= runlength:
                raise ETCError("SOURCE UPTIME TOO SHORT FOR AN OBSERVING RUN. ABORT.")
            base = ff * tobs + self.overheads(tobs, ff) + extra
            n = 0
            while (m := nextra(base + n * self.runoverheads)) != n:
                n = m
            overheads = base - ff * tobs - extra + n * self.runoverheads
        elif overheads < 0.0:
            raise ETCError("OVERHEADS SHOULD BE >= 0. ABORT.")

        total = ff * tobs + overheads + extra
        return TimeBudget(
            tobs=tobs,
            ff=ff,
            overheads=overheads,
            extra=extra,
            total=total,
            nruns=1 + nextra(total),
            uptime=self.uptime,
        )


@beartype
@dataclass
class InterferometricObservation(Observation):
    if TYPE_CHECKING:
        tobs: float

    def __post_init__(self):
        super().__post_init__()
        if self.nant < 2:
            raise ETCError("NUMBER OF ANTENNAS SHOULD BE > 1. ABORT.")

    @property
    def runoverheads(self) -> float:
        return 40.0 * 60.0

    def overheads(self, tobs: float, ff: float = 1.0) -> float:
        t = max(ff * tobs, 0.0) / 60.0
        setup = 20.0
        fluxcal = 10.0 if t <= 240.0 else 20.0
        phasecal = 8.0 * (_roundup(t / self.calcycle) + 1)
        return (setup + fluxcal + phasecal) * 60.0

    @cached_property
    def rmsunit(self) -> float:
        """
        RMS noise (in Jy) for an on-source time of 1 s.
        """
        raise NotImplementedError

    def rms(self) -> float:
        if self.tobs > 0.0:
            return float(self.rmsunit / np.sqrt(self.tobs))
        raise ETCError("TOBS SHOULD BE > 0. ABORT.")

    def ontime(self, rms: float) -> float:
        """
        On-source time (in s) needed to reach an RMS noise of `rms` (in Jy).
        """
        if rms > 0.0:
            return float((self.rmsunit / rms) ** 2)
        raise ETCError("RMS SHOULD BE > 0. ABORT.")


@beartype
@dataclass
class ContinuumObservation(InterferometricObservation):
    fc: float = -1.0  # pyright: ignore[reportIncompatibleVariableOverride]
    bwuse: float = -1.0  # pyright: ignore[reportIncompatibleVariableOverride]
    tobs: float = 0.0

    def __post_init__(self):
        super().__post_init__()
        if self.fc < 0.0:
            self.fc = self.info["fc"]
        if self.bwuse < 0.0:
            self.bwuse = self.info["bwuse"]
        if not (self.fl <= self.fc <= self.fh):
            raise ETCError("REPRESENTATIVE FREQUENCY OUTSIDE BAND. ABORT.")
        if self.bwuse < 1.0:
            raise ETCError("USABLE BANDWIDTH SHOULD BE >= 1 MHZ. ABORT.")

    @cached_property
    def usefreqs(self) -> np.ndarray:
        return np.arange(
            self.fc - self.bwuse / 2.0 + 0.5,
            self.fc + self.bwuse / 2.0 + 1e-9,
            1.0,
        )

    @cached_property
    def sumsefd(self) -> float:
        return float(np.sum(np.vectorize(self.sefd)(self.usefreqs) ** 2))

    @cached_property
    def rmsunit(self) -> float:
        return float(
            np.sqrt(
                self.sumsefd
                / len(self.usefreqs)
                / (self.nant * (self.nant - 1) * self.npol * self.bwuse * 1e6)
            )
        )

    @cached_property
    def confusion(self) -> float:
        """
        RMS confusion noise (in Jy/beam) at the representative frequency, from
        Condon et al. (2012), at the angular resolution of the full array.
        """
        return float(
            1.2e-6
            * (self.fref / 3020.0) ** (-0.7)
            * (self.resolution / 8.0) ** (10.0 / 3.0)
        )

    def confusionwarning(self, rms: float) -> Literal["below", "comparable"] | None:
        """
        Whether the RMS noise `rms` (in Jy) is below or comparable to (i.e. within a
        factor of 1.5 of) the RMS confusion noise.
        """
        ratio = rms / self.confusion
        if ratio < 1.0:
            return "below"
        if ratio < 1.5:
            return "comparable"
        return None


@beartype
@dataclass
class LineObservation(InterferometricObservation):
    fline: float
    dnu: float = -1.0
    dv: float = -1.0
    tobs: float = 0.0

    def __post_init__(self):
        super().__post_init__()
        if not (self.fl <= self.fline <= self.fh):
            raise ETCError("LINE FREQUENCY OUTSIDE BAND. ABORT.")
        if (self.dnu > 0.0) == (self.dv > 0.0):
            raise ETCError("SPECIFY EXACTLY ONE OF DNU OR DV. ABORT.")
        if self.dv > 0.0:
            self.dnu = self.dv / SPEED_OF_LIGHT * self.fline

    @property
    def fref(self) -> float:
        return self.fline

    @cached_property
    def rmsunit(self) -> float:
        sefd = self.sefd(self.fline)
        if sefd <= 0.0:
            raise ETCError("LINE FREQUENCY IN UNUSABLE PART OF BAND. ABORT.")
        return float(
            sefd
            / np.sqrt(self.nant * (self.nant - 1) * self.npol * self.dnu * 1e6)
        )


@beartype
@dataclass
class PulsarObservation(Observation):
    nf: int
    dm: float
    wint: float
    wscat: float = -1.0
    cdmode: bool = False
    beammode: Literal["IA", "PA", "PC"] = "IA"

    def __post_init__(self):
        super().__post_init__()
        if self.nf < 1:
            raise ETCError("NUMBER OF CHANNELS SHOULD BE > 0. ABORT.")
        if self.dm < 0.0:
            raise ETCError("DM SHOULD BE >= 0. ABORT.")
        if self.wint <= 0.0:
            raise ETCError("PULSE WIDTH SHOULD BE > 0. ABORT.")
        if self.beammode == "PC" and self.nant < 2:
            raise ETCError("NUMBER OF ANTENNAS SHOULD BE > 1 FOR PC MODE. ABORT.")
        if self.wscat < 0.0:
            self.wscat = (
                0.0
                if self.dm == 0.0
                else 10
                ** (
                    -6.46
                    + 0.154 * np.log10(self.dm)
                    + 1.07 * np.log10(self.dm) ** 2
                    - 3.86 * np.log10(self.fc / 1000)
                )
                * 1e-3
            )

    @cached_property
    def df(self) -> float:
        return self.bw / self.nf

    @cached_property
    def freqs(self) -> np.ndarray:
        return np.linspace(self.fl, self.fh, self.nf)

    @cached_property
    def usefreqs(self) -> np.ndarray:
        return np.linspace(
            self.fc - self.bwuse / 2.0 + 0.5,
            self.fc + self.bwuse / 2.0,
            self.nf,
        )

    @cached_property
    def wdm(self) -> float:
        return 0.0 if self.cdmode else 8.3e3 * self.dm * self.df / (self.fc**3)

    @cached_property
    def weff(self) -> float:
        return np.sqrt(self.wint**2 + self.wdm**2 + self.wscat**2)

    @cached_property
    def sumsefd(self) -> float:
        return float(np.sum(np.vectorize(self.sefd)(self.usefreqs) ** 2))

    @cached_property
    def nfactor(self) -> int:
        return {
            "IA": self.nant,
            "PA": self.nant**2,
            "PC": self.nant * (self.nant - 1),
        }[self.beammode]

    @property
    def runoverheads(self) -> float:
        return 30.0 * 60.0

    def overheads(self, tobs: float, ff: float = 1.0) -> float:
        t = max(ff * tobs, 0.0)
        if t < 1.0:
            return 30.0 * 60.0
        return (30.0 + 10.0 * _roundup(t / 3600.0)) * 60.0


@beartype
@dataclass
class SinglePulseObservation(PulsarObservation):
    def rms(self) -> float:
        return float(
            np.sqrt(
                self.sumsefd
                / self.nf
                / (self.npol * (self.bwuse * 1e6) * self.weff)
                / self.nfactor
            )
        )

    def ontime(self, rms: float) -> float:
        raise ETCError("SINGLE PULSE SENSITIVITY DOES NOT DEPEND ON TOBS. ABORT.")

    def totaltime(
        self,
        tobs: float,
        ff: float = 1.0,
        overheads: float | None = None,
        extra: float = 0.0,
    ) -> TimeBudget:
        if ff != 1.0:
            raise ETCError("FUDGE FACTOR IS FIXED TO 1 FOR SINGLE PULSES. ABORT.")
        return super().totaltime(tobs, ff, overheads, extra)


@beartype
@dataclass
class FoldedProfileObservation(PulsarObservation):
    tobs: float = 0.0
    period: float = 0.0

    @cached_property
    def duty(self) -> float:
        return self.weff / self.period

    @cached_property
    def rmsunit(self) -> float:
        """
        RMS noise (in Jy) for an on-source time of 1 s.
        """
        if self.period <= 0.0:
            raise ETCError("PERIOD SHOULD BE > 0. ABORT.")
        if self.weff >= self.period:
            raise ETCError("EFFECTIVE PULSE WIDTH SHOULD BE < PERIOD. ABORT.")
        return float(
            np.sqrt(
                self.sumsefd
                / self.nf
                / (self.npol * (self.bwuse * 1e6))
                / self.nfactor
                * (self.duty / (1 - self.duty))
            )
        )

    def rms(self) -> float:
        if (self.tobs > 0.0) and (self.period > 0.0):
            return float(self.rmsunit / np.sqrt(self.tobs))
        raise ETCError("PERIOD AND TOBS SHOULD BE > 0. ABORT.")

    def ontime(self, rms: float) -> float:
        """
        On-source time (in s) needed to reach an RMS noise of `rms` (in Jy).
        """
        if rms > 0.0:
            return float((self.rmsunit / rms) ** 2)
        raise ETCError("RMS SHOULD BE > 0. ABORT.")
