# gmrtetc

The Exposure Time Calculator (ETC) for the upgraded [Giant Metrewave Radio
Telescope](http://www.gmrt.ncra.tifr.res.in) (uGMRT), in Python. It follows the
[uGMRT ETC](https://www.gmrt.ncra.tifr.res.in/gtac/etc/etc/etc.html) and its help
document, with a few improvements: an arbitrary number of channels for pulsar
observations, a post-correlation (`PC`) beam mode, and a better estimate of the sky
temperature from the reprocessed 408 MHz Haslam map (Remazeilles et al. 2015).

Given a set of observational parameters, it calculates

- the RMS noise reached in a given on-source time, or the on-source time needed to
  reach a given RMS noise, and
- the observing overheads and the total observing time, including multiple observing
  runs when the source is not up for long enough,

for continuum, spectral line, and pulsar (folded profile and single pulse)
observations.

## Installation

```bash
pip install git+https://github.com/astrogewgaw/gmrtetc
```

## Usage

All frequencies are in MHz, times in seconds, and flux densities in Jy.

```python
from gmrtetc import (
    ContinuumObservation,
    FoldedProfileObservation,
    LineObservation,
    SinglePulseObservation,
)

src = dict(band=4, nant=26, npol=2, rastr="12h30m00s", decstr="+12d00m00s")

# Continuum imaging: RMS noise in 2 hours, and the time needed for 10 uJy/beam.
cont = ContinuumObservation(**src, tobs=7200.0)
cont.rms()
cont.confusion, cont.resolution
tobs = cont.ontime(10e-6)
print(cont.totaltime(tobs, ff=2.0))

# Spectral line, with a velocity (dv, km/s) or frequency (dnu, MHz) resolution.
line = LineObservation(**{**src, "band": 5}, fline=1420.405751, dv=2.0, tobs=3600.0)
line.rms()

# Pulsars and transients, with the IA, PA or PC beam modes.
sp = SinglePulseObservation(**src, nf=2048, dm=50.0, wint=5e-3, beammode="IA")
sp.rms()
fp = FoldedProfileObservation(**src, nf=2048, dm=50.0, wint=5e-3, beammode="PA", tobs=3600.0, period=0.5)
fp.rms(), fp.ontime(1e-5)
```

`totaltime` returns a `TimeBudget`, with the on-source time, fudge factor, overheads,
extra calibration time, total time, number of observing runs and the source uptime.
The overheads may also be passed in explicitly, in which case they are used as is.

Warnings from the ETC are available as `galwarning` (source within 10° of the
Galactic plane) and `ContinuumObservation.confusionwarning(rms)`. The NVSS
dynamic-range check of the online ETC is not implemented.

## Tests

```bash
pip install -e ".[test]"
pytest
```
