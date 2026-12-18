"""Compact interactive representations for numerical result records."""
import numpy as np


def _show(value):
    if isinstance(value, np.ndarray):
        return np.array2string(value, precision=6, threshold=6, edgeitems=2, separator=", ")
    if isinstance(value, list) and len(value) > 3:
        return f"[{value[0]!r}, ...; {len(value)} entries]"
    return repr(value)


def _record(result):
    cls = type(result)
    skip = {"grid", "density", "interpolation"} if hasattr(cls, "bands") else set()
    fields = (f"{k}={_show(getattr(result,k))}" for k,v in vars(cls).items() if isinstance(v, property) and k not in skip)
    return f"{cls.__name__}({', '.join(fields)})"


def install_reprs(core):
    for name in (
        "Pole Transition Finding PickDisk PickWitness TailEstimate DysonResult DysonSeries SelfEnergyScan EstimatorComparison "
        "LowEnergy LowEnergyScan LowEnergySecant Suppression CompletedTransform Reconstruction BathSeparation "
        "AdaptiveResult AdaptivePole Projection MatrixPole MatrixEstimate MatrixDysonResult MatrixBathSeparation "
        "MatrixCompletedTransform MatrixReconstruction TailFit Band MatrixBand Spectrum MatrixSpectrum "
        "RealFrequencyGF MatsubaraGF ImaginaryTimeGF"
    ).split():
        cls = getattr(core, name, None)
        if cls is not None:
            cls.__repr__ = _record
