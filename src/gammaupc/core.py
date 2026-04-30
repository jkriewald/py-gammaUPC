"""
Public Python interface to the gamma-UPC backend.

The underlying Fortran code keeps mutable global state, so each ``GammaUPC``
instance owns a dedicated worker process. Public numerical methods accept
Python scalars or NumPy-compatible array-like inputs; paired inputs such as
``x1`` and ``x2`` must currently have exactly the same shape.
"""

from __future__ import annotations

from dataclasses import dataclass
from multiprocessing import get_context
from multiprocessing.connection import Connection
from multiprocessing.process import BaseProcess
import subprocess
import threading
from typing import Any
import numpy as np
import warnings

# Beam species supported by the vendored gamma-UPC nuclear-geometry tables.
SUPPORTED_IONS = {
    'p': {'A': 1, 'Z': 1}, 
    'H2': {'A': 2, 'Z': 1},
    'Li7': {'A': 7, 'Z': 3},
    'Be9': {'A': 9, 'Z': 4},
    'B10': {'A': 10, 'Z': 5},
    'B11': {'A': 11, 'Z': 5},
    'C13': {'A': 13, 'Z': 6},
    'C14': {'A': 14, 'Z': 6},
    'N14': {'A': 14, 'Z': 7},
    'N15': {'A': 15, 'Z': 7},
    'O16': {'A': 16, 'Z': 8},
    'Ne20': {'A': 20, 'Z': 10},
    'Mg24': {'A': 24, 'Z': 12},
    'Mg25': {'A': 25, 'Z': 12},
    'Al27': {'A': 27, 'Z': 13},
    'Si28': {'A': 28, 'Z': 14},
    'Si29': {'A': 29, 'Z': 14},
    'Si30': {'A': 30, 'Z': 14},
    'P31': {'A': 31, 'Z': 15},
    'Cl35': {'A': 35, 'Z': 17},
    'Cl37': {'A': 37, 'Z': 17},
    'Ar40': {'A': 40, 'Z': 18},
    'K39': {'A': 39, 'Z': 19},
    'Ca40': {'A': 40, 'Z': 20},
    'Ca48': {'A': 48, 'Z': 20},
    'Fe56': {'A': 56, 'Z': 26},
    'Ni58': {'A': 58, 'Z': 28},
    'Ni60': {'A': 60, 'Z': 28},
    'Ni61': {'A': 61, 'Z': 28},
    'Ni62': {'A': 62, 'Z': 28},
    'Ni64': {'A': 64, 'Z': 28},
    'Cu63': {'A': 63, 'Z': 29},
    'Kr78': {'A': 78, 'Z': 36},
    'Ag110': {'A': 110, 'Z': 47},
    'Sb122': {'A': 122, 'Z': 51},
    'Xe129': {'A': 129, 'Z': 54},
    'Xe132': {'A': 132, 'Z': 54},
    'Nd142': {'A': 142, 'Z': 60},
    'Er166': {'A': 166, 'Z': 68},
    'W186': {'A': 186, 'Z': 74},
    'Au197': {'A': 197, 'Z': 79},
    'Pb207': {'A': 207, 'Z': 82},
    'Pb208': {'A': 208, 'Z': 82}
}

# Human-friendly beam-name aliases accepted at the public API boundary.
ALIASES = {'proton':'p', 'gold':'Au197', 'lead':'Pb208', 'd':'H2', 'pb':'Pb208', 'au':'Au197', 'iron':'Fe56', 'o':'O16'}

# Beam combinations for which the upstream code supports Glauber-MC geometry.
MC_2IONS = ['Pb208', 'Xe129', 'Kr78', 'Ca40', 'Ar40', 'O16']
MC_1ION = ['Pb208']

alpha_em = 1.0 / 137.036   # fine-structure constant
hbarc    = 0.197327         # GeV·fm

def list_supported_beams():
    """
    Return the canonical beam species names accepted by ``GammaUPC.get``.

    Aliases such as ``"proton"`` and ``"lead"`` are intentionally omitted; this
    list reports the canonical names used in cached ``BeamConfig`` objects.
    """
    return list(SUPPORTED_IONS.keys())


def _process_rss_bytes(pid: int | None) -> int | None:
    """
    Return resident memory for a worker process in bytes, if available.

    ``psutil`` is used when installed. Otherwise, Unix-like systems fall back to
    ``ps -o rss=`` which reports resident set size in KiB. ``None`` means the
    memory value could not be queried on the current platform or process state.
    """
    if pid is None:
        return None

    try:
        import psutil  # type: ignore[import-not-found]

        return int(psutil.Process(pid).memory_info().rss)
    except Exception:
        pass

    try:
        result = subprocess.run(
            ["ps", "-o", "rss=", "-p", str(pid)],
            check=False,
            capture_output=True,
            text=True,
        )
    except Exception:
        return None

    if result.returncode != 0:
        return None

    text = result.stdout.strip()
    if not text:
        return None

    try:
        return int(text.splitlines()[-1].strip()) * 1024
    except ValueError:
        return None


def _validate_positive_scalar(name: str, value: float) -> float:
    value = float(value)
    if not np.isfinite(value) or value <= 0.0:
        raise ValueError(f"{name} must be a finite positive number, got {value!r}")
    return value


def _validate_positive_int(name: str, value: int) -> int:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a positive integer, got {value!r}")
    int_value = int(value)
    if int_value != value or int_value <= 0:
        raise ValueError(f"{name} must be a positive integer, got {value!r}")
    return int_value


def _validate_array_values(
    name: str,
    value,
    *,
    positive: bool = False,
    nonnegative: bool = False,
) -> np.ndarray:
    arr = np.asarray(value, dtype=np.float64)
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} must contain only finite values")
    if positive and np.any(arr <= 0.0):
        raise ValueError(f"{name} must contain only positive values")
    if nonnegative and np.any(arr < 0.0):
        raise ValueError(f"{name} must contain only non-negative values")
    return arr


def _format_mb(value: float | None) -> str:
    if value is None:
        return "unknown"
    return f"{value:.1f} MB"

@dataclass(frozen=True)
class BeamConfig:
    """
    Canonical beam configuration used by a ``GammaUPC`` instance.

    Parameters
    ----------
    beam1, beam2 : str
        Canonical beam species names, for example ``"p"`` or ``"Pb208"``.
    ebeam1, ebeam2 : float
        Per-beam energies in GeV.
    a1, a2 : int
        Nuclear mass numbers for beam 1 and beam 2.
    z1, z2 : int
        Nuclear charge numbers for beam 1 and beam 2.
    """
    beam1: str
    beam2: str
    ebeam1: float
    ebeam2: float
    a1: int = 0
    z1: int = 0
    a2: int = 0
    z2: int = 0


class GammaUPC:
    """
    Python wrapper around gamma-UPC with isolated backend state.

    Use ``GammaUPC.get(...)`` to create or reuse an instance for a beam and model
    configuration. Identical configurations are cached at class level because the
    backend may spend significant time building interpolation grids.

    Each instance owns one worker process. Calling ``close()`` shuts that worker
    down and removes the instance from the cache; ``clear_cache()`` closes all
    cached workers.

    Calls on a single instance are serialized with a Python lock, so sharing one
    instance between multiple Python threads is safe. For multiprocessing, create
    or retrieve the instance inside each child process rather than passing a live
    ``GammaUPC`` object between processes.

    Shape convention
    ----------------
    Public numerical methods return ``float`` for scalar input and ``ndarray``
    for array-like input. Paired arrays such as ``x1`` and ``x2`` must have the
    same shape; NumPy broadcasting is not currently applied.
    """
    _instances: dict[tuple, "GammaUPC"] = {}

    @classmethod
    def clear_cache(cls) -> None:
        """
        Close all cached GammaUPC instances and remove them from the class-level cache.

        This releases the associated worker processes and clears any reused Fortran
        state tied to previously constructed beam and model configurations.
        """
        for obj in list(cls._instances.values()):
            try:
                obj.close()
            except Exception:
                pass
        cls._instances.clear()

    @classmethod
    def close_all(cls) -> None:
        """
        Close all cached instances.

        Alias for ``clear_cache()`` with lifecycle-oriented naming.
        """
        cls.clear_cache()

    @classmethod
    def cache_info(cls) -> dict[str, Any]:
        """
        Return information about cached ``GammaUPC`` instances and workers.

        Returns
        -------
        dict
            Dictionary with a cache summary and one entry per cached instance.
            Each instance entry includes the beam configuration, model flags,
            worker PID, worker liveness, worker exit code, and resident memory
            usage when available.

        Notes
        -----
        This method is diagnostic only. It does not ping or restart workers, and
        it does not force backend grid generation.
        """
        instances = []
        alive_workers = 0
        total_rss_bytes = 0
        total_rss_known = True

        for index, obj in enumerate(cls._instances.values()):
            proc = getattr(obj, "_proc", None)
            conn = getattr(obj, "_conn", None)
            worker_pid = getattr(proc, "pid", None)
            worker_rss_bytes = _process_rss_bytes(worker_pid)
            beam_config = getattr(obj, "_beam_config", None)
            is_alive = bool(proc is not None and proc.is_alive())
            if is_alive:
                alive_workers += 1
            if worker_rss_bytes is None:
                total_rss_known = False
            else:
                total_rss_bytes += worker_rss_bytes

            if beam_config is None:
                beam_info = None
            else:
                beam_info = {
                    "beam1": beam_config.beam1,
                    "beam2": beam_config.beam2,
                    "ebeam1": beam_config.ebeam1,
                    "ebeam2": beam_config.ebeam2,
                    "a1": beam_config.a1,
                    "z1": beam_config.z1,
                    "a2": beam_config.a2,
                    "z2": beam_config.z2,
                    "collision_type": obj._collision_type,
                }

            instances.append(
                {
                    "index": index,
                    "beam_config": beam_info,
                    "use_charge_formfactor": getattr(obj, "_use_charge_formfactor", None),
                    "proton_FF_correction": getattr(obj, "_proton_FF_correction", None),
                    "glauber_mc": getattr(obj, "_glauber_mc", None),
                    "neutron_tag1": getattr(obj, "_tag1", None),
                    "neutron_tag2": getattr(obj, "_tag2", None),
                    "conj_sum": getattr(obj, "_conj_sum", None),
                    "sigma": getattr(obj, "_sigma", None),
                    "worker_pid": worker_pid,
                    "worker_alive": is_alive,
                    "worker_exitcode": getattr(proc, "exitcode", None),
                    "worker_rss_bytes": worker_rss_bytes,
                    "worker_rss_mb": None if worker_rss_bytes is None else worker_rss_bytes / 1024**2,
                    "connection_open": conn is not None,
                }
            )

        return {
            "size": len(cls._instances),
            "alive_workers": alive_workers,
            "closed_workers": len(cls._instances) - alive_workers,
            "total_worker_rss_bytes": total_rss_bytes if total_rss_known else None,
            "total_worker_rss_mb": None if not total_rss_known else total_rss_bytes / 1024**2,
            "instances": instances,
        }

    @classmethod
    def cache_summary(cls) -> str:
        """
        Return a compact human-readable summary of the instance cache.

        This is intended for notebooks and debugging output. Use
        ``cache_info()`` when programmatic access is needed.
        """
        info = cls.cache_info()
        lines = [
            (
                "GammaUPC cache: "
                f"{info['size']} instance(s), "
                f"{info['alive_workers']} alive worker(s), "
                f"total RSS {_format_mb(info['total_worker_rss_mb'])}"
            )
        ]

        for entry in info["instances"]:
            beam = entry["beam_config"]
            if beam is None:
                beam_label = "<uninitialized>"
                energy_label = ""
            else:
                beam_label = f"{beam['beam1']}+{beam['beam2']}"
                energy_label = f" @ {beam['ebeam1']:g}+{beam['ebeam2']:g} GeV"

            ff = "ChFF" if entry["use_charge_formfactor"] else "EDFF"
            status = "alive" if entry["worker_alive"] else f"closed/exited={entry['worker_exitcode']}"
            lines.append(
                (
                    f"[{entry['index']}] {beam_label}{energy_label}, "
                    f"{ff}, pid={entry['worker_pid']}, {status}, "
                    f"RSS={_format_mb(entry['worker_rss_mb'])}"
                )
            )

        return "\n".join(lines)

    def _build_init_payload(self) -> dict[str, Any]:
        """
        Serialize the Python-side configuration into the worker init command.

        The payload is deliberately plain Python data so it can be sent through a
        ``multiprocessing`` connection without sharing backend state.
        """
        return {
            "cmd": "init",
            "ebeam1": self._beam_config.ebeam1,
            "ebeam2": self._beam_config.ebeam2,
            "a1": self._beam_config.a1,
            "z1": self._beam_config.z1,
            "a2": self._beam_config.a2,
            "z2": self._beam_config.z2,
            "use_charge_formfactor": self._use_charge_formfactor,
            "proton_FF_correction": self._proton_FF_correction,
            "glauber_mc": self._glauber_mc,
            "tag1": self._tag1,
            "tag2": self._tag2,
            "conj_sum": self._conj_sum,
            "sigma": self._sigma,
        }

    def _start_worker(self) -> None:
        """
        Start a fresh backend worker and initialize its Fortran state.

        This is the only place a worker process is created for an instance. The
        first message sent to the worker must be the full init payload.
        """
        parent_conn, child_conn = self._ctx.Pipe()

        from .worker import worker_main

        proc = self._ctx.Process(
            target=worker_main,
            args=(child_conn,),
            daemon=True,
        )
        proc.start()
        child_conn.close()

        self._conn = parent_conn
        self._proc = proc

        try:
            self._conn.send(self._build_init_payload())
            msg = self._conn.recv()
        except Exception:
            try:
                self._conn.close()
            except Exception:
                pass
            self._conn = None
            self._proc = None
            raise

        if not msg.get("ok", False):
            tb = msg.get("traceback", "")
            try:
                self._conn.close()
            except Exception:
                pass
            self._conn = None
            self._proc = None
            raise RuntimeError(
                f"Failed to initialize GammaUPC worker: {msg.get('error', 'worker error')}\n{tb}"
            )

    def _restart_worker(self) -> None:
        """
        Replace a dead or unhealthy worker with a freshly initialized one.

        The Python configuration is kept unchanged; any backend-generated grids
        or random state in the old process are lost.
        """
        old_conn = getattr(self, "_conn", None)
        old_proc = getattr(self, "_proc", None)

        self._conn = None
        self._proc = None

        if old_conn is not None:
            try:
                old_conn.close()
            except Exception:
                pass

        if old_proc is not None:
            try:
                if old_proc.is_alive():
                    old_proc.terminate()
                    old_proc.join(timeout=1.0)
                if old_proc.is_alive():
                    old_proc.kill()
                    old_proc.join(timeout=1.0)
            except Exception:
                pass

        self._start_worker()

    def __init__(self, *args, **kwargs):
        raise RuntimeError(
            "Use GammaUPC.get(...) instead of direct construction"
        )

    def __getstate__(self):
        raise TypeError(
            "GammaUPC instances own live worker processes and cannot be pickled; "
            "create or retrieve the instance inside each child process instead."
        )
    
    def _init_instance(
        self,
        beam_config: BeamConfig,
        use_charge_formfactor: bool,
        proton_FF_correction: bool,
        glauber_mc: bool,
        tag1: int,
        tag2: int,
        conj_sum: bool,
        sigma: float
        ) -> None:

        self._beam_config = beam_config
        self._use_charge_formfactor = bool(use_charge_formfactor)
        self._proton_FF_correction = bool(proton_FF_correction)
        self._glauber_mc = bool(glauber_mc)
        self._tag1 = tag1
        self._tag2 = tag2
        self._conj_sum = bool(conj_sum)
        self._sigma = sigma

        self._ctx = get_context("spawn")
        self._conn = None
        self._proc = None
        self._request_lock = threading.Lock()

        self._start_worker()
    @staticmethod
    def _make_key(beam_config: BeamConfig, 
                  use_charge_formfactor: bool, 
                  proton_FF_correction: bool,
                  glauber_mc: bool,
                  tag1: int,
                  tag2: int,
                  conj_sum: bool,
                  sigma: float) -> tuple:
        return (
            beam_config.beam1,
            beam_config.beam2,
            beam_config.ebeam1,
            beam_config.ebeam2,
            beam_config.a1,
            beam_config.z1,
            beam_config.a2,
            beam_config.z2,
            use_charge_formfactor,
            proton_FF_correction,
            glauber_mc,
            tag1,
            tag2,
            conj_sum,
            sigma
        )

    @classmethod
    def get(
        cls,
        beam1: str,
        beam2: str,
        ebeam1: float,
        ebeam2: float,
        *,
        FF: str = 'ChFF',
        proton_FF_correction: bool = False,
        glauber_mc: bool = False,
        neutron_tag1: int = -2,
        neutron_tag2: int = -2,
        conj_sum: bool = False,
        sigma: float = 0.

    ) -> "GammaUPC":

        """
            Get a cached GammaUPC instance for a given beam and model configuration.

            Physics-wise, this initializes the gammaUPC setup for a specific UPC system,
            including beam species, beam energies, electromagnetic form factor choice,
            and optional nuclear-breakup or Glauber-MC settings.

            Parameters
            ----------
            beam1 : str
                Name of the first beam species. Supported names include entries such
                as ``'p'``, ``'Pb208'``, ``'Au197'``, and their accepted aliases.
            beam2 : str
                Name of the second beam species.
            ebeam1 : float
                Energy of beam 1 in GeV.
            ebeam2 : float
                Energy of beam 2 in GeV.
            FF : {'ChFF', 'charge', 'EDFF', 'dipole'}, optional
                Electromagnetic form factor model. ``'ChFF'``/``'charge'`` uses the
                charge form factor, while ``'EDFF'``/``'dipole'`` uses the dipole form
                factor approximation.
            proton_FF_correction : bool, optional
                Whether to apply the proton form-factor correction where supported.
            glauber_mc : bool, optional
                Whether to use the Glauber Monte Carlo treatment for supported
                heavy-ion systems.
            neutron_tag1 : int, optional
                Neutron-tagging mode for beam 1. The allowed values depend on the
                beam species and underlying gammaUPC support.
            neutron_tag2 : int, optional
                Neutron-tagging mode for beam 2.
            conj_sum : bool, optional
                Whether to sum over conjugate configurations in the underlying setup.
            sigma : float, optional
                Additional cross-section-like parameter passed to the gammaUPC
                initialization, in the units expected by the backend.

            Returns
            -------
            GammaUPC
                Cached or newly created GammaUPC instance for the requested setup.

            Raises
            ------
            ValueError
                If an unsupported beam name or form-factor option is given.

            Warns
            -----
            UserWarning
                If an unsupported neutron-tagging or Glauber-MC configuration is
                requested and is reset internally.

            Notes
            -----
            Instances are cached by their full initialization signature, so repeated
            calls with the same settings return the same Python object.
            Unsupported ``glauber_mc`` and neutron-tagging configurations are
            downgraded to the backend default after emitting a warning.
            """

        beam_config = cls._make_beam_config(beam1, beam2, ebeam1, ebeam2)
        if glauber_mc:
            if (beam_config.beam1 == beam_config.beam2) and beam_config.beam1 not in MC_2IONS:
                warnings.warn(
                    f"Using glauber_mc=True with beam1={beam_config.beam1} and beam2={beam_config.beam2} is not supported. ")
                glauber_mc = False
            elif (beam_config.beam1 == 'p' and beam_config.beam2 not in MC_1ION) or (beam_config.beam2 == 'p' and beam_config.beam1 not in MC_1ION):
                warnings.warn(
                    f"Using glauber_mc=True with beam1={beam_config.beam1} and beam2={beam_config.beam2} is not supported. ")
                glauber_mc = False 

        if neutron_tag1 < -2 or neutron_tag1 > 4 or neutron_tag2 < -2 or neutron_tag2 > 4:
            warnings.warn(
                f"Using tag1={neutron_tag1} and tag2={neutron_tag2} is not supported. ")
            tag1 = -2
            tag2 = -2
        elif neutron_tag1 in [-1, 0, 1, 2] and beam_config.beam1 not in ['Pb208', 'Au197', 'U238', 'O16']:
            warnings.warn(
                f"Using tag1={neutron_tag1} and beam1={beam_config.beam1} is not supported. ")
            tag1 = -2
        elif neutron_tag2 in [-1, 0, 1, 2] and beam_config.beam2 not in ['Pb208', 'Au197', 'U238', 'O16']:
            warnings.warn(
                f"Using tag2={neutron_tag2} and beam2={beam_config.beam2} is not supported. ")
            tag2 = -2
        
        elif neutron_tag1 in [3, 4] and beam_config.beam1 not in ['Pb208', 'Au197', 'U238']:
            warnings.warn(
                f"Using tag1={neutron_tag1} and beam1={beam_config.beam1} is not supported. ")
            tag1 = -2
        elif neutron_tag2 in [3, 4] and beam_config.beam2 not in ['Pb208', 'Au197', 'U238']:
            warnings.warn(
                f"Using tag2={neutron_tag2} and beam2={beam_config.beam2} is not supported. ")
            tag2 = -2

        else:
            tag1 = neutron_tag1
            tag2 = neutron_tag2
        
        if FF == 'ChFF' or FF == 'charge':
            use_charge_formfactor = True
        elif FF == 'EDFF' or FF == 'dipole':
            use_charge_formfactor = False
        else:
            raise ValueError(f"FF (Form Factor) must be one 'ChFF' (Charge Form Factor) or 'EDFF' (Electrostatic Dipole Form Factor), got {FF}  instead.")
                
        key = cls._make_key(beam_config, use_charge_formfactor, proton_FF_correction, glauber_mc, tag1, tag2, conj_sum, sigma)

        if key in cls._instances:
            return cls._instances[key]

        obj = cls.__new__(cls)
        obj._init_instance(beam_config, use_charge_formfactor, proton_FF_correction, glauber_mc, tag1, tag2, conj_sum, sigma)

        cls._instances[key] = obj
        return obj

    def _repr_markdown_(self):
        md = "### GammaUPC\n\n"
        md += "Beam configuration:\n\n"
        md += f"Beam 1: {self._beam_config.beam1}\n"
        md += f"Beam 2: {self._beam_config.beam2}\n"
        md += f"Ebeam1: {self._beam_config.ebeam1} GeV\n"
        md += f"Ebeam2: {self._beam_config.ebeam2} GeV\n"
        md += f"A1: {self._beam_config.a1}\n"
        md += f"Z1: {self._beam_config.z1}\n"
        md += f"A2: {self._beam_config.a2}\n"
        md += f"Z2: {self._beam_config.z2}\n"
        md += "\n"
        md += "Other settings:\n\n"
        md += f"use_charge_formfactor: {self._use_charge_formfactor}\n"
        md += f"proton_FF_correction: {self._proton_FF_correction}\n"
        md += f"glauber_mc: {self._glauber_mc}\n"
        md += f"tag1: {self._tag1}\n"
        md += f"tag2: {self._tag2}\n"
        md += f"conj_sum: {self._conj_sum}\n"
        md += f"sigma: {self._sigma}\n"
        return md

    def __repr__(self):
        return (
            f"GammaUPC(beam1={self._beam_config.beam1!r}, "
            f"beam2={self._beam_config.beam2!r}, "
            f"ebeam1={self._beam_config.ebeam1}, "
            f"ebeam2={self._beam_config.ebeam2}, "
            f"use_charge_formfactor={self._use_charge_formfactor}, "
            f"proton_FF_correction={self._proton_FF_correction}, "
            f"glauber_mc={self._glauber_mc})"
        )

    @staticmethod
    def _canonicalize_beam_name(name: str) -> str:
        key = str(name).strip()
        if key in SUPPORTED_IONS:
            return key

        lower = key.lower()
        if lower in ALIASES:
            return ALIASES[lower]

        raise ValueError(f"Unsupported beam: {name}")

    @classmethod
    def _make_beam_config(cls, beam1: str, beam2: str, ebeam1: float, ebeam2: float) -> BeamConfig:
        beam1 = cls._canonicalize_beam_name(beam1)
        beam2 = cls._canonicalize_beam_name(beam2)
        ebeam1 = _validate_positive_scalar("ebeam1", ebeam1)
        ebeam2 = _validate_positive_scalar("ebeam2", ebeam2)
        a1, z1 = int(SUPPORTED_IONS[beam1]['A']), int(SUPPORTED_IONS[beam1]['Z'])
        a2, z2 = int(SUPPORTED_IONS[beam2]['A']), int(SUPPORTED_IONS[beam2]['Z'])

        return BeamConfig(beam1=beam1, beam2=beam2, ebeam1=ebeam1, ebeam2=ebeam2, a1=a1, z1=z1, a2=a2, z2=z2)

    @property
    def beam_config(self) -> BeamConfig:
        """
        Beam configuration used by this GammaUPC instance.

        Returns
        -------
        BeamConfig
            Dataclass containing beam names, beam energies, and the corresponding
            mass and charge numbers for both beams.
        """
        return self._beam_config

    @property
    def use_charge_formfactor(self) -> bool:
        """
        Whether the charge form factor is used for electromagnetic quantities.

        Returns
        -------
        bool
            ``True`` if the charge form factor is used, ``False`` if the dipole
            form factor approximation is used instead.
        """
        return self._use_charge_formfactor

    @property
    def _is_beam1_proton(self) -> bool:
        return self._beam_config.a1 == 1 and self._beam_config.z1 == 1

    @property
    def _is_beam2_proton(self) -> bool:
        return self._beam_config.a2 == 1 and self._beam_config.z2 == 1

    @property
    def _collision_type(self) -> str:
        if self._is_beam1_proton and self._is_beam2_proton:
            return "pp"
        if self._is_beam1_proton or self._is_beam2_proton:
            return "pA"
        return "AA"

    def _request(self, payload: dict[str, Any]) -> dict[str, Any]:
        """
        Send one command to the worker and return its response payload.

        The worker protocol is a small request/response dictionary protocol:
        requests contain a ``cmd`` key, and responses contain ``ok`` plus either
        ``value`` or error information. A single automatic restart is attempted
        if the worker process disappeared between calls.
        """
        if self._conn is None or self._proc is None:
            raise RuntimeError("GammaUPC worker is closed")

        with self._request_lock:
            for attempt in range(2):
                try:
                    if not self._proc.is_alive():
                        exitcode = self._proc.exitcode
                        if attempt == 0:
                            warnings.warn(
                                f"GammaUPC worker died (exitcode={exitcode}); restarting worker.",
                                RuntimeWarning,
                                stacklevel=2,
                            )
                            self._restart_worker()
                            continue
                        raise RuntimeError(f"Worker process is not alive (exitcode={exitcode})")

                    self._conn.send(payload)
                    msg = self._conn.recv()

                    if not msg.get("ok", False):
                        tb = msg.get("traceback", "")
                        raise RuntimeError(f"{msg.get('error', 'worker error')}\n{tb}")

                    return msg

                except (BrokenPipeError, EOFError, OSError) as exc:
                    if attempt == 0:
                        warnings.warn(
                            f"GammaUPC worker communication failed ({exc!r}); restarting worker.",
                            RuntimeWarning,
                            stacklevel=2,
                        )
                        self._restart_worker()
                        continue
                    raise RuntimeError(
                        f"GammaUPC worker communication failed after restart: {exc!r}"
                    ) from exc

        raise RuntimeError("GammaUPC request failed unexpectedly")

    def close(self) -> None:
        """
        Close the worker process associated with this GammaUPC instance.

        This releases the dedicated backend process and removes the instance from
        the cache so its Fortran state is no longer reused.
        """
        lock = getattr(self, "_request_lock", None)
        if lock is None:
            self._close_unlocked()
        else:
            with lock:
                self._close_unlocked()

    def _close_unlocked(self) -> None:
        """
        Close worker resources.

        Callers should hold ``_request_lock`` when thread-safety matters.
        """
        conn = getattr(self, "_conn", None)
        proc = getattr(self, "_proc", None)

        self._conn = None
        self._proc = None

        if conn is not None:
            try:
                if proc is not None and proc.is_alive():
                    try:
                        conn.send({"cmd": "close"})
                        _ = conn.recv()
                    except Exception:
                        pass
            finally:
                try:
                    conn.close()
                except Exception:
                    pass

        if proc is not None:
            try:
                if proc.is_alive():
                    proc.join(timeout=1.0)
                if proc.is_alive():
                    proc.terminate()
                    proc.join(timeout=1.0)
                if proc.is_alive():
                    proc.kill()
                    proc.join(timeout=1.0)
            except Exception:
                pass

        beam_config = getattr(self, "_beam_config", None)
        use_charge_formfactor = getattr(self, "_use_charge_formfactor", None)
        proton_FF_correction = getattr(self, "_proton_FF_correction", None)
        glauber_mc = getattr(self, "_glauber_mc", None)
        tag1 = getattr(self, "_tag1", None)
        tag2 = getattr(self, "_tag2", None)
        conj_sum = getattr(self, "_conj_sum", None)
        sigma = getattr(self, "_sigma", None)

        if beam_config is not None and use_charge_formfactor is not None:
            key = self._make_key(
                beam_config,
                use_charge_formfactor,
                proton_FF_correction,
                glauber_mc,
                tag1,
                tag2,
                conj_sum,
                sigma,
            )
            self.__class__._instances.pop(key, None)

    def __enter__(self) -> GammaUPC:
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:
            pass

    def get_beams(self) -> BeamConfig:
        """
        Return the beam configuration currently used by the backend.

        This is mainly a consistency check that reports the beam species, energies,
        and nuclear charge and mass numbers known to the worker process.

        Returns
        -------
        BeamConfig
            Beam configuration as seen by the backend.
        """
        value = self._request({"cmd": "get_beams"})["value"]
        return BeamConfig(
            beam1=self._beam_config.beam1,
            beam2=self._beam_config.beam2,
            ebeam1=float(value["ebeam1"]),
            ebeam2=float(value["ebeam2"]),
            a1=int(value["a1"]),
            z1=int(value["z1"]),
            a2=int(value["a2"]),
            z2=int(value["z2"]),
        )

    def restart(self) -> None:
        """
        Restart the dedicated gammaUPC worker process for this instance.

        This can be useful if the backend process died or if you want to reset the
        per-instance Fortran state while keeping the same Python-side configuration.

        Raises
        ------
        RuntimeError
            If the worker has already been closed.
        """
        with self._request_lock:
            if getattr(self, "_conn", None) is None and getattr(self, "_proc", None) is None:
                raise RuntimeError("GammaUPC worker is closed")
            self._restart_worker()

    def get_nuclear_info(self, name):
        """
        Return nuclear geometry and charge information for a supported ion.

        Physics-wise, this provides the nuclear parameters used in the photon-flux
        and impact-parameter calculations, such as charge, radius, and Woods-Saxon
        shape parameters.

        Parameters
        ----------
        name : str
            Name of the ion species, e.g. ``'Pb208'`` or ``'Au197'``.
            Protons are not accepted here.

        Returns
        -------
        dict
            Dictionary of nuclear properties returned by gammaUPC. This typically
            includes entries such as the nuclear charge ``Z``, radius ``R``,
            diffuseness ``aa``, and deformation parameter ``w``.

        Raises
        ------
        ValueError
            If the ion is unsupported or corresponds to a proton.
        """
        name = self._canonicalize_beam_name(name)
        if name not in SUPPORTED_IONS or name == 'p':
            raise ValueError(f"Unsupported ion: {name}")
        return self._request({"cmd": "get_nuclear_info", "name": name})["value"]

    def _flux_pp(self, x1, x2, *, force_pnohad1: bool = False):
        x1_arr = np.asarray(x1, dtype=np.float64)
        x2_arr = np.asarray(x2, dtype=np.float64)

        if x1_arr.shape != x2_arr.shape:
            raise ValueError(f"x1 and x2 must have the same shape, got {x1_arr.shape} and {x2_arr.shape}")

        if x1_arr.ndim == 0:
            return float(
                self._request(
                    {
                        "cmd": "flux_pp",
                        "x1": float(x1_arr),
                        "x2": float(x2_arr),
                        "force_pnohad1": bool(force_pnohad1),
                    }
                )["value"]
            )

        shape = x1_arr.shape
        x1_flat = np.ascontiguousarray(x1_arr.ravel(), dtype=np.float64)
        x2_flat = np.ascontiguousarray(x2_arr.ravel(), dtype=np.float64)

        out_flat = np.asarray(
            self._request(
                {
                    "cmd": "flux_pp_vec",
                    "x1": x1_flat,
                    "x2": x2_flat,
                    "force_pnohad1": bool(force_pnohad1),
                }
            )["value"],
            dtype=np.float64,
        )

        return out_flat.reshape(shape)

    def _flux_pa_hardsphere(self, x1, x2, *, force_pnohad1: bool = False):
        x1_arr = np.asarray(x1, dtype=np.float64)
        x2_arr = np.asarray(x2, dtype=np.float64)

        if x1_arr.shape != x2_arr.shape:
            raise ValueError(f"x1 and x2 must have the same shape, got {x1_arr.shape} and {x2_arr.shape}")

        if x1_arr.ndim == 0:
            return float(
                self._request(
                    {
                        "cmd": "flux_pa_hardsphere",
                        "x1": float(x1_arr),
                        "x2": float(x2_arr),
                        "force_pnohad1": bool(force_pnohad1),
                    }
                )["value"]
            )

        shape = x1_arr.shape
        x1_flat = np.ascontiguousarray(x1_arr.ravel(), dtype=np.float64)
        x2_flat = np.ascontiguousarray(x2_arr.ravel(), dtype=np.float64)

        out_flat = np.asarray(
            self._request(
                {
                    "cmd": "flux_pa_hardsphere_vec",
                    "x1": x1_flat,
                    "x2": x2_flat,
                    "force_pnohad1": bool(force_pnohad1),
                }
            )["value"],
            dtype=np.float64,
        )

        return out_flat.reshape(shape)

    def _flux_pa_woodssaxon(self, x1, x2, *, force_pnohad1: bool = False):
        x1_arr = np.asarray(x1, dtype=np.float64)
        x2_arr = np.asarray(x2, dtype=np.float64)

        if x1_arr.shape != x2_arr.shape:
            raise ValueError(f"x1 and x2 must have the same shape, got {x1_arr.shape} and {x2_arr.shape}")

        if x1_arr.ndim == 0:
            return float(
                self._request(
                    {
                        "cmd": "flux_pa_woodssaxon",
                        "x1": float(x1_arr),
                        "x2": float(x2_arr),
                        "force_pnohad1": bool(force_pnohad1),
                    }
                )["value"]
            )

        shape = x1_arr.shape
        x1_flat = np.ascontiguousarray(x1_arr.ravel(), dtype=np.float64)
        x2_flat = np.ascontiguousarray(x2_arr.ravel(), dtype=np.float64)

        out_flat = np.asarray(
            self._request(
                {
                    "cmd": "flux_pa_woodssaxon_vec",
                    "x1": x1_flat,
                    "x2": x2_flat,
                    "force_pnohad1": bool(force_pnohad1),
                }
            )["value"],
            dtype=np.float64,
        )

        return out_flat.reshape(shape)

    def _flux_ab_hardsphere(self, x1, x2, *, force_pnohad1: bool = False):
        x1_arr = np.asarray(x1, dtype=np.float64)
        x2_arr = np.asarray(x2, dtype=np.float64)

        if x1_arr.shape != x2_arr.shape:
            raise ValueError(f"x1 and x2 must have the same shape, got {x1_arr.shape} and {x2_arr.shape}")

        if x1_arr.ndim == 0:
            return float(
                self._request(
                    {
                        "cmd": "flux_ab_hardsphere",
                        "x1": float(x1_arr),
                        "x2": float(x2_arr),
                        "force_pnohad1": bool(force_pnohad1),
                    }
                )["value"]
            )

        shape = x1_arr.shape
        x1_flat = np.ascontiguousarray(x1_arr.ravel(), dtype=np.float64)
        x2_flat = np.ascontiguousarray(x2_arr.ravel(), dtype=np.float64)

        out_flat = np.asarray(
            self._request(
                {
                    "cmd": "flux_ab_hardsphere_vec",
                    "x1": x1_flat,
                    "x2": x2_flat,
                    "force_pnohad1": bool(force_pnohad1),
                }
            )["value"],
            dtype=np.float64,
        )

        return out_flat.reshape(shape)

    def _flux_ab_woodssaxon(self, x1, x2, *, force_pnohad1: bool = False):
        x1_arr = np.asarray(x1, dtype=np.float64)
        x2_arr = np.asarray(x2, dtype=np.float64)

        if x1_arr.shape != x2_arr.shape:
            raise ValueError(f"x1 and x2 must have the same shape, got {x1_arr.shape} and {x2_arr.shape}")

        if x1_arr.ndim == 0:
            return float(
                self._request(
                    {
                        "cmd": "flux_ab_woodssaxon",
                        "x1": float(x1_arr),
                        "x2": float(x2_arr),
                        "force_pnohad1": bool(force_pnohad1),
                    }
                )["value"]
            )

        shape = x1_arr.shape
        x1_flat = np.ascontiguousarray(x1_arr.ravel(), dtype=np.float64)
        x2_flat = np.ascontiguousarray(x2_arr.ravel(), dtype=np.float64)

        out_flat = np.asarray(
            self._request(
                {
                    "cmd": "flux_ab_woodssaxon_vec",
                    "x1": x1_flat,
                    "x2": x2_flat,
                    "force_pnohad1": bool(force_pnohad1),
                }
            )["value"],
            dtype=np.float64,
        )

        return out_flat.reshape(shape)

    def _deltab_pp_x1x2(self, x1, x2, *, force_pnohad1: bool = False):
        x1_arr = np.asarray(x1, dtype=np.float64)
        x2_arr = np.asarray(x2, dtype=np.float64)

        if x1_arr.shape != x2_arr.shape:
            raise ValueError(f"x1 and x2 must have the same shape, got {x1_arr.shape} and {x2_arr.shape}")

        if x1_arr.ndim == 0:
            return float(
                self._request(
                    {
                        "cmd": "deltab_pp_at_x1x2",
                        "x1": float(x1_arr),
                        "x2": float(x2_arr),
                        "force_pnohad1": bool(force_pnohad1),
                    }
                )["value"]
            )

        shape = x1_arr.shape
        x1_flat = np.ascontiguousarray(x1_arr.ravel(), dtype=np.float64)
        x2_flat = np.ascontiguousarray(x2_arr.ravel(), dtype=np.float64)

        out_flat = np.asarray(
            self._request(
                {
                    "cmd": "deltab_pp_at_x1x2_vec",
                    "x1": x1_flat,
                    "x2": x2_flat,
                    "force_pnohad1": bool(force_pnohad1),
                }
            )["value"],
            dtype=np.float64,
        )

        return out_flat.reshape(shape)

    def _deltab_pa_x1x2(self, x1, x2, *, force_pnohad1: bool = False):
        x1_arr = np.asarray(x1, dtype=np.float64)
        x2_arr = np.asarray(x2, dtype=np.float64)

        if x1_arr.shape != x2_arr.shape:
            raise ValueError(f"x1 and x2 must have the same shape, got {x1_arr.shape} and {x2_arr.shape}")

        if x1_arr.ndim == 0:
            return float(
                self._request(
                    {
                        "cmd": "deltab_pa_at_x1x2",
                        "x1": float(x1_arr),
                        "x2": float(x2_arr),
                        "force_pnohad1": bool(force_pnohad1),
                    }
                )["value"]
            )

        shape = x1_arr.shape
        x1_flat = np.ascontiguousarray(x1_arr.ravel(), dtype=np.float64)
        x2_flat = np.ascontiguousarray(x2_arr.ravel(), dtype=np.float64)

        out_flat = np.asarray(
            self._request(
                {
                    "cmd": "deltab_pa_at_x1x2_vec",
                    "x1": x1_flat,
                    "x2": x2_flat,
                    "force_pnohad1": bool(force_pnohad1),
                }
            )["value"],
            dtype=np.float64,
        )

        return out_flat.reshape(shape)

    def _deltab_ab_x1x2(self, x1, x2, *, force_pnohad1: bool = False):
        x1_arr = np.asarray(x1, dtype=np.float64)
        x2_arr = np.asarray(x2, dtype=np.float64)

        if x1_arr.shape != x2_arr.shape:
            raise ValueError(f"x1 and x2 must have the same shape, got {x1_arr.shape} and {x2_arr.shape}")

        if x1_arr.ndim == 0:
            return float(
                self._request(
                    {
                        "cmd": "deltab_ab_at_x1x2",
                        "x1": float(x1_arr),
                        "x2": float(x2_arr),
                        "force_pnohad1": bool(force_pnohad1),
                    }
                )["value"]
            )

        shape = x1_arr.shape
        x1_flat = np.ascontiguousarray(x1_arr.ravel(), dtype=np.float64)
        x2_flat = np.ascontiguousarray(x2_arr.ravel(), dtype=np.float64)

        out_flat = np.asarray(
            self._request(
                {
                    "cmd": "deltab_ab_at_x1x2_vec",
                    "x1": x1_flat,
                    "x2": x2_flat,
                    "force_pnohad1": bool(force_pnohad1),
                }
            )["value"],
            dtype=np.float64,
        )

        return out_flat.reshape(shape)

    def _deltab_w(self, scale, icoll, iprofile):
        scale_arr = np.asarray(scale, dtype=np.float64)
        if scale_arr.ndim == 0:
            return float(
                self._request(
                    {
                        "cmd": "deltab_at_w",
                        "scale": float(scale_arr),
                        "icoll": int(icoll),
                        "iprofile": int(iprofile),
                    }
                )["value"]
            )

        shape = scale_arr.shape
        scale_flat = np.ascontiguousarray(scale_arr.ravel(), dtype=np.float64)

        out_flat = np.asarray(
            self._request(
                {
                    "cmd": "deltab_at_w_vec",
                    "scale": scale_flat,
                    "icoll": int(icoll),
                    "iprofile": int(iprofile),
                }
            )["value"],
            dtype=np.float64,
        )

        return out_flat.reshape(shape)

    def _lgammagamma_upc(self, scale: float, icoll: int, iprofile: int) -> float:
        scale_arr = np.asarray(scale, dtype=np.float64)
        if scale_arr.ndim == 0:
            return float(
                self._request(
                    {
                        "cmd": "lgammagamma_upc",
                        "scale": float(scale_arr),
                        "icoll": int(icoll),
                        "iprofile": int(iprofile),
                    }
                )["value"]
            )

        shape = scale_arr.shape
        scale_flat = np.ascontiguousarray(scale_arr.ravel(), dtype=np.float64)

        out_flat = np.asarray(
            self._request(
                {
                    "cmd": "lgammagamma_upc_vec",
                    "scale": scale_flat,
                    "icoll": int(icoll),
                    "iprofile": int(iprofile),
                }
            )["value"],
            dtype=np.float64,
        )

        return out_flat.reshape(shape)

    def _dlgammagammadw_upc(self, scale: float, icoll: int, iprofile: int) -> float:
        scale_arr = np.asarray(scale, dtype=np.float64)
        if scale_arr.ndim == 0:
            return float(
                self._request(
                    {
                        "cmd": "dlgammagammadw_upc",
                        "scale": float(scale_arr),
                        "icoll": int(icoll),
                        "iprofile": int(iprofile),
                    }
                )["value"]
            )

        shape = scale_arr.shape
        scale_flat = np.ascontiguousarray(scale_arr.ravel(), dtype=np.float64)

        out_flat = np.asarray(
            self._request(
                {
                    "cmd": "dlgammagammadw_upc_vec",
                    "scale": scale_flat,
                    "icoll": int(icoll),
                    "iprofile": int(iprofile),
                }
            )["value"],
            dtype=np.float64,
        )

        return out_flat.reshape(shape)

    def flux_x1x2(self, x1, x2, ignore_survival_suppression=False, nuclear_profile=None):
        """
        Evaluate the effective two-photon UPC flux for given photon momentum fractions.

        Physics-wise, this returns the photon-photon luminosity density in
        ``(x1, x2)`` space, including the beam-type-dependent survival/no-overlap
        treatment and, for nuclear beams, the chosen nuclear profile model.

        Parameters
        ----------
        x1 : float or array-like
            Photon momentum fraction carried by the photon emitted from beam 1.
        x2 : float or array-like
            Photon momentum fraction carried by the photon emitted from beam 2.
            Must have exactly the same shape as ``x1``; NumPy broadcasting is not
            applied.
        ignore_survival_suppression : bool, optional
            If ``True``, force the no-hadronic-overlap condition
            ``P_NOHAD = 1``. This disables the usual survival suppression model.
        nuclear_profile : {'WS', 'HS'}, optional
            Nuclear profile model for collisions involving ions. ``'WS'`` selects
            a Woods-Saxon profile and ``'HS'`` a hard-sphere profile. This is
            required for ``pA`` and ``AA`` collisions unless
            ``ignore_survival_suppression=True``.

        Returns
        -------
        float or numpy.ndarray
            UPC photon-photon flux evaluated at the requested ``(x1, x2)`` points.
            The return type follows the input shape.

        Raises
        ------
        ValueError
            If ``x1`` and ``x2`` have incompatible shapes, if the collision type
            is unknown, or if a required/invalid ``nuclear_profile`` option is given.

        Warns
        -----
        UserWarning
            If ``ignore_survival_suppression=True`` overrides an explicitly provided
            ``nuclear_profile`` choice.
        """
        x1_arr = _validate_array_values("x1", x1, nonnegative=True)
        x2_arr = _validate_array_values("x2", x2, nonnegative=True)
        if x1_arr.shape != x2_arr.shape:
            raise ValueError(f"x1 and x2 must have the same shape, got {x1_arr.shape} and {x2_arr.shape}")
        
        force_pnohad1 = bool(ignore_survival_suppression)
        if nuclear_profile is not None:
            nuclear_profile = str(nuclear_profile).upper()
        else: 
            nuclear_profile = "WS"
        if nuclear_profile and nuclear_profile not in ['WS', 'HS']:
            raise ValueError(
                "nuclear_profile must be one of ['WS', 'HS'] (Woods-Saxon or Hard-Sphere), got {}".format(nuclear_profile)
            )

        if ignore_survival_suppression:
            if nuclear_profile is not None:
                warnings.warn(
                    "ignore_survival_suppression=True overrides nuclear_profile={!r} and uses iprofile=0 "
                    "(P_NOHAD=1, i.e. no overlap / no survival suppression).".format(nuclear_profile),
                    UserWarning,
                    stacklevel=2,
                )

        coll_type = self._collision_type
        if coll_type == 'pp':
            return self._flux_pp(x1, x2, force_pnohad1=force_pnohad1)
        elif coll_type == 'pA':
            if not nuclear_profile:
                raise ValueError(
                    "nuclear_profile must be one of ['WS', 'HS'] (Woods-Saxon or Hard-Sphere), got {}".format(nuclear_profile)
                )
            if nuclear_profile == 'WS':
                return self._flux_pa_woodssaxon(x1, x2, force_pnohad1=force_pnohad1)
            elif nuclear_profile == 'HS':
                return self._flux_pa_hardsphere(x1, x2, force_pnohad1=force_pnohad1)
        elif coll_type == 'AA':
            if not nuclear_profile:
                raise ValueError(
                    "nuclear_profile must be one of ['WS', 'HS'] (Woods-Saxon or Hard-Sphere), got {}".format(nuclear_profile))
            if nuclear_profile == 'WS':
                return self._flux_ab_woodssaxon(x1, x2, force_pnohad1=force_pnohad1)
            elif nuclear_profile == 'HS':
                return self._flux_ab_hardsphere(x1, x2, force_pnohad1=force_pnohad1)
        else:
            raise ValueError("unknown collision type {}".format(coll_type))

    def deltab_x1x2(self, x1, x2, ignore_survival_suppression=False):
        """
        Evaluate the mean impact-parameter-like quantity associated with a given photon pair.

        Physics-wise, this returns the gammaUPC quantity ``Delta b`` as a function
        of photon momentum fractions, which characterizes the transverse geometry
        of the UPC configuration.

        Parameters
        ----------
        x1 : float or array-like
            Photon momentum fraction from beam 1.
        x2 : float or array-like
            Photon momentum fraction from beam 2. Must have the same shape as
            ``x1``; NumPy broadcasting is not applied.
        ignore_survival_suppression : bool, optional
            If ``True``, force the no-hadronic-overlap condition
            ``P_NOHAD = 1``.

        Returns
        -------
        float or numpy.ndarray
            ``Delta b`` evaluated at the requested ``(x1, x2)`` points. The return
            shape follows the input shape.

        Raises
        ------
        ValueError
            If the collision type is unknown or the input shapes are incompatible.
        """
        x1_arr = _validate_array_values("x1", x1, nonnegative=True)
        x2_arr = _validate_array_values("x2", x2, nonnegative=True)
        if x1_arr.shape != x2_arr.shape:
            raise ValueError(f"x1 and x2 must have the same shape, got {x1_arr.shape} and {x2_arr.shape}")

        force_pnohad1 = bool(ignore_survival_suppression)

        coll_type = self._collision_type
        if coll_type == 'pp':
            return self._deltab_pp_x1x2(x1, x2, force_pnohad1=force_pnohad1)
        elif coll_type == 'pA':
            return self._deltab_pa_x1x2(x1, x2, force_pnohad1=force_pnohad1)
        elif coll_type == 'AA':
            return self._deltab_ab_x1x2(x1, x2, force_pnohad1=force_pnohad1)
        else:
            raise ValueError("unknown collision type {}".format(coll_type))

    def lumi(self, scale, ignore_survival_suppression=False, nuclear_profile=None):
        """
        Evaluate the integrated photon-photon luminosity at a given invariant-mass scale.

        Physics-wise, this returns the UPC two-photon luminosity folded over photon
        momentum fractions for the requested collision system and profile model.

        Parameters
        ----------
        scale : float or array-like
            Invariant-mass scale, typically the photon-photon center-of-mass energy
            ``W`` in GeV.
        ignore_survival_suppression : bool, optional
            If ``True``, force the no-hadronic-overlap condition
            ``P_NOHAD = 1``.
        nuclear_profile : {'WS', 'HS'}, optional
            Nuclear profile model for collisions involving ions. Ignored when
            ``ignore_survival_suppression=True``. For ``pp`` collisions the default profile is
            used automatically.

        Returns
        -------
        float or numpy.ndarray
            Integrated photon-photon luminosity at the requested scale(s).

        Raises
        ------
        ValueError
            If the collision type is unknown or if an invalid or missing
            ``nuclear_profile`` is supplied for ion-containing systems.

        Warns
        -----
        UserWarning
            If ``ignore_survival_suppression=True`` overrides an explicitly provided
            ``nuclear_profile`` choice.
        """
        _validate_array_values("scale", scale, nonnegative=True)
        if nuclear_profile is not None:
            nuclear_profile = str(nuclear_profile).upper()
        else: 
            nuclear_profile = "WS"
        if nuclear_profile and nuclear_profile not in ['WS', 'HS']:
            raise ValueError(
                "nuclear_profile must be one of ['WS', 'HS'] (Woods-Saxon or Hard-Sphere), got {}".format(nuclear_profile)
            )
        coll_type = self._collision_type
        if coll_type == 'pp':
            icoll = 1
        elif coll_type == 'pA':
            icoll = 2
        elif coll_type == 'AA':
            icoll = 3
        else:
            raise ValueError("unknown collision type {}".format(coll_type))

        if ignore_survival_suppression:
            if nuclear_profile is not None:
                warnings.warn(
                    "ignore_survival_suppression=True overrides nuclear_profile={!r} and uses iprofile=0 "
                    "(P_NOHAD=1, i.e. no overlap / no survival suppression).".format(nuclear_profile),
                    UserWarning,
                    stacklevel=2,
                )
            iprofile = 0
        else:
            if nuclear_profile == "WS":
                iprofile = 1
            elif nuclear_profile == "HS":
                iprofile = 2
            elif icoll == 1:
                iprofile = 1
            else:
                raise ValueError(
                    f"nuclear_profile must be 'WS' or 'HS', got {nuclear_profile!r}"
                )

        return self._lgammagamma_upc(scale, icoll, iprofile)

    def diff_lumi(self, scale, ignore_survival_suppression=False, nuclear_profile=None):
        """
        Evaluate the differential photon-photon luminosity with respect to invariant mass.

        Physics-wise, this returns ``dL_{\\gamma\\gamma}/dW`` for the chosen UPC
        collision system, i.e. the mass spectrum of the effective two-photon
        luminosity.

        Parameters
        ----------
        scale : float or array-like
            Invariant-mass scale ``W`` in GeV.
        ignore_survival_suppression : bool, optional
            If ``True``, force the no-hadronic-overlap condition
            ``P_NOHAD = 1``.
        nuclear_profile : {'WS', 'HS'}, optional, defaults to 'WS'
            Nuclear profile model for ion-containing systems. Ignored when
            ``ignore_survival_suppression=True``. For ``pp`` collisions the default profile is
            used automatically.

        Returns
        -------
        float or numpy.ndarray
            Differential photon-photon luminosity ``dL_{\\gamma\\gamma}/dW`` at the
            requested scale(s).

        Raises
        ------
        ValueError
            If the collision type is unknown or if an invalid or missing
            ``nuclear_profile`` is supplied for ion-containing systems.

        Warns
        -----
        UserWarning
            If ``ignore_survival_suppression=True`` overrides an explicitly provided
            ``nuclear_profile`` choice.
        """
        _validate_array_values("scale", scale, nonnegative=True)
        if nuclear_profile is not None:
            nuclear_profile = str(nuclear_profile).upper()
        else: 
            nuclear_profile = "WS"
        if nuclear_profile and nuclear_profile not in ['WS', 'HS']:
            raise ValueError(
                "nuclear_profile must be one of ['WS', 'HS'] (Woods-Saxon or Hard-Sphere), got {}".format(nuclear_profile)
            )
        coll_type = self._collision_type
        if coll_type == 'pp':
            icoll = 1
        elif coll_type == 'pA':
            icoll = 2
        elif coll_type == 'AA':
            icoll = 3
        else:
            raise ValueError("unknown collision type {}".format(coll_type))
            
        if ignore_survival_suppression:
            if nuclear_profile is not None:
                warnings.warn(
                    "ignore_survival_suppression=True overrides nuclear_profile={!r} and uses iprofile=0 "
                    "(P_NOHAD=1, i.e. no overlap / no survival suppression).".format(nuclear_profile),
                    UserWarning,
                    stacklevel=2,
                )
            iprofile = 0
        else:
            if nuclear_profile == "WS":
                iprofile = 1
            elif nuclear_profile == "HS":
                iprofile = 2
            elif icoll == 1:
                iprofile = 1
            else:
                raise ValueError(
                    f"nuclear_profile must be 'WS' or 'HS', got {nuclear_profile!r}"
                )

        return self._dlgammagammadw_upc(scale, icoll, iprofile)

    def deltab_W(self, scale, ignore_survival_suppression=False):
        """
        Evaluate the mean impact-parameter-like quantity as a function of the photon-photon invariant mass.

        Physics-wise, this returns the gammaUPC quantity ``Delta b`` at a given
        two-photon center-of-mass energy ``W``, providing a measure of the typical
        transverse geometry of the UPC configuration after integrating over the
        photon momentum fractions.

        Parameters
        ----------
        scale : float or array-like
            Photon-photon invariant mass ``W`` in GeV.
        ignore_survival_suppression : bool, optional
            If ``True``, force the no-hadronic-overlap condition
            ``P_NOHAD = 1`` rather than using the default profile choice.

        Returns
        -------
        float or numpy.ndarray
            ``Delta b`` evaluated at the requested invariant-mass scale(s). The
            return type follows the shape of ``scale``.

        Raises
        ------
        ValueError
            If the collision type is unknown.

        Notes
        -----
        This method uses the default profile choice implemented by gammaUPC for the
        selected collision system when
        ``ignore_survival_suppression=False``.
        """
        _validate_array_values("scale", scale, nonnegative=True)
        coll_type = self._collision_type
        if coll_type == 'pp':
            icoll = 1
        elif coll_type == 'pA':
            icoll = 2
        elif coll_type == 'AA':
            icoll = 3
        else:
            raise ValueError("unknown collision type {}".format(coll_type))

        if ignore_survival_suppression:
            iprofile = 0
        else:
            iprofile = 1

        return self._deltab_w(scale, icoll, iprofile)

    def _generate_Q2_proton(self, x, Q2max=2.0, N=None):
        x_arr = np.asarray(x, dtype=np.float64)

        if N is None:
            if x_arr.ndim == 0:
                return float(self._request({
                    "cmd": "generate_proton_Q2",
                    "x": float(x_arr),
                    "Q2max": float(Q2max),
                })["value"])
            else:
                shape = x_arr.shape
                x_flat = np.ascontiguousarray(x_arr.ravel(), dtype=np.float64)
                out_flat = np.asarray(self._request({
                    "cmd": "generate_proton_Q2_vec",
                    "x": x_flat,
                    "Q2max": float(Q2max),
                })["value"])
                return out_flat.reshape(shape)
        else:
            if x_arr.ndim == 0:
                return np.asarray(self._request({
                    "cmd": "generate_proton_Q2_N",
                    "x": float(x_arr),
                    "Q2max": float(Q2max),
                    "n": int(N)
                })["value"])
            else:
                shape = x_arr.shape
                x_flat = np.ascontiguousarray(x_arr.ravel(), dtype=np.float64)
                out_m_n = np.asarray(self._request({
                    "cmd": "generate_proton_Q2_N_vec",
                    "x": x_flat,
                    "Q2max": float(Q2max),
                    "n": int(N)
                })["value"])
                out_shape = shape + (int(N),)
                return out_m_n.reshape(out_shape)

    def _generate_Q2_ion(self, name, ibeam, x, Q2max=2.0, N=None):
        x_arr = np.asarray(x, dtype=np.float64)
        info = self.get_nuclear_info(name)
        RA = info["R"]
        aA = info["aa"]
        wA = info["w"]

        if N is None:
            if x_arr.ndim == 0:
                return float(self._request({
                    "cmd": "generate_ion_Q2",
                    "x": float(x_arr),
                    "Q2max": float(Q2max),
                    "ibeam": int(ibeam),
                    "RA": float(RA),
                    "aA": float(aA),
                    "wA": float(wA),
                })["value"])
            else:
                shape = x_arr.shape
                x_flat = np.ascontiguousarray(x_arr.ravel(), dtype=np.float64)
                out_flat = np.asarray(self._request({
                    "cmd": "generate_ion_Q2_vec",
                    "x": x_flat,
                    "Q2max": float(Q2max),
                    "ibeam": int(ibeam),
                    "RA": float(RA),
                    "aA": float(aA),
                    "wA": float(wA),
                })["value"])
                return out_flat.reshape(shape)
        else:
            if x_arr.ndim == 0:
                return np.asarray(self._request({
                    "cmd": "generate_ion_Q2_N",
                    "x": float(x_arr),
                    "Q2max": float(Q2max),
                    "ibeam": int(ibeam),
                    "RA": float(RA),
                    "aA": float(aA),
                    "wA": float(wA),
                    "n": int(N)
                })["value"])
            else:
                shape = x_arr.shape
                x_flat = np.ascontiguousarray(x_arr.ravel(), dtype=np.float64)
                out_m_n = np.asarray(self._request({
                    "cmd": "generate_ion_Q2_N_vec",
                    "x": x_flat,
                    "Q2max": float(Q2max),
                    "ibeam": int(ibeam),
                    "RA": float(RA),
                    "aA": float(aA),
                    "wA": float(wA),
                    "n": int(N)
                })["value"])
                out_shape = shape + (int(N),)
                return out_m_n.reshape(out_shape)
                


    def generate_Q2(self, x, beam="beam1", Q2max=2.0, N=None):
        """
        Sample photon virtualities for a given beam and photon momentum fraction.

        Physics-wise, this draws random photon virtualities ``Q^2`` from the EPA/iWW
        distribution used internally by gammaUPC, using the proton or nuclear form
        factor appropriate for the selected emitting beam.

        Parameters
        ----------
        x : float or array-like
            Photon momentum fraction(s) for which to sample the photon virtuality.
        beam : {'beam1', 'beam2', 1, 2}, optional
            Which beam emits the photon whose virtuality is sampled.
        Q2max : float, optional
            Upper cutoff on the sampled photon virtuality in GeV^2.
        N : int, optional
            Number of independent ``Q^2`` samples to generate per input ``x``.
            If omitted or ``None``, one sample is returned per ``x``.

        Returns
        -------
        float or numpy.ndarray
            Sampled photon virtuality or virtualities in GeV^2. If ``N`` is given,
            the output shape is ``x.shape + (N,)`` for array-like input and
            ``(N,)`` for scalar input.

        Raises
        ------
        ValueError
            If ``beam`` is not one of ``'beam1'``, ``'beam2'``, ``1``, or ``2``.

        Notes
        -----
        This method is stochastic and uses the random-number state in the backend
        worker process. There is currently no public seed-control API.
        """
        _validate_array_values("x", x, positive=True)
        _validate_positive_scalar("Q2max", Q2max)
        if N is not None:
            N = _validate_positive_int("N", N)

        if beam == "beam1" or beam == 1:
            hadron = self.beam_config.beam1
            ibeam = 1
        elif beam == "beam2" or beam == 2:
            hadron = self.beam_config.beam2
            ibeam = 2
        else:
            raise ValueError("beam must be 'beam1' or 'beam2'")

        if hadron == 'p':
            return self._generate_Q2_proton(x, Q2max=Q2max, N=N)
        else:
            return self._generate_Q2_ion(hadron, ibeam, x, Q2max=Q2max, N=N)

    def photon_number_density(self, b, Egamma, beam='beam1', Ebeam=None):
        """
        Evaluate the equivalent-photon number density in impact-parameter space.

        This gives the transverse density of photons with energy ``Egamma`` emitted
        by the selected beam at impact parameter ``b``, using the proton or nuclear
        electromagnetic form factor model configured for this instance.

        Parameters
        ----------
        b : float or array-like
            Impact parameter in fm.
        Egamma : float
            Photon energy in GeV.
        beam : {'beam1', 'beam2', 1, 2}, optional
            Beam from which the photon is emitted.
        Ebeam : float, optional
            Beam energy in GeV. If omitted, the configured energy of the selected
            beam is used.

        Returns
        -------
        float or numpy.ndarray
            Photon number density in fm^-2. The output shape matches the shape of
            ``b``.

        Raises
        ------
        ValueError
            If ``beam`` is not one of ``'beam1'``, ``'beam2'``, ``1``, or ``2``.

        Notes
        -----
        For ions, the result includes the appropriate nuclear charge factor and
        uses the nuclear geometry parameters provided by gammaUPC.
        """
        _validate_array_values("b", b, nonnegative=True)
        _validate_positive_scalar("Egamma", Egamma)

        if beam == "beam1" or beam == 1:
            hadron = self.beam_config.beam1
            ibeam = 1
            if Ebeam is None:
                Ebeam = self.beam_config.ebeam1
        elif beam == "beam2" or beam == 2:
            hadron = self.beam_config.beam2
            ibeam = 2
            if Ebeam is None: 
                Ebeam = self.beam_config.ebeam2
        else:
            raise ValueError("beam must be 'beam1' or 'beam2'")
        Ebeam = _validate_positive_scalar("Ebeam", Ebeam)

        barr = np.asarray(b, dtype=np.float64)/hbarc

        if self._use_charge_formfactor:
            if hadron == 'p':

                corr = self._proton_FF_correction
                
                if barr.ndim == 0:
                    return alpha_em/hbarc**2*float(self._request({
                        "cmd": "pnd_proton_chff",
                        "b": float(barr),
                        "Ega": float(Egamma),
                        "Ebeam": float(Ebeam),
                        "corr": bool(corr),
                    })["value"])

                else:
                    shape = barr.shape
                    b_flat = np.ascontiguousarray(barr.ravel(), dtype=np.float64)
                    out_flat = alpha_em/hbarc**2*np.asarray(self._request({
                        "cmd": "pnd_proton_chff_vec",
                        "b": b_flat,
                        "Ega": float(Egamma),
                        "Ebeam": float(Ebeam),
                        "corr": bool(corr),
                    })["value"])
                    return out_flat.reshape(shape)
            else:
                
                nuclear_info = self.get_nuclear_info(hadron)
                RA = nuclear_info["R"]/hbarc
                aA = nuclear_info["aa"]/hbarc
                wA = nuclear_info["w"]
                Z = nuclear_info["Z"]

                if barr.ndim == 0:
                    return Z**2*alpha_em/hbarc**2*float(self._request({
                        "cmd": "pnd_ion_chff",
                        "b": float(barr),
                        "Ega": float(Egamma),
                        "Ebeam": float(Ebeam),
                        "RR": float(RA),
                        "aa": float(aA),
                        "w": float(wA),
                        "ibeam": int(ibeam),
                    })["value"])

                else:
                    shape = barr.shape
                    b_flat = np.ascontiguousarray(barr.ravel(), dtype=np.float64)
                    out_flat = Z**2*alpha_em/hbarc**2*np.asarray(self._request({
                        "cmd": "pnd_ion_chff_vec",
                        "b": b_flat,
                        "Ega": float(Egamma),
                        "Ebeam": float(Ebeam),
                        "RR": float(RA),
                        "aa": float(aA),
                        "w": float(wA),
                        "ibeam": int(ibeam),
                    })["value"])
                    return out_flat.reshape(shape)
        else:

            if hadron == 'p':
                Z = 1.0
            else:
                Z = float(self.get_nuclear_info(hadron)["Z"])

            if barr.ndim == 0:
                res = Z**2*alpha_em/hbarc**2*self._request({
                    "cmd": "pnd_proton_edff",
                    "b": float(barr),
                    "Ega": float(Egamma),
                    "Ebeam": float(Ebeam),
                })["value"]
                return res
            else:
                shape = barr.shape
                b_flat = np.ascontiguousarray(barr.ravel(), dtype=np.float64)
                out_flat = Z**2*alpha_em/hbarc**2*np.asarray(self._request({
                    "cmd": "pnd_proton_edff_vec",
                    "b": b_flat,
                    "Ega": float(Egamma),
                    "Ebeam": float(Ebeam),
                })["value"])
                return out_flat.reshape(shape)

    def flux_single(self, x, beam="beam1", Ebeam=None):
        """
        Evaluate the single-beam equivalent-photon flux as a function of photon momentum fraction.

        This returns the b-integrated elastic photon flux from the selected beam for a
        given photon momentum fraction ``x``, using either the charge form factor or
        the dipole approximation configured for this instance.

        Parameters
        ----------
        x : float or array-like
            Photon momentum fraction.
        beam : {'beam1', 'beam2', 1, 2}, optional
            Beam from which the photon is emitted.
        Ebeam : float, optional
            Beam energy in GeV. If omitted, the configured energy of the selected
            beam is used.

        Returns
        -------
        float or numpy.ndarray
            Single-beam photon flux evaluated at the requested ``x`` values. The
            output shape matches the shape of ``x``.

        Raises
        ------
        ValueError
            If ``beam`` is not one of ``'beam1'``, ``'beam2'``, ``1``, or ``2``.

        Notes
        -----
        For ions, the result uses the corresponding nuclear geometry parameters from
        :meth:`get_nuclear_info`. For protons with charge form factor, the optional
        proton form-factor correction configured for this instance is applied.
        """
        _validate_array_values("x", x, nonnegative=True)

        if beam == "beam1" or beam == 1:
            hadron = self.beam_config.beam1
            ibeam = 1
            if Ebeam is None:
                Ebeam = self.beam_config.ebeam1
        elif beam == "beam2" or beam == 2:
            hadron = self.beam_config.beam2
            ibeam = 2
            if Ebeam is None:
                Ebeam = self.beam_config.ebeam2
        else:
            raise ValueError("beam must be 'beam1' or 'beam2'")
        Ebeam = _validate_positive_scalar("Ebeam", Ebeam)

        xarr = np.asarray(x, dtype=np.float64)

        if self._use_charge_formfactor:
            if hadron == "p":
                corr = self._proton_FF_correction

                if xarr.ndim == 0:
                    return float(self._request({
                        "cmd": "pflux_proton_ChFF",
                        "x": float(xarr),
                        "Ebeam": float(Ebeam),
                        "corr": bool(corr),
                    })["value"])
                else:
                    shape = xarr.shape
                    x_flat = np.ascontiguousarray(xarr.ravel(), dtype=np.float64)
                    out_flat = np.asarray(self._request({
                        "cmd": "pflux_proton_ChFF_vec",
                        "x": x_flat,
                        "Ebeam": float(Ebeam),
                        "corr": bool(corr),
                    })["value"], dtype=np.float64)
                    return out_flat.reshape(shape)

            else:
                nuclear_info = self.get_nuclear_info(hadron)
                RA = nuclear_info["R"]
                aA = nuclear_info["aa"]
                wA = nuclear_info["w"]
                Z = nuclear_info["Z"]

                if xarr.ndim == 0:
                    return float(self._request({
                        "cmd": "pflux_ion_ChFF",
                        "x": float(xarr),
                        "Ebeam": float(Ebeam),
                        "Z": float(Z),
                        "RA": float(RA),
                        "wA": float(wA),
                        "aA": float(aA),
                        "ibeam": int(ibeam),
                    })["value"])
                else:
                    shape = xarr.shape
                    x_flat = np.ascontiguousarray(xarr.ravel(), dtype=np.float64)
                    out_flat = np.asarray(self._request({
                        "cmd": "pflux_ion_ChFF_vec",
                        "x": x_flat,
                        "Ebeam": float(Ebeam),
                        "Z": float(Z),
                        "RA": float(RA),
                        "wA": float(wA),
                        "aA": float(aA),
                        "ibeam": int(ibeam),
                    })["value"], dtype=np.float64)
                    return out_flat.reshape(shape)

        else:
            if hadron == "p":
                if xarr.ndim == 0:
                    return float(self._request({
                        "cmd": "pflux_proton_EDFF",
                        "x": float(xarr),
                        "Ebeam": float(Ebeam),
                    })["value"])
                else:
                    shape = xarr.shape
                    x_flat = np.ascontiguousarray(xarr.ravel(), dtype=np.float64)
                    out_flat = np.asarray(self._request({
                        "cmd": "pflux_proton_EDFF_vec",
                        "x": x_flat,
                        "Ebeam": float(Ebeam),
                    })["value"], dtype=np.float64)
                    return out_flat.reshape(shape)

            else:
                nuclear_info = self.get_nuclear_info(hadron)
                RA = nuclear_info["R"]
                Z = nuclear_info["Z"]

                if xarr.ndim == 0:
                    return float(self._request({
                        "cmd": "pflux_ion_EDFF",
                        "x": float(xarr),
                        "Ebeam": float(Ebeam),
                        "Z": float(Z),
                        "RA": float(RA),
                    })["value"])
                else:
                    shape = xarr.shape
                    x_flat = np.ascontiguousarray(xarr.ravel(), dtype=np.float64)
                    out_flat = np.asarray(self._request({
                        "cmd": "pflux_ion_EDFF_vec",
                        "x": x_flat,
                        "Ebeam": float(Ebeam),
                        "Z": float(Z),
                        "RA": float(RA),
                    })["value"], dtype=np.float64)
                    return out_flat.reshape(shape)
