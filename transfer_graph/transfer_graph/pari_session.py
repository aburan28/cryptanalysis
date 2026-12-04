"""PARI/GP session management for the transfer-graph tool.

The whole package uses arbitrary-precision arithmetic through PARI/GP (via
``cypari2``), per the build spec's hard requirement A1 ("never fixed-width
ints").  This module owns the single PARI instance, fixes the random seed,
locates the ``seadata`` package needed by SEA at large ``p`` (A3), and records
the versions of every external library in use (spec section 2:
"record the version of every external library").

No field element in this package is ever a Python ``int`` used as a field
element: residues are PARI ``t_INTMOD`` objects (``Mod(a, p)``) and extension
elements are ``t_FFELT``.  Plain Python ints are only ever used for the prime
``p`` itself, counts, and exponents.
"""

from __future__ import annotations

import os
import sys
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Optional

try:
    import cypari2
except Exception as exc:  # pragma: no cover - exercised only without cypari2
    raise RuntimeError(
        "transfer_graph requires cypari2 (PARI/GP bindings). "
        "Install it with `pip install cypari2`."
    ) from exc


# Candidate locations for the PARI `seadata` package (modular polynomials used
# by ellsea/ellap/ellcard at large p).  The first that exists wins; callers may
# override with the TRANSFER_GRAPH_PARI_DATADIR environment variable.
_DATADIR_CANDIDATES = (
    os.environ.get("TRANSFER_GRAPH_PARI_DATADIR"),
    "/opt/pari-data/data",
    "/usr/share/pari",
    "/usr/local/share/pari",
    os.path.expanduser("~/.local/share/pari"),
)

_DEFAULT_SEED = 0x7A6E7366  # "zfsf" -> fixed, logged seed (reproducibility)
_DEFAULT_STACK = 1 << 30    # 1 GiB; raised on demand by cypari2


@dataclass
class LibraryVersions:
    """Versions of every external library, recorded in every output."""

    python: str
    cypari2: str
    pari: str
    seadata: bool
    seadata_dir: Optional[str]
    gmp_ecm: bool = False
    cado_nfs: bool = False
    sage: bool = False
    python_flint: bool = False

    def as_dict(self) -> dict:
        return {
            "python": self.python,
            "cypari2": self.cypari2,
            "pari": self.pari,
            "seadata": self.seadata,
            "seadata_dir": self.seadata_dir,
            "gmp_ecm": self.gmp_ecm,
            "cado_nfs": self.cado_nfs,
            "sage": self.sage,
            "python_flint": self.python_flint,
        }


@dataclass
class PariSession:
    """A single, seeded PARI instance with ``seadata`` located if present."""

    seed: int = _DEFAULT_SEED
    stack: int = _DEFAULT_STACK
    pari: "cypari2.Pari" = field(init=False)
    datadir: Optional[str] = field(init=False, default=None)
    has_seadata: bool = field(init=False, default=False)

    def __post_init__(self) -> None:
        self.pari = cypari2.Pari()
        self.pari.allocatemem(self.stack, silent=True)
        self.pari.setrand(self.seed)
        self._locate_seadata()

    def _locate_seadata(self) -> None:
        for cand in _DATADIR_CANDIDATES:
            if not cand:
                continue
            sea = os.path.join(cand, "seadata")
            if os.path.isdir(sea):
                self.datadir = cand
                self.pari.default("datadir", cand)
                try:
                    self.pari("ellmodulareqn(3)")
                    self.has_seadata = True
                except Exception:
                    self.has_seadata = False
                return

    # -- library-version bookkeeping ---------------------------------------
    def versions(self) -> LibraryVersions:
        ver = self.pari.version()
        pari_ver = ".".join(str(int(x)) for x in ver[:3])
        try:
            import importlib.metadata as _md
            cypari2_ver = _md.version("cypari2")
        except Exception:
            cypari2_ver = getattr(cypari2, "__version__", "unknown")
        return LibraryVersions(
            python=sys.version.split()[0],
            cypari2=cypari2_ver,
            pari=pari_ver,
            seadata=self.has_seadata,
            seadata_dir=self.datadir,
            gmp_ecm=_have_binary("ecm"),
            cado_nfs=_have_binary("cado-nfs.py") or _have_binary("cado-nfs"),
            sage=_have_module("sage"),
            python_flint=_have_module("flint"),
        )

    # -- convenience -------------------------------------------------------
    def reseed(self, seed: int) -> None:
        self.seed = seed
        self.pari.setrand(seed)


def _have_binary(name: str) -> bool:
    from shutil import which

    return which(name) is not None


def _have_module(name: str) -> bool:
    import importlib.util

    try:
        return importlib.util.find_spec(name) is not None
    except Exception:
        return False


@lru_cache(maxsize=1)
def session() -> PariSession:
    """Process-wide seeded PARI session (lazily constructed)."""
    return PariSession()


def pari():
    """Shortcut to the shared PARI instance."""
    return session().pari
