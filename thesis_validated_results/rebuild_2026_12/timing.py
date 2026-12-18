"""Assigned timing and noise parameters, as saved in ../data/scalable_complete_timed.json.

DECEMBER 2026 REBUILD, NOT THE ORIGINAL CODE.
"""
import math
from dataclasses import dataclass


@dataclass(frozen=True)
class Params:
    rate_Hz: float = 300.0          # per independent optical link
    nuclear_T2_s: float = 10.0
    buffer_T2_s: float = 1.0        # electron holding a Bell-pair half
    electron_CX_s: float = 1e-4
    electron_readout_s: float = 1e-3
    electron_reset_s: float = 1e-5
    nuclear_H_s: float = 0.0
    feedforward_s: float = 0.0
    primitive_p: float = 1e-4
    cell_local_optical_p: float = 1e-4
    max_links: int = 16

    # Derived local service times (rebuild choices, stated in README.md):
    @property
    def nuclear_measure_s(self):
        """Electron reset, electron-nuclear CX, electron readout."""
        return self.electron_reset_s + self.electron_CX_s + self.electron_readout_s

    @property
    def nuclear_reset_s(self):
        """Reset by measure-and-flip, so the same as a nuclear measurement."""
        return self.nuclear_measure_s

    @property
    def remote_local_s(self):
        """Local part of a Bell-assisted remote CNOT: electron reset, local CX, readout."""
        return self.electron_reset_s + self.electron_CX_s + self.electron_readout_s

    def mean_link_wait(self, k):
        """Mean of the maximum of k independent exponential link times."""
        return sum(1.0 / i for i in range(1, k + 1)) / self.rate_Hz

    def mean_marginal_buffer_age(self, k):
        """Mean time a Bell pair waits for the slowest of k links in its layer."""
        return self.mean_link_wait(k) - 1.0 / self.rate_Hz

    @staticmethod
    def dephasing(t, T2):
        return 0.5 * (1.0 - math.exp(-t / T2)) if t > 0 else 0.0


DEFAULT = Params()
